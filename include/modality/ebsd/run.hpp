#pragma once

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <ctime>
#include <exception>
#include <functional>
#include <stdexcept>
#include "portability/worker_placement.hpp"
#include "util/threadpool.hpp"

namespace emsphinx::ebsd {

struct IndexingProgress {
	uint64_t completed, total; // selected patterns, excluding masked pixels
	double seconds;

	double fraction() const { return total ? double(completed) / total : 0; }
	double rate() const { return seconds > 0 ? completed / seconds : 0; }
	double remaining() const { return completed ? seconds * (total - completed) / completed : 0; }
};

struct RunOptions {
	std::chrono::milliseconds interval{1000};
	// Called on the thread running the scan, never from a pool worker.
	std::function<void(const IndexingProgress&)> progress;
	const std::atomic<bool>* stop = nullptr;

	bool cancelled() const { return stop && stop->load(); }
};

// Construction cannot return a partial scan. Unwind owned resources when
// the caller stops during setup, before there is a RunResult to return.
struct SetupCancelled : std::exception {
	const char* what() const noexcept override { return "Indexing stopped during setup"; }
};

struct RunResult {
	IndexingProgress progress;
	bool cancelled;
};

namespace detail {

// A partial GPU group still runs a full transform. Keep the estimated
// upper bound and avoid padding the last group of every host batch.
inline size_t alignBatchSize(size_t estimate, size_t group) {
	return group > 1 && estimate >= group ? estimate - estimate % group : estimate;
}

struct BatchSchedule {
	size_t workers, patterns, batchSize, selected;
	std::uintptr_t workerMask = 0;
};

// Each worker claims a batch only when ready. Keep the number of queued
// tasks bounded even for large scans and stop between complete batches.
template<class Work, class Save>
RunResult runBatches(BatchSchedule schedule, const RunOptions& options, Work work, Save save) {
	using Clock = std::chrono::steady_clock;
	if(!schedule.workers || !schedule.batchSize || schedule.selected > schedule.patterns)
		throw std::invalid_argument("invalid indexing schedule");
	if(options.progress && options.interval.count() <= 0)
		throw std::invalid_argument("progress interval must be positive");

	if(options.cancelled()) return {{0, schedule.selected, 0}, true};

	const size_t batches = schedule.patterns / schedule.batchSize + (schedule.patterns % schedule.batchSize != 0);
	std::atomic<size_t> next{0};
	std::atomic<uint64_t> completed{0};
	std::atomic<bool> failed{false};
	std::exception_ptr failure;
	auto worker = [&](size_t id) {
		try {
			WorkerPlacement::apply(schedule.workerMask);
			while(!failed.load() && !options.cancelled()) {
				const size_t batch = next.fetch_add(1);
				if(batch >= batches) break;
				const size_t remaining = schedule.patterns - batch * schedule.batchSize;
				completed += work(id, std::min(schedule.batchSize, remaining));
			}
		} catch(...) {
			// The first failing worker records the exception. The caller reads
			// it only after the pool has finished all outstanding work.
			if(!failed.exchange(true)) failure = std::current_exception();
		}
	};

	ThreadPool pool(schedule.workers);
	const auto startTime = std::time(nullptr);
	const auto start = Clock::now();
	auto snapshot = [&] {
		const std::chrono::duration<double> elapsed = Clock::now() - start;
		return IndexingProgress{completed.load(), schedule.selected, elapsed.count()};
	};
	try {
		for(size_t i = 0; i < std::min(schedule.workers, batches); ++i) pool.schedule(worker);
		if(options.progress) {
			while(!pool.waitAll(options.interval)) {
				if(!failed.load() && !options.cancelled()) options.progress(snapshot());
			}
		} else {
			pool.waitAll();
		}
	} catch(...) {
		failed = true;
		throw; // The pool joins before the captured state is destroyed.
	}

	if(failure) std::rethrow_exception(failure);
	const auto result = snapshot();
	if(options.cancelled()) return {result, true};
	if(result.completed != result.total) throw std::runtime_error("incomplete indexing run");
	save(startTime, std::time(nullptr), result.seconds);
	// The writer only stages files. A stop during I/O must still prevent publication.
	return {result, options.cancelled()};
}

} // namespace detail
} // namespace emsphinx::ebsd
