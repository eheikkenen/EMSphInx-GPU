#include "modality/ebsd/run.hpp"
#include <iostream>
#include <string>

using namespace emsphinx::ebsd;
using namespace std::chrono_literals;

namespace {

void require(bool condition, const char* message) {
	if(!condition) throw std::runtime_error(message);
}

template<class Function>
void expectFailure(const char* message, Function run) {
	try {
		run();
	} catch(const std::runtime_error& error) {
		if(error.what() == std::string(message)) return;
		throw;
	}
	throw std::runtime_error("expected an exception");
}

void testSchedule() {
	require(detail::alignBatchSize(35, 2) == 34, "padded pair");
	require(detail::alignBatchSize(35, 4) == 32, "padded group");
	require(detail::alignBatchSize(48, 2) == 48, "aligned batch changed");
	require(detail::alignBatchSize(1, 2) == 1, "tiny batch lost");
	require(detail::alignBatchSize(35, 0) == 35, "CPU batch changed");
	std::atomic<int> full{0}, partial{0};
	const auto caller = std::this_thread::get_id();
	int saves = 0;
	const auto result = detail::runBatches({4, 103, 10, 52}, {}, [&](size_t id, size_t count) {
		require(id < 4, "invalid worker index");
		if(count == 10) ++full;
		else if(count == 3) ++partial;
		else throw std::runtime_error("wrong batch size");
		return (count + 1) / 2; // Every other pixel is masked.
	}, [&](std::time_t, std::time_t, double seconds) {
		require(std::this_thread::get_id() == caller && full == 10 && partial == 1, "early save");
		require(seconds >= 0, "negative duration");
		++saves;
	});
	require(result.progress.completed == 52 && result.progress.fraction() == 1, "wrong progress");
	require(!result.cancelled && saves == 1, "missing or repeated save");
	const IndexingProgress sample{2, 10, 4};
	require(sample.rate() == 0.5 && sample.remaining() == 16, "wrong timing estimate");
}

void testSearchMemory() {
	// One worker at bandwidth 384 needs 3 * 770 * 770 * 386 doubles.
	const detail::SearchMemory large(770, 384, 1, sizeof(double));
	require(large.worker == 24.0 * 770 * 770 * 386, "wrong search memory");
	const double gb = 1e9;
	require(large.workers(12, 100 * gb) == 12, "limited workers that fit");
	require(large.workers(12, 20 * gb) == 3, "wrong worker limit");
	require(large.workers(12, 1 * gb) == 1 && large.workers(1, 1 * gb) == 1, "left no workers");
	require(large.workers(12, 0) == 12, "limited workers without a known limit");
	const detail::SearchMemory phases(770, 384, 2, sizeof(double));
	require(phases.worker == 2 * large.worker && phases.shared == 2 * large.shared, "ignored a phase");
	require(detail::SearchMemory(225, 113, 1, sizeof(double)).workers(12, 8 * gb) == 12, "limited a small search");
}

void testStop() {
	std::atomic<bool> stop{true};
	RunOptions options;
	options.stop = &stop;
	int work = 0;
	auto save = [](auto...) { throw std::runtime_error("saved a stopped run"); };
	auto batch = [&](size_t, size_t count) {
		++work;
		stop = true;
		return count;
	};
	const detail::BatchSchedule schedule{1, 20, 4, 20};
	auto result = detail::runBatches(schedule, options, batch, save);
	require(result.cancelled && !work, "ignored early stop");
	stop = false;
	result = detail::runBatches(schedule, options, batch, save);
	require(result.cancelled && work == 1 && result.progress.completed == 4, "ignored stop between batches");

	stop = false;
	result = detail::runBatches(schedule, options, [](size_t, size_t count) { return count; },
	                            [&](auto...) { stop = true; });
	require(result.cancelled && result.progress.completed == 20, "published after stop during staged writes");
}

void testProgress() {
	const auto caller = std::this_thread::get_id();
	std::atomic<bool> stop{false};
	RunOptions options;
	options.interval = 1ms;
	options.stop = &stop;
	options.progress = [&](const IndexingProgress& p) {
		stop = true;
		require(std::this_thread::get_id() == caller && p.total == 10, "wrong progress callback");
	};
	auto result = detail::runBatches({1, 10, 1, 10}, options, [&](size_t, size_t) {
		const auto deadline = std::chrono::steady_clock::now() + 2s;
		while(!stop && std::chrono::steady_clock::now() < deadline) std::this_thread::sleep_for(1ms);
		return 1;
	}, [](auto...) { throw std::runtime_error("saved after progress cancellation"); });
	require(result.cancelled && stop, "missing progress callback");
}

void testFailure() {
	auto noSave = [](auto...) { throw std::runtime_error("saved a failed run"); };
	expectFailure("read failure", [&] {
		detail::runBatches({3, 20, 1, 20}, {}, [](size_t, size_t) -> size_t {
			throw std::runtime_error("read failure");
		}, noSave);
	});
	expectFailure("incomplete indexing run", [&] {
		detail::runBatches({1, 2, 1, 2}, {}, [](size_t, size_t) { return 0; }, noSave);
	});
	expectFailure("save failure", [&] {
		detail::runBatches({1, 1, 1, 1}, {}, [](size_t, size_t) { return 1; },
		                   [](auto...) { throw std::runtime_error("save failure"); });
	});

	// A failing progress callback must wait for an active batch to finish.
	std::atomic<bool> active{false}, release{false}, finished{false};
	RunOptions options;
	options.interval = 1ms;
	options.progress = [&](const IndexingProgress&) {
		if(!active) return;
		release = true;
		throw std::runtime_error("progress failure");
	};
	expectFailure("progress failure", [&] {
		detail::runBatches({1, 1, 1, 1}, options, [&](size_t, size_t) {
			active = true;
			const auto deadline = std::chrono::steady_clock::now() + 2s;
			while(!release && std::chrono::steady_clock::now() < deadline) std::this_thread::sleep_for(1ms);
			finished = true;
			return 1;
		}, noSave);
	});
	require(finished, "returned before worker finished");
}

} // namespace

int main() {
	try {
		testSchedule();
		testSearchMemory();
		testStop();
		testProgress();
		testFailure();
	} catch(const std::exception& error) {
		std::cerr << error.what() << '\n';
		return 1;
	}
}
