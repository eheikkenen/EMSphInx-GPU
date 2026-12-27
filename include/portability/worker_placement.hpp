#pragma once

#include <cstddef>
#include <cstdint>

namespace emsphinx {

// A zero core count means that the platform's normal concurrency estimate
// should be used. Affinity applies only to the threads doing the indexing.
struct WorkerPlacement {
	std::size_t cores = 0;
	std::uintptr_t mask = 0;

	void addCore(std::uintptr_t siblings, std::uintptr_t allowed) {
		const auto available = siblings & allowed;
		if(!available) return;
		mask |= available & (~available + 1); // lowest allowed bit on this core
		++cores;
	}

	std::uintptr_t maskFor(std::size_t workers) const {
		return workers > 1 && workers <= cores ? mask : 0;
	}

#ifdef _WIN32
	static WorkerPlacement detect();
	static void apply(std::uintptr_t mask);
#else
	static WorkerPlacement detect() { return {}; }
	static void apply(std::uintptr_t) {}
#endif
};

} // namespace emsphinx
