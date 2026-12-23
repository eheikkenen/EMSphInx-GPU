#pragma once

#include <cuda_runtime_api.h>
#include <cstddef>
#include <limits>

namespace emsphinx {
namespace cuda {

// Owns a reusable allocation. Growing the buffer discards its contents.
template <typename T>
class DeviceBuffer {
public:
	DeviceBuffer() = default;
	DeviceBuffer(const DeviceBuffer&) = delete;
	DeviceBuffer& operator=(const DeviceBuffer&) = delete;
	~DeviceBuffer() { reset(); }

	T* get() const noexcept { return ptr; }
	std::size_t capacity() const noexcept { return count; }

	cudaError_t reserve(std::size_t required) noexcept {
		if(required <= count) return cudaSuccess;
		if(required > std::numeric_limits<std::size_t>::max() / sizeof(T)) return cudaErrorInvalidValue;

		void* allocation = nullptr;
		const auto result = cudaMalloc(&allocation, required * sizeof(T));
		if(result != cudaSuccess) return result;

		reset();
		ptr = static_cast<T*>(allocation);
		count = required;
		return cudaSuccess;
	}

	void reset() noexcept {
		if(ptr != nullptr) cudaFree(ptr);
		ptr = nullptr;
		count = 0;
	}

private:
	T* ptr = nullptr;
	std::size_t count = 0;
};

class Stream {
public:
	Stream() = default;
	Stream(const Stream&) = delete;
	Stream& operator=(const Stream&) = delete;
	~Stream() { reset(); }

	cudaStream_t get() const noexcept { return handle; }

	cudaError_t create(unsigned int flags) noexcept {
		reset();
		return cudaStreamCreateWithFlags(&handle, flags);
	}

	void reset() noexcept {
		if(handle != nullptr) cudaStreamDestroy(handle);
		handle = nullptr;
	}

private:
	cudaStream_t handle = nullptr;
};

// Marks a point in the work queued on a stream.
class Event {
public:
	Event() = default;
	Event(const Event&) = delete;
	Event& operator=(const Event&) = delete;
	~Event() { if(handle != nullptr) cudaEventDestroy(handle); }

	cudaError_t record(cudaStream_t stream) noexcept {
		if(handle == nullptr) {
			const auto error = cudaEventCreateWithFlags(&handle, cudaEventDisableTiming);
			if(error != cudaSuccess) return error;
		}
		return cudaEventRecord(handle, stream);
	}

	// Make later work on another stream wait for this point.
	cudaError_t block(cudaStream_t stream) const noexcept {
		return handle == nullptr ? cudaErrorInvalidResourceHandle : cudaStreamWaitEvent(stream, handle, 0);
	}

	cudaError_t wait() const noexcept {
		return handle == nullptr ? cudaErrorInvalidResourceHandle : cudaEventSynchronize(handle);
	}

private:
	cudaEvent_t handle = nullptr;
};

} // namespace cuda
} // namespace emsphinx
