#ifndef EMSPHINX_CUDA_RESOURCES_HPP
#define EMSPHINX_CUDA_RESOURCES_HPP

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

} // namespace cuda
} // namespace emsphinx

#endif
