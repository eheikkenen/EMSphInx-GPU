/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *
 *                                                                     *
 * Copyright (c) 2019-2019, De Graef Group, Carnegie Mellon University *
 * All rights reserved.                                                *
 *                                                                     *
 * Author: William C. Lenthe                                           *
 *                                                                     *
 * This package is free software; you can redistribute it and/or       *
 * modify it under the terms of the GNU General Public License as      *
 * published by the Free Software Foundation; either version 2 of the  *
 * License, or (at your option) any later version.                     *
 *                                                                     *
 * This program is distributed in the hope that it will be useful,     *
 * but WITHOUT ANY WARRANTY; without even the implied warranty of      *
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the       *
 * GNU General Public License for more details.                        *
 *                                                                     *
 * You should have received a copy of the GNU General Public License   *
 * along with this program; if not, check the Free Software Foundation *
 * website: <https://www.gnu.org/licenses/old-licenses/gpl-2.0.html>   *
 *                                                                     *
 *                                                                     *
 * Interested in a commercial license? Contact:                        *
 *                                                                     *
 * Center for Technology Transfer and Enterprise Creation              *
 * 4615 Forbes Avenue, Suite 302                                       *
 * Pittsburgh, PA 15213                                                *
 *                                                                     *
 * phone. : 412.268.7393                                               *
 * email  : innovation@cmu.edu                                         *
 * website: https://www.cmu.edu/cttec/                                 *
 *                                                                     *
 * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

#pragma once

#include "portability/accelerator.hpp"
#include "portability/options.hpp"
#include "resources.cuh"

#include <algorithm>
#include <atomic>
#include <cfloat>
#include <climits>
#include <iostream>
#include <limits>
#include <memory>
#include <mutex>
#include <new>
#include <numeric>
#include <string>
#include <type_traits>
#include <vector>

#include <cufft.h>
#include <thrust/device_ptr.h>
#include <thrust/execution_policy.h>
#include <thrust/extrema.h>
#include <thrust/iterator/counting_iterator.h>
#include <thrust/iterator/transform_iterator.h>
#include <cub/device/device_reduce.cuh>
#include <cub/block/block_reduce.cuh>

namespace emsphinx::accelerator {

struct DeviceScaledValueTransform {
	const double* data;
	const double* scl;
	__host__ __device__ double operator()(const int i) const {
		return data[i] * scl[i];
	}
};

// Map the 3x3x3 stencil on the original grid, including the glide
// across the beta boundary, before folding any repeated columns.
__device__ inline size_t neighborhoodIndex(size_t ind0, int t, int slP, int bwP) {
	const size_t plane = size_t(slP) * size_t(slP);
	int k = int(ind0 / plane);
	const size_t rem = ind0 - size_t(k) * plane;
	int n = int(rem / size_t(slP));
	int m = int(rem % size_t(slP));

	const int dk = t / 9 - 1;
	const int dn = (t / 3) % 3 - 1;
	const int dm = t % 3 - 1;

	int ik = k + dk;
	int in = n + dn;
	int im = m + dm;
	if(ik < 0) ik += slP; else if(ik >= slP) ik -= slP;
	if(in < 0) in += slP; else if(in >= slP) in -= slP;
	if(im < 0) im += slP; else if(im >= slP) im -= slP;

	//apply glide-plane mapping for upper half of euler cube
	if(ik >= bwP) {
		im = (im + slP / 2) % slP;
		in = (in + slP / 2) % slP;
		ik = slP - ik;
	}

	return (size_t(ik) * slP + in) * slP + im;
}

//@brief : gather scaled/unscaled 3x3x3 neighborhood around an xc peak index
//@param xc   : device xc buffer [slP*slP*bwP]
//@param scale: optional device scale buffer (same indexing as xc), may be null
//@param out  : device output buffer (length 27), order k-major then n then m
//@param ind0 : peak index in xc linearized storage
//@param slP  : full cube side length
//@param bwP  : half-size (first dimension valid range)
__global__ inline void gatherNeighborhood3x3x3Kernel(
	const double* __restrict__ xc,
	const double* __restrict__ scale,
	double* __restrict__ out,
	const size_t ind0,
	const int slP,
	const int bwP
) {
	const int t = int(blockIdx.x * blockDim.x + threadIdx.x);
	if(t >= 27) return;

	const size_t idx = neighborhoodIndex(ind0, t, slP, bwP);
	double v = xc[idx];
	if(nullptr != scale) v *= scale[idx];
	out[t] = v;
}

//@brief : gather scaled/unscaled 3x3x3 neighborhood using argmax result stored in pair
//@param xc   : device xc buffer [slP*slP*bwP]
//@param scale: optional device scale buffer (same indexing as xc), may be null
//@param out  : peak and 27 samples in k, n, m order
//@param pair : device argmax pair; pair->key is center index
//@param slP  : full cube side length
//@param bwP  : half-size (first dimension valid range)
__global__ inline void gatherNeighborhood3x3x3FromPairKernel(
	const double* __restrict__ xc,
	const double* __restrict__ scale,
	Peak* __restrict__ out,
	const cub::KeyValuePair<int, double>* __restrict__ pair,
	const int slP,
	const int bwP
) {
	const int t = int(blockIdx.x * blockDim.x + threadIdx.x);
	if(t >= 27) return;
	const size_t ind0 = size_t(pair->key);
	const size_t idx = neighborhoodIndex(ind0, t, slP, bwP);
	double v = xc[idx];
	if(nullptr != scale) v *= scale[idx];
	out->neighbors[t] = v;
	if(t == 0) out->maximum = {pair->key, pair->value};
}

//@brief    : convert a cuFFT status code to readable text
//@param err: cuFFT status code
//@return   : status string
inline const char* cufftStatusStr(const cufftResult err) {
	switch(err) {
		case CUFFT_SUCCESS:              return "CUFFT_SUCCESS";
		case CUFFT_INVALID_PLAN:         return "CUFFT_INVALID_PLAN";
		case CUFFT_ALLOC_FAILED:         return "CUFFT_ALLOC_FAILED";
		case CUFFT_INVALID_TYPE:         return "CUFFT_INVALID_TYPE";
		case CUFFT_INVALID_VALUE:        return "CUFFT_INVALID_VALUE";
		case CUFFT_INTERNAL_ERROR:       return "CUFFT_INTERNAL_ERROR";
		case CUFFT_EXEC_FAILED:          return "CUFFT_EXEC_FAILED";
		case CUFFT_SETUP_FAILED:         return "CUFFT_SETUP_FAILED";
		case CUFFT_INVALID_SIZE:         return "CUFFT_INVALID_SIZE";
		case CUFFT_UNALIGNED_DATA:       return "CUFFT_UNALIGNED_DATA";
		case CUFFT_INVALID_DEVICE:       return "CUFFT_INVALID_DEVICE";
		case CUFFT_NO_WORKSPACE:         return "CUFFT_NO_WORKSPACE";
		case CUFFT_NOT_IMPLEMENTED:      return "CUFFT_NOT_IMPLEMENTED";
		case CUFFT_NOT_SUPPORTED:        return "CUFFT_NOT_SUPPORTED";
#if CUFFT_VER_MAJOR >= 12
		case CUFFT_MISSING_DEPENDENCY:   return "CUFFT_MISSING_DEPENDENCY";
		case CUFFT_NVRTC_FAILURE:        return "CUFFT_NVRTC_FAILURE";
		case CUFFT_NVJITLINK_FAILURE:    return "CUFFT_NVJITLINK_FAILURE";
		case CUFFT_NVSHMEM_FAILURE:      return "CUFFT_NVSHMEM_FAILURE";
#else
		case CUFFT_INCOMPLETE_PARAMETER_LIST: return "CUFFT_INCOMPLETE_PARAMETER_LIST";
		case CUFFT_PARSE_ERROR:          return "CUFFT_PARSE_ERROR";
		case CUFFT_LICENSE_ERROR:        return "CUFFT_LICENSE_ERROR";
#endif
	}
	return "CUFFT_UNKNOWN_ERROR";
}

//@brief    : print one-time fallback warning
//@param msg: warning message
inline void warnCufftFallback(const std::string& msg) {
	static std::once_flag once;
	std::call_once(once, [&msg]() {
		std::cerr << "warning: cuFFT disabled, falling back to FFTW (" << msg << ")\n";
	});
}

//@brief: optional cuFFT state for SepRealFFT3D<double>
class CufftPlan {
public:
	CufftPlan() = default;
	CufftPlan(const CufftPlan&) = delete;
	CufftPlan& operator=(const CufftPlan&) = delete;
	~CufftPlan() { reset(); }

	cufftHandle get() const noexcept { return handle; }

	cufftResult planMany(int rank, int* dimensions, int* inputShape, int inputStride, int inputDistance,
	                    int* outputShape, int outputStride, int outputDistance, cufftType type, int batch, bool sharedWork = false) {
		auto result = cufftCreate(&handle);
		if(result != CUFFT_SUCCESS) return result;
		if(sharedWork) {
			result = cufftSetAutoAllocation(handle, 0);
			if(result != CUFFT_SUCCESS) return result;
		}
		return finish(cufftMakePlanMany(handle, rank, dimensions, inputShape, inputStride, inputDistance,
		                                outputShape, outputStride, outputDistance, type, batch, &workSize));
	}

	cufftResult plan3d(int n, cufftType type) {
		auto result = cufftCreate(&handle);
		if(result != CUFFT_SUCCESS) return result;
		return finish(cufftMakePlan3d(handle, n, n, n, type, &workSize));
	}

	void reset() noexcept {
		if(handle != 0) cufftDestroy(handle);
		handle = 0;
		workSize = 0;
	}

	size_t workspaceBytes() const noexcept { return workSize; }

private:
	// cuFFT can return while the setup of a new plan is still running on the
	// default stream, which nonblocking streams don't wait for. A transform that
	// starts before it is done can fail with an illegal address.
	static cufftResult finish(cufftResult result) {
		if(result != CUFFT_SUCCESS) return result;
		return cudaStreamSynchronize(cudaStreamLegacy) == cudaSuccess ? CUFFT_SUCCESS : CUFFT_SETUP_FAILED;
	}

	size_t workSize = 0;
	cufftHandle handle = 0;
};

// The grouped search runs in either precision. Everything else is double.
template<class T> struct FFTTypes;
template<> struct FFTTypes<double> {
	using Complex = cufftDoubleComplex;
	static constexpr cufftType complexType = CUFFT_Z2Z, realType = CUFFT_Z2D;
	__device__ static constexpr double lowest() { return -DBL_MAX; }
	static cufftResult inverse(cufftHandle plan, Complex* in, Complex* out) { return cufftExecZ2Z(plan, in, out, CUFFT_INVERSE); }
	static cufftResult inverse(cufftHandle plan, Complex* in, double* out) { return cufftExecZ2D(plan, in, out); }
};
template<> struct FFTTypes<float> {
	using Complex = cufftComplex;
	static constexpr cufftType complexType = CUFFT_C2C, realType = CUFFT_C2R;
	__device__ static constexpr float lowest() { return -FLT_MAX; }
	static cufftResult inverse(cufftHandle plan, Complex* in, Complex* out) { return cufftExecC2C(plan, in, out, CUFFT_INVERSE); }
	static cufftResult inverse(cufftHandle plan, Complex* in, float* out) { return cufftExecC2R(plan, in, out); }
};

// One pattern per grid row. Block partials carry the original linear
// index, so ties select the same first maximum as the full-grid search.
template<class T> using PeakPair = cub::KeyValuePair<int, T>;
constexpr int peakThreads = 256;
template<class T> using PeakReduce = cub::BlockReduce<PeakPair<T>, peakThreads>;

// Two Hermitian rows A and B can share one complex inverse.
// Form A+iB, including the conjugate half, while inserting gaps.
template<class Complex>
__global__ inline void pairSpectrum(const Complex* packed,
                                   Complex* spectrum, int n, int rows, int period, int step, int planes) {
	const int r = 2 * blockIdx.x;
	// The Y transform writes [y][k][pattern][order]. Adjacent threads
	// can load adjacent orders, including across a pair of rows.
	const int half = rows / n;
	const size_t stride = size_t(gridDim.y) * planes;
	const size_t offset = size_t(blockIdx.y) * planes;
	const auto* a = packed + offset + ((r % n) * half + r / n) * stride;
	const auto* b = r + 1 < rows ? packed + offset + (((r + 1) % n) * half + (r + 1) / n) * stride : nullptr;
	auto* dst = spectrum + (size_t(blockIdx.y) * gridDim.x + blockIdx.x) * period;
	for(int m = threadIdx.x; m <= period / 2; m += blockDim.x) {
		const int plane = m / step;
		Complex x{0,0}, y{0,0};
		if(plane < planes && plane * step == m) {
			x = a[plane];
			if(b) y = b[plane];
		}
		if(!m) dst[0] = {x.x, y.x};
		else {
			dst[m] = {x.x - y.y, x.y + y.x};
			dst[period - m] = {x.x + y.y, y.x - x.y};
		}
	}
}

// Pass this thread's share of one pattern's normalized grid to visit(index, value).
template<class T, class Visit>
__device__ inline void visitGrid(const T* values, const T* scale,
                                 int side, int period, int count, bool paired, Visit visit) {
	if(paired) {
		// The real and imaginary components are consecutive rows.
		// Skip the unused imaginary row when the row count is odd.
		const int rows = count / period;
		const int pairs = (rows + 1) / 2;
		const auto* data = reinterpret_cast<const typename FFTTypes<T>::Complex*>(values) + size_t(blockIdx.y) * pairs * period;
		// Assign whole row pairs to a block. Compute the column once so
		// index reconstruction needs no division inside the reduction.
		const int tile = max(1, int(blockDim.x) / period);
		const int offset = threadIdx.x / period;
		if(offset < tile) {
			for(int x = threadIdx.x - offset * period; x < period; x += blockDim.x) {
				for(int p = blockIdx.x * tile + offset; p < pairs; p += gridDim.x * tile) {
					const int idx = 2 * p * side + x;
					const auto v = data[p * period + x];
					visit(idx, v.x * scale[idx]);
					if(2*p + 1 < rows) visit(idx + side, v.y * scale[idx + side]);
				}
			}
		}
	} else {
		values += size_t(blockIdx.y) * count;
		const unsigned stride = blockDim.x * gridDim.x;
		for(unsigned i = blockIdx.x * blockDim.x + threadIdx.x; i < unsigned(count); i += stride) {
			const int idx = period == side ? i : i + (i / period) * (side - period);
			visit(idx, values[i] * scale[idx]);
		}
	}
}

template<class T>
__global__ inline void peakPartials(const T* values, const T* scale,
                                     PeakPair<T>* partials, int side, int period, int count, bool paired) {
	__shared__ typename PeakReduce<T>::TempStorage temp;
	PeakPair<T> best{INT_MAX, FFTTypes<T>::lowest()};
	visitGrid(values, scale, side, period, count, paired, [&best](int idx, T value) {
		best = cub::ArgMax()(best, PeakPair<T>{idx, value});
	});
	best = PeakReduce<T>(temp).Reduce(best, cub::ArgMax());
	if(threadIdx.x == 0) partials[blockIdx.y * gridDim.x + blockIdx.x] = best;
}

// At beta = 0 and pi only the sum or difference of alpha and gamma matters,
// so every row of the slice repeats the rotations in its first row.
__host__ __device__ inline bool repeatsRotation(int index, int side) {
	const int plane = side * side;
	const int k = index / plane;
	return (k == 0 || 2 * k == side) && index % plane >= side;
}

// List every rotation that rounding could have ranked below the maximum.
// Use the block layout of peakPartials: only blocks whose own maximum lies
// within the margin read their share of the grid again.
template<class T>
__global__ inline void listCandidates(const T* values, const T* scale, const PeakPair<T>* partials, Peak* peaks,
                                      int side, int period, int count, bool paired, T margin) {
	Peak& peak = peaks[blockIdx.y];
	const T best = T(peak.maximum.value);
	const T limit = best - margin * best;
	// Leave the list empty for blank or invalid patterns.
	if(!(best > 0) || !(partials[blockIdx.y * gridDim.x + blockIdx.x].value >= limit)) return;
	visitGrid(values, scale, side, period, count, paired, [&peak, limit, side](int idx, T value) {
		if(value >= limit && !repeatsRotation(idx, side)) {
			const int i = atomicAdd(&peak.candidates, 1);
			if(i < peakCandidates) peak.keys[i] = idx;
		}
	});
}

template<class T>
__global__ inline void finishPeaks(const PeakPair<T>* partials, int blocks,
                                   const T* values, const T* scale, Peak* peaks,
                                   int side, int half, int period, bool paired) {
	__shared__ typename PeakReduce<T>::TempStorage temp;
	__shared__ int center;
	partials += blockIdx.x * blocks;
	const int rows = side * half;
	values += size_t(blockIdx.x) * (paired ? rows + (rows & 1) : rows) * period;
	PeakPair<T> best{INT_MAX, FFTTypes<T>::lowest()};
	for(int i = threadIdx.x; i < blocks; i += blockDim.x) best = cub::ArgMax()(best, partials[i]);
	best = PeakReduce<T>(temp).Reduce(best, cub::ArgMax());
	if(threadIdx.x == 0) {
		// No finite maximum (e.g. a blank input) must never address
		// a sentinel location while gathering the neighborhood.
		if(best.key == INT_MAX) best = PeakPair<T>{0, values[0] * scale[0]};
		peaks[blockIdx.x].maximum = {best.key, best.value};
		// Double precision settles the maximum. listCandidates fills in the rest.
		peaks[blockIdx.x].candidates = std::is_same_v<T, double>;
		peaks[blockIdx.x].keys[0] = best.key;
		center = best.key;
	}
	__syncthreads();
	if(threadIdx.x < 27) {
		const size_t idx = neighborhoodIndex(center, threadIdx.x, side, half);
		const size_t row = idx / side;
		const size_t x = idx % period;
		const size_t offset = paired ? (row / 2 * period + x) * 2 + row % 2 : row * period + x;
		peaks[blockIdx.x].neighbors[threadIdx.x] = values[offset] * scale[idx];
	}
}

// The two complex transforms only visit nonzero m planes. Reinsert
// symmetry gaps when writing the half spectrum for the real transform.
template<class Complex>
__global__ inline void expandSpectrum(const Complex* packed,
                                    Complex* spectrum, int n, int h, int step, int planes) {
	const int k = blockIdx.y;
	const int y = blockIdx.x;
	const size_t planeBase = (size_t(k) * gridDim.z + blockIdx.z) * planes;
	const size_t row = (size_t(blockIdx.z) * gridDim.y + k) * n + y;
	for(int m = threadIdx.x; m < h; m += blockDim.x) {
		const int plane = m / step;
		const bool active = plane < planes && plane * step == m;
		spectrum[row * h + m] = active
			? packed[(planeBase + plane) * n + y] : Complex{0, 0};
	}
}

__global__ inline void repeatRows(double* signal, int n, int period) {
	auto* row = signal + (size_t(blockIdx.y) * n + blockIdx.x) * n;
	for(int x = period + threadIdx.x; x < n; x += blockDim.x) row[x] = row[x % period];
}

// Workers take turns launching pattern groups on one shared queue. Groups that
// overlap on the device compete for its cache, which slows every step. Since
// groups run one at a time, they also share scratch buffers.
struct Queue {
	std::mutex mtx; // Held while reserving buffers or launching a group.
	cuda::Stream stream;
	cuda::DeviceBuffer<cufftDoubleComplex> spectrum;
	cuda::DeviceBuffer<double> real;

	~Queue() { if(stream.get() != nullptr) cudaStreamSynchronize(stream.get()); }

	bool reserve(size_t spectrumCount, size_t realCount) {
		if(spectrumCount <= spectrum.capacity() && realCount <= real.capacity()) return true;
		// Growing a buffer releases memory that queued groups may still use.
		return cudaStreamSynchronize(stream.get()) == cudaSuccess && spectrum.reserve(spectrumCount) == cudaSuccess &&
		       real.reserve(realCount) == cudaSuccess;
	}
};

// The queue lasts as long as any worker uses it.
inline std::shared_ptr<Queue> joinQueue() {
	static std::mutex mtx;
	static std::weak_ptr<Queue> shared;
	std::lock_guard<std::mutex> lock(mtx);
	auto queue = shared.lock();
	if(!queue) {
		queue = std::make_shared<Queue>();
		if(queue->stream.create(cudaStreamNonBlocking) != cudaSuccess) return {};
		shared = queue;
	}
	return queue;
}

struct Plan {
	int vN = 0;
	int vH = 0;
	size_t realCount = 0;
	cuda::DeviceBuffer<double> dReal;
	cuda::DeviceBuffer<cufftDoubleComplex> dSpec;
	cuda::DeviceBuffer<cufftDoubleComplex> dGln;
	bool assemblyFailed = false;
	bool resident = false;
	bool downloaded = false;
	cuda::DeviceBuffer<double> dGatherVal;
	cuda::DeviceBuffer<unsigned char> dReduceTmp;
	cuda::DeviceBuffer<PeakPair<double>> partials;
	struct FreePinned {
		void operator()(Peak* ptr) const { cudaFreeHost(ptr); }
	};
	cuda::DeviceBuffer<Peak> dPeak;
	std::unique_ptr<Peak, FreePinned> hostPeak;
	size_t reduceTmpBytes = 0;
	cuda::Stream stream;
	// Groups upload on this worker's stream, then compute and read back on the
	// shared one. Do not make the worker's stream wait for the shared one, for
	// example to read back there. That delays the uploads of other workers.
	std::shared_ptr<Queue> queue;
	cuda::Event uploaded, finished;
	CufftPlan pX;
	CufftPlan pY;
	CufftPlan pZ;
	CufftPlan pXYZ;
	cuda::DeviceBuffer<unsigned char> packedWork;
	CufftPlan packedZ, packedY, packedX;
	int packedStep = 0, xPeriod = 0;
	int packedPlanes = 0, packedBatch = 0;
	bool compactRows = false, paired = false;
	bool packedSingle = false; // The buffers then hold float data.
	std::vector<cufftComplex> singleGln;
	bool enableFull3d = true;
	std::atomic<bool> ready{false};
	std::mutex mtx;

	Plan(const int n, const int h) : vN(n), vH(h) {
		enableFull3d = runtimeOptions().cufftFull3d;

		int devCount = 0;
		const cudaError_t devErr = cudaGetDeviceCount(&devCount);
		if(cudaSuccess != devErr || devCount <= 0) {
			warnCufftFallback(cudaSuccess == devErr ? "no CUDA devices" : cudaGetErrorString(devErr));
			return;
		}

		realCount = size_t(vN) * vN * vH;
		if(cudaSuccess != stream.create(cudaStreamNonBlocking)) {
			warnCufftFallback("cudaStreamCreateWithFlags failed for cuFFT backend");
			return;
		}
		ready = true;
	}

	// Only the uncompressed path needs a full half-spectrum. The
	// packed path sizes both buffers from the active Fourier orders.
	bool prepareSpectrum() {
		if(!ready) return false;
		if(dSpec.reserve(realCount) == cudaSuccess) return true;
		warnCufftFallback("cudaMalloc failed for cuFFT spectra buffer");
		cleanup();
		return false;
	}

	~Plan() { drain(); }

	// Wait for all work that uses this worker's buffers.
	void drain() noexcept {
		if(stream.get() != nullptr) cudaStreamSynchronize(stream.get());
		if(queue) cudaStreamSynchronize(queue->stream.get());
	}

	//@brief        : run inverse transform on cuFFT backend
	//@param spectra: host spectra input
	//@param signal : host signal output
	//@param dx     : yz plane stride
	//@param copyOut: true/false to copy/not copy output back to host
	//@return       : true if cuFFT execution succeeded
	bool inverse(std::complex<double>* spectra, double* signal, const size_t dx, const bool copyOut = true) {
		std::lock_guard<std::mutex> lock(mtx);
		if(!prepareSpectrum()) return false;
		if(cudaSuccess != cudaMemcpyAsync(dSpec.get(), (cufftDoubleComplex*)spectra, realCount * sizeof(cufftDoubleComplex), cudaMemcpyHostToDevice, stream.get())) {
			warnCufftFallback("cudaMemcpy(H2D) failed in cuFFT execution");
			cleanup();
			return false;
		}
		return runInverseLocked(signal, dx, copyOut);
	}

	// Called by the owning correlator before assembling its device spectrum.
	// One plan per axis covers all active orders. Fall back to the standard
	// layout if the device cannot create the plans or allocate scratch.
	template<class T = double>
	bool preparePacked(int planes, int step, int batch = 1, bool compact = false) {
		using Types = FFTTypes<T>;
		constexpr bool single = std::is_same_v<T, float>;
		if(!ready || step < (compact ? 1 : 2) || step > vH || planes < 1 || planes > (vH + step - 1) / step) return false;
		if(batch < 1 || batch > 65535 || (!compact && batch != 1) || vN * vH > INT_MAX / batch) return false;
		if(planes == packedPlanes && step == packedStep && batch == packedBatch && compact == compactRows && single == packedSingle) return true;
		packedX.reset();
		packedZ.reset();
		packedY.reset();
		packedPlanes = 0;
		if(compact && !queue && !(queue = joinQueue())) return false;
		const int orders = planes * batch;
		int length[] = {vN};
		// With g = gcd(step, N), all nonzero orders are multiples of g.
		// The unnormalized inverse repeats every N/g samples along X.
		xPeriod = vN / std::gcd(vN, step);
		// Odd lengths otherwise need separate C2R preprocessing
		// and unpacking kernels. Pair rows within each pattern.
		paired = compact && (xPeriod & 1);
		int x[] = {xPeriod}, input[] = {paired ? xPeriod : xPeriod / 2 + 1};
		int output[] = {compact ? xPeriod : vN};

		// [pattern][m/step][n][k] -> [k][pattern][m/step][n].
		// The real inverse only needs the first vH slices.
		const int rows = vH * vN;
		const int transforms = batch * (paired ? (rows + 1) / 2 : rows);
		const size_t scratch = size_t(orders) * vN * vN;
		// For paired rows cuFFT transposes the Y output back into the
		// original spectrum buffer, then X runs in place in the real buffer.
		const int yBatch = orders * vH;
		// Both precisions share the buffers, which are sized in doubles.
		const auto doubles = [](size_t values) { return (values * sizeof(T) + sizeof(double) - 1) / sizeof(double); };
		const size_t spectrumSize = paired ? scratch : std::max(scratch, size_t(transforms) * input[0]);
		if(packedZ.planMany(1, length, length, 1, vN, length, orders * vN, 1, Types::complexType, orders * vN, true) != CUFFT_SUCCESS ||
		   packedY.planMany(1, length, length, 1, vN, length, paired ? yBatch : 1, paired ? 1 : vN, Types::complexType, yBatch, true) != CUFFT_SUCCESS ||
		   packedX.planMany(1, x, input, 1, input[0], output, 1, output[0], paired ? Types::complexType : Types::realType, transforms, true) != CUFFT_SUCCESS ||
		   !reservePacked(compact, doubles(spectrumSize), doubles(std::max(2 * scratch, size_t(transforms) * output[0] * (paired ? 2 : 1))))) {
			packedX.reset();
			packedZ.reset();
			packedY.reset();
			return false;
		}
		packedStep = step;
		packedPlanes = planes;
		packedBatch = batch;
		compactRows = compact;
		packedSingle = single;
		return true;
	}

	// Callers must hold queue->mtx when reading the grouped buffers.
	struct Scratch {
		cufftDoubleComplex* spectrum;
		double* real;
		cudaStream_t stream;
	};
	Scratch scratch(bool grouped) const {
		return grouped ? Scratch{queue->spectrum.get(), queue->real.get(), queue->stream.get()}
		               : Scratch{dSpec.get(), dReal.get(), stream.get()};
	}

	// Wait for a turn on the shared queue, after copying a group's input on
	// this worker's stream. Hold the lock until enqueuePeaks returns.
	std::unique_lock<std::mutex> beginGroup() {
		if(!ready || !compactRows || !packedPlanes) return {};
		std::unique_lock<std::mutex> turn(queue->mtx);
		if(uploaded.record(stream.get()) != cudaSuccess ||
		   uploaded.block(queue->stream.get()) != cudaSuccess) turn.unlock();
		return turn;
	}

	// Called only by the worker owning this plan. A group of patterns
	// shares one set of transforms, one readback and one completion wait.
	// A positive margin lists the grid points within that fraction of the maximum.
	template<class T>
	bool enqueuePeaks(const T* scale, T margin = 0) {
		if(!ready || !scale || !compactRows || !packedPlanes || realCount > INT_MAX ||
		   packedSingle != std::is_same_v<T, float>) return false;
		const int count = vN * vH * xPeriod;
		const int blocks = std::min(1024, 1 + (count - 1) / (peakThreads * 8));
		if(!reservePeaks(packedBatch) || !hostPeak ||
		   partials.reserve(size_t(blocks) * packedBatch) != cudaSuccess) return false;
		if(!packedInverse<T>()) return false;
		const auto target = scratch(true);
		const auto* grid = reinterpret_cast<const T*>(target.real);
		auto* best = reinterpret_cast<PeakPair<T>*>(partials.get());
		peakPartials<T><<<dim3(blocks, packedBatch), peakThreads, 0, target.stream>>>(
			grid, scale, best, vN, xPeriod, count, paired);
		if(cudaGetLastError() != cudaSuccess) return false;
		finishPeaks<T><<<packedBatch, peakThreads, 0, target.stream>>>(
			best, blocks, grid, scale, dPeak.get(), vN, vH, xPeriod, paired);
		if(margin > 0) {
			if(cudaGetLastError() != cudaSuccess) return false;
			listCandidates<T><<<dim3(blocks, packedBatch), peakThreads, 0, target.stream>>>(
				grid, scale, best, dPeak.get(), vN, xPeriod, count, paired, margin);
		}
		return cudaGetLastError() == cudaSuccess &&
		       enqueueRead(hostPeak.get(), dPeak.get(), packedBatch * sizeof(Peak), "batch peaks", target.stream) &&
		       finished.record(target.stream) == cudaSuccess;
	}

	const Peak* waitPeaks() {
		return ready && readStatus(finished.wait(), "cudaEventSynchronize", "batch peaks", packedBatch * sizeof(Peak)) ?
		       hostPeak.get() : nullptr;
	}

	//@brief      : run inverse transform using spectra that is already present in dSpec
	//@param signal: host signal output
	//@param dx    : yz plane stride
	//@param copyOut: true/false to copy/not copy output back to host
	//@return     : true if cuFFT execution succeeded
	//@param packed: true for compact planes prepared by preparePacked
	bool inverseDevice(double* signal, const size_t dx, bool copyOut, bool packed = false) {
		std::lock_guard<std::mutex> lock(mtx);
		if(!ready || (packed && (compactRows || !packedPlanes || dx != size_t(packedStep)))) return false;
		return runInverseLocked(signal, dx, copyOut, packed);
	}

private:
	// A failed read can also report an earlier asynchronous kernel error.
	// Keep the operation and status before draining and retiring the plan.
	bool readStatus(cudaError_t error, const char* operation, const char* data, size_t bytes) {
		if(error == cudaSuccess) return true;
		warnCufftFallback(std::string(operation) + " for " + data + " on side " + std::to_string(vN) +
		                  " (" + std::to_string(bytes) + " bytes) failed with " +
		                  cudaGetErrorName(error) + " - " + cudaGetErrorString(error));
		cleanup();
		return false;
	}

	bool enqueueRead(void* dst, const void* src, size_t bytes, const char* data, cudaStream_t from) {
		const auto error = dst && src ? cudaMemcpyAsync(dst, src, bytes, cudaMemcpyDeviceToHost, from)
		                              : cudaErrorInvalidValue;
		return readStatus(error, "cudaMemcpyAsync(D2H)", data, bytes);
	}

	bool finishRead(const char* data, size_t bytes) {
		return readStatus(cudaStreamSynchronize(stream.get()), "cudaStreamSynchronize", data, bytes);
	}

	bool readResult(void* dst, const void* src, size_t bytes, const char* data) {
		return enqueueRead(dst, src, bytes, data, stream.get()) && finishRead(data, bytes);
	}

	// All three transforms execute sequentially on one stream,
	// so only the largest work area needs to be reserved.
	bool reservePacked(bool grouped, size_t spectrumCount, size_t realCount) {
		const auto bytes = std::max({packedX.workspaceBytes(), packedY.workspaceBytes(), packedZ.workspaceBytes()});
		if(packedWork.reserve(bytes) != cudaSuccess) return false;
		// The stream is fixed, but another worker can still resize the buffers.
		const auto targetStream = grouped ? queue->stream.get() : stream.get();
		for(auto* plan : {&packedX, &packedY, &packedZ}) {
			if(cufftSetStream(plan->get(), targetStream) != CUFFT_SUCCESS) return false;
			if(plan->workspaceBytes() && cufftSetWorkArea(plan->get(), packedWork.get()) != CUFFT_SUCCESS) return false;
		}
		if(grouped) {
			std::lock_guard<std::mutex> lock(queue->mtx);
			return queue->reserve(spectrumCount, realCount);
		}
		return dSpec.reserve(spectrumCount) == cudaSuccess && dReal.reserve(realCount) == cudaSuccess;
	}

	// Construct the strided plans only when this worker actually
	// needs the general inverse or falls back from a packed plan.
	bool prepareStrided() {
		if(pX.get()) return true;
		int n[] = {vN}, h[] = {vH};
		if(pZ.planMany(1, n, n, vN * vH, vH, n, 1, vN, CUFFT_Z2Z, vN) != CUFFT_SUCCESS ||
		   pY.planMany(1, n, n, vN, 1, n, vH, vN * vH, CUFFT_Z2Z, vH) != CUFFT_SUCCESS ||
		   pX.planMany(1, n, h, 1, vH, n, 1, vN, CUFFT_Z2D, vN * vH) != CUFFT_SUCCESS ||
		   cufftSetStream(pZ.get(), stream.get()) != CUFFT_SUCCESS ||
		   cufftSetStream(pY.get(), stream.get()) != CUFFT_SUCCESS ||
		   cufftSetStream(pX.get(), stream.get()) != CUFFT_SUCCESS) {
			warnCufftFallback("strided cuFFT plan setup failed");
			cleanup();
			return false;
		}
		return true;
	}

	template<class T>
	bool packedInverse() {
		using Types = FFTTypes<T>;
		using Complex = typename Types::Complex;
		const auto target = scratch(compactRows);
		auto* spectrum = reinterpret_cast<Complex*>(target.spectrum);
		auto* tmp = reinterpret_cast<Complex*>(target.real);
		if(Types::inverse(packedZ.get(), spectrum, tmp) != CUFFT_SUCCESS ||
		   Types::inverse(packedY.get(), tmp, paired ? spectrum : tmp) != CUFFT_SUCCESS) return false;
		if(paired) {
			pairSpectrum<Complex><<<dim3((vH * vN + 1) / 2, packedBatch), 64, 0, target.stream>>>(
				spectrum, tmp, vN, vH * vN, xPeriod, packedStep / (vN / xPeriod), packedPlanes);
			return cudaGetLastError() == cudaSuccess &&
			       Types::inverse(packedX.get(), tmp, tmp) == CUFFT_SUCCESS;
		}
		expandSpectrum<Complex><<<dim3(vN, vH, packedBatch), 128, 0, target.stream>>>(
			tmp, spectrum, vN, xPeriod / 2 + 1, packedStep / (vN / xPeriod), packedPlanes);
		return cudaGetLastError() == cudaSuccess &&
		       Types::inverse(packedX.get(), spectrum, reinterpret_cast<T*>(target.real)) == CUFFT_SUCCESS;
	}

	bool runInverseLocked(double* signal, const size_t dx, bool copyOut, bool packed = false) {
		const int delta = int(std::clamp<size_t>(dx, 1, vH));
		// Strided transforms only need the half cube. Create the full
		// plan and reserve its larger output on the first unit stride.
		const size_t planeCount = size_t(vN) * vN;
		if(delta == 1 && enableFull3d && !pXYZ.get()) {
			if(pXYZ.plan3d(vN, CUFFT_Z2D) != CUFFT_SUCCESS ||
			   cufftSetStream(pXYZ.get(), stream.get()) != CUFFT_SUCCESS ||
			   dReal.reserve(planeCount * vN) != cudaSuccess) {
				pXYZ.reset();
				enableFull3d = false;
			}
		}
		if(delta == 1 && pXYZ.get()) {
			const cufftResult fullRes = cufftExecZ2D(pXYZ.get(), dSpec.get(), dReal.get());
			if(fullRes != CUFFT_SUCCESS) {
				// A failed Z2D may already have overwritten the spectrum.
				warnCufftFallback(std::string("cuFFT full inverse failed: ") + cufftStatusStr(fullRes));
				cleanup();
				return false;
			}
		} else {
			// The separable inverse also uses the output as complex plane scratch.
			if(dReal.reserve(std::max(realCount, 2 * planeCount)) != cudaSuccess) {
				warnCufftFallback("cudaMalloc failed for cuFFT real buffer");
				cleanup();
				return false;
			}
			if(packed) {
				if(!packedInverse<double>()) {
					warnCufftFallback("batched inverse failed");
					cleanup();
					return false;
				}
			} else {
				if(!prepareStrided()) return false;
				auto* tmp = reinterpret_cast<cufftDoubleComplex*>(dReal.get());
				for(int i = 0; i < vH; i += delta) {
					if(cufftExecZ2Z(pZ.get(), dSpec.get() + i, tmp, CUFFT_INVERSE) != CUFFT_SUCCESS ||
					   cufftExecZ2Z(pY.get(), tmp, dSpec.get() + i, CUFFT_INVERSE) != CUFFT_SUCCESS) {
						warnCufftFallback("strided complex inverse failed");
						cleanup();
						return false;
					}
				}
			}
			if(!packed && cufftExecZ2D(pX.get(), dSpec.get(), dReal.get()) != CUFFT_SUCCESS) {
				warnCufftFallback("real inverse failed");
				cleanup();
				return false;
			}
			if(packed && xPeriod < vN) {
				repeatRows<<<dim3(vN, vH), 128, 0, stream.get()>>>(dReal.get(), vN, xPeriod);
				if(cudaGetLastError() != cudaSuccess) {
					warnCufftFallback("repeating inverse rows failed");
					cleanup();
					return false;
				}
			}
		}

		return !copyOut || readResult(signal, dReal.get(), realCount * sizeof(double), "inverse");
	}

public:
	//@brief      : copy current real-space result from device to host
	//@param signal: host destination (size realCount)
	//@return     : true if copy succeeded
	bool copyToHost(double* signal) {
		std::lock_guard<std::mutex> lock(mtx);
		return ready && readResult(signal, dReal.get(), realCount * sizeof(double), "correlation grid");
	}

	//@brief      : gather a scaled/unscaled 3x3x3 neighborhood around a peak index
	//@param ind0 : peak index in current device xc buffer
	//@param scale: optional multiplicative scale buffer (device, length realCount)
	//@param out  : host output buffer of length 27
	//@return     : true if gather succeeded
	bool gatherNeighborhood(const size_t ind0, const double* scale, double* out) {
		std::lock_guard<std::mutex> lock(mtx);
		if(!ready || nullptr == out) return false;
		if(ind0 >= realCount) {
			warnCufftFallback("device neighborhood gather index out of range");
			cleanup();
			return false;
		}

		const size_t n = 27;
		if(!ensureGatherCapacity(n)) return false;
		gatherNeighborhood3x3x3Kernel<<<1, 32, 0, stream.get()>>>(
			dReal.get(),
			scale,
			dGatherVal.get(),
			ind0,
			vN,
			vH
		);
		if(cudaSuccess != cudaGetLastError()) {
			warnCufftFallback("neighborhood gather kernel launch failed");
			cleanup();
			return false;
		}
		return readResult(out, dGatherVal.get(), n * sizeof(double), "neighborhood");
	}

	//@brief   : find argmax of pointwise-scaled xc and gather 3x3x3 neighborhood around it
	//@param scale: device pointer to multiplicative scale values (length realCount)
	//@param idx  : location to write linear index of max
	//@param val  : location to write max value
	//@param out  : host output buffer of length 27 (k-major then n then m)
	//@return     : true if reduction+gather succeeded
	bool maxScaledNeighborhood(const double* scale, size_t& idx, double& val, double* out) {
		std::lock_guard<std::mutex> lock(mtx);
		if(!ready || 0 == realCount || nullptr == scale || nullptr == out) return false;
		if(realCount > size_t(std::numeric_limits<int>::max())) {
			warnCufftFallback("scaled max reduction exceeded supported index range");
			cleanup();
			return false;
		}
		if(!ensureReduceCapacity(scale)) return false;

		auto begin = thrust::make_counting_iterator<int>(0);
		auto scaledBegin = thrust::make_transform_iterator(begin, DeviceScaledValueTransform{dReal.get(), scale});
		const cudaError_t redErr = cub::DeviceReduce::ArgMax(
			static_cast<void*>(dReduceTmp.get()),
			reduceTmpBytes,
			scaledBegin,
			partials.get(),
			int(realCount),
			stream.get()
		);
		if(cudaSuccess != redErr || cudaSuccess != cudaGetLastError()) {
			warnCufftFallback("DeviceReduce::ArgMax failed while finding scaled xc peak");
			cleanup();
			return false;
		}

		gatherNeighborhood3x3x3FromPairKernel<<<1, 32, 0, stream.get()>>>(
			dReal.get(),
			scale,
			dPeak.get(),
			partials.get(),
			vN,
			vH
		);
		if(cudaSuccess != cudaGetLastError()) {
			warnCufftFallback("neighborhood gather kernel launch failed after scaled argmax");
			cleanup();
			return false;
		}

		// Read the peak and its interpolation samples in a single transfer.
		Peak fallback;
		auto* result = hostPeak ? hostPeak.get() : &fallback;
		if(!readResult(result, dPeak.get(), sizeof(Peak), "scaled peak")) return false;
		idx = static_cast<size_t>(result->maximum.key);
		val = result->maximum.value;
		std::copy_n(result->neighbors, 27, out);
		return true;
	}

	//@brief   : find max element in current device xc buffer
	//@param idx: location to write linear index of max
	//@param val: location to write max value
	//@return   : true if max search succeeded
	bool maxIndex(size_t& idx, double& val) {
		std::lock_guard<std::mutex> lock(mtx);
		if(!ready || 0 == realCount) return false;
		thrust::device_ptr<double> begin(dReal.get());
		thrust::device_ptr<double> end(dReal.get() + realCount);
		auto iter = thrust::max_element(thrust::cuda::par.on(stream.get()), begin, end);
		idx = size_t(iter - begin);
		return readResult(&val, dReal.get() + idx, sizeof(double), "peak");
	}

private:
	bool ensureGatherCapacity(const size_t n) {
		if(cudaSuccess != dGatherVal.reserve(n)) {
			warnCufftFallback("cudaMalloc failed for gather buffers");
			cleanup();
			return false;
		}
		return true;
	}

	bool reservePeaks(size_t count) {
		if(dPeak.capacity() >= count) return true;
		if(dPeak.reserve(count) != cudaSuccess) return false;
		hostPeak.reset();
		void* pinned = nullptr;
		if(cudaSuccess == cudaMallocHost(&pinned, count * sizeof(Peak))) {
			hostPeak.reset(new (pinned) Peak[count]);
		} else {
			cudaGetLastError(); // Single-pattern reads can still use pageable memory.
		}
		return true;
	}

	bool ensureReduceCapacity(const double* scale) {
		if(!reservePeaks(1) || partials.reserve(1) != cudaSuccess) {
			warnCufftFallback("cudaMalloc failed for scaled argmax output buffer");
			cleanup();
			return false;
		}
		if(nullptr != dReduceTmp.get() && reduceTmpBytes > 0) return true;

		auto begin = thrust::make_counting_iterator<int>(0);
		auto scaledBegin = thrust::make_transform_iterator(begin, DeviceScaledValueTransform{dReal.get(), scale});
		size_t tmpBytes = 0;
		const cudaError_t redErr = cub::DeviceReduce::ArgMax(
			nullptr,
			tmpBytes,
			scaledBegin,
			partials.get(),
			int(realCount),
			stream.get()
		);
		if(cudaSuccess != redErr) {
			warnCufftFallback("failed to size scaled argmax reduction workspace");
			cleanup();
			return false;
		}
		if(cudaSuccess != dReduceTmp.reserve(tmpBytes)) {
			warnCufftFallback("cudaMalloc failed for scaled argmax reduction workspace");
			cleanup();
			return false;
		}
		reduceTmpBytes = tmpBytes;
		return true;
	}

	void cleanup() noexcept {
		ready = false;
		drain();
		pX.reset();
		pY.reset();
		pZ.reset();
		pXYZ.reset();
		packedZ.reset();
		packedY.reset();
		packedX.reset();
		packedWork.reset();
		stream.reset();
		dReal.reset();
		dSpec.reset();
		dGln.reset();
		dGatherVal.reset();
		dReduceTmp.reset();
		partials.reset();
		dPeak.reset();
		hostPeak.reset();
		reduceTmpBytes = 0;
	}
};

} // namespace emsphinx::accelerator
