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

#ifndef _FFTW_WRAP_
#define _FFTW_WRAP_

#include <complex>
#include <memory>
#include <type_traits>
#include <vector>

#include "fftw3.h"
#include <cstdint>
#include <limits>
#include <stdexcept>
#ifdef EMSPHINX_USE_CUFFT
#include <atomic>
#include <cfloat>
#include <climits>
#include <new>
#include <numeric>
#include "cuda_resources.hpp"
#include "portability/options.hpp"
#include <cufft.h>
#include <thrust/device_ptr.h>
#include <thrust/execution_policy.h>
#include <thrust/extrema.h>
#include <thrust/functional.h>
#include <thrust/gather.h>
#include <thrust/iterator/counting_iterator.h>
#include <thrust/iterator/transform_iterator.h>
#include <thrust/transform.h>
#include <cub/device/device_reduce.cuh>
#include <cub/block/block_reduce.cuh>
#endif

//preprocessor macros to use fftw float, double, and/or long
//these can be hard coded here if needed but should be define by cmake
// #define EM_USE_F
// #define EM_USE_D
// #define EM_USE_L

namespace fft {
	namespace flag {
		enum class Plan {
			Estimate   = FFTW_ESTIMATE   ,//only estimate fastest algorithm (fastest plan creation but slowest execution)
			Measure    = FFTW_MEASURE    ,//measure a few paths to determine fastest algorithm [~seconds to create]
			Patient    = FFTW_PATIENT    ,//measure many paths to determine fastest algorithm [several times slower than measure]
			Exhaustive = FFTW_EXHAUSTIVE ,//measure all paths to determine fastest algorithm (slowest plan creation but fastest execution) [significantly longer]
			// WisdomOnly = FFTW_WISDOM_ONLY,//only create a plan if wisdom is available
		};
		
		enum class Input {
			Destroy   = FFTW_DESTROY_INPUT ,//out of place transforms can destroy input
			Preserve  = FFTW_PRESERVE_INPUT,//out of place transform must preserve input
			// Unaligned = FFTW_UNALIGNED     ,//prevent special alignment restrictions (disables SIMD acceleration)
		};
	}

	namespace detail {
		//templated helper to hold an fftw plan
		template <typename Real> struct Plan {static_assert(std::is_same<Real, float>::value || std::is_same<Real, double>::value || std::is_same<Real, long double>::value, "Real must be float, double");};

		//helper to manage fftw wisdom
		template <typename Real>
		struct Wisdom {
			//@brief: import existing wisdom from a file
			void read();

			//@brief: export accumulated wisdom to a file
			void write();

			Wisdom() {read();}//import existing wisdom on creation
			~Wisdom() {write();}//export existing wisdom on cleanup

			//@brief    : custom signal handler for file reading
			//@param sig: signal number (SIGILL)
			//@note     : converts to exception in case the wisdom file contains SIMD -> illegal instruction
			static void IllegalInstructionHandler(int sig);
		};

		//single global instance for types of interest to automatically load/save wisdom
	#ifdef EM_USE_F
		Wisdom<     float > fWisdom;
	#endif
	#ifdef EM_USE_D
		Wisdom<     double> dWisdom;
	#endif
	#ifdef EM_USE_L
		Wisdom<long double> lWisdom;
	#endif
	}

	//@brief   : load FFT wisdom
	//@param fn: file to import wisdom from
	template <typename Real> void loadWisdom(char const * fn);

	//@brief   : export FFT wisdom
	//@param fn: file to export wisdom to
	template <typename Real> void saveWisdom(char const * fn);

	//@brief: remove FFT wisdom
	template <typename Real> void clearWisdom();

	//@brief: find the closest FFT size that is fast
	//@param x: minimum FFT
	//@return : smallest fast FFT size that is greater or equal to x
	uint32_t fastSize(const uint32_t x);

	//helper to allow stl containers with fftw_malloc
	template <class T> struct allocator {
		typedef T value_type;//typedef for allocator_traits
		                          allocator(                   ) noexcept {                                       }//constructor for allocator_traits
		template <class U>        allocator(const allocator<U>&) noexcept {                                       }//template constructor for allocator_traits
		                   T*     allocate (      size_t n     )          {return (T*) fftw_malloc(n * sizeof(T));}//allocate with fftw_malloc instead of new
		                   void deallocate (T* p, size_t n     )          {            fftw_free  ((void*) p    );}//free with fftw_free instead of delete
	};
	template<class T> using vector = std::vector<T, allocator<T> >;//use fft::vector<T> instead of std::vector<T> to use fftw allocation

	//templated helper to wrap a pair of forward/reverse transformations for real data
	template <typename Real> struct RealFFT {
		detail::Plan<Real> pFor, pInv;

		//@brief        : construct the forward and reverse FFT plans
		//@param n      : length of FFT
		//@param pFlag  : fft planning flag
		//@param destroy: can the input be destroyed during execution
		RealFFT(const size_t n, const flag::Plan pFlag, const bool destroy = false);

		//@brief        : compute an FFT from input data
		//@param signal : data to compute FFT of
		//@param spectra: location to write FFT of signal
		void forward(Real* signal, std::complex<Real>* spectra) const;

		//@brief        : compute an inverse FFT from input FFT
		//@param spectra: spectra to reconstruct signal from
		//@param signal : location to write reconstructed data
		void inverse(std::complex<Real>* spectra, Real* signal) const;
	};

	//templated helper to wrap an inverse transformation of 3D real data
	template <typename Real> struct RealFFT3D {
		detail::Plan<Real> pInv;

		//@brief      : construct the forward and reverse FFT plans
		//@param n    : side length of 3D FFT
		//@param pFlag: fft planning flag
		RealFFT3D(const size_t n, const flag::Plan pFlag);//mutli dimensional c2r transforms cannot preserve input

		//@brief        : compute an inverse FFT from input FFT
		//@param spectra: spectra to reconstruct signal from
		//@param signal : location to write reconstructed data
		void inverse(std::complex<Real>* spectra, Real* signal) const;
	};

	namespace detail {
		struct CufftSepRealFFT3DDoubleState;
		inline int checkedSide(size_t n) {
			// FFTW and cuFFT many-transform strides are signed ints.
			if(n < 2 || n > size_t(std::numeric_limits<int>::max()) / (n / 2 + 1))
				throw std::invalid_argument("invalid separable FFT side length");
			return static_cast<int>(n);
		}
	}

	// Inverse transform with a separate plan for each dimension.
	template <typename Real> struct SepRealFFT3D {
		const int vN, vH;//full and halfcomplex sizes
		detail::Plan<Real> pX, pY, pZ;//planes for transforms along x, y, and z axis
#ifdef EMSPHINX_USE_CUFFT
		std::unique_ptr<detail::CufftSepRealFFT3DDoubleState> gpuState;//optional cuFFT backend state (double specialization)
#endif

		//@brief      : construct the FFT plans
		//@param n    : side length of 3D FFT
		//@param pFlag: fft planning flag
		SepRealFFT3D(const size_t n, const flag::Plan pFlag);//mutli dimensional c2r transforms cannot preserve input

		//@brief        : compute an inverse FFT from input FFT
		//@param spectra: spectra to reconstruct signal from
		//@param signal : location to write reconstructed data
		//@param dx     : frequency of YZ planes with non zero elements
		void inverse(std::complex<Real>* spectra, Real* signal, const size_t dx = 1) const;
	};

	template <typename Real> struct DCT2D {
		detail::Plan<Real> plan;

		//@brief        : construct DCT plan
		//@param width  : 2d array width (fast index)
		//@param height : 2d array height (slow index)
		//@param pFlag  : fft planning flag
		//@param reverse: true/false for reverse/forward cosine transform
		//@param destroy: can the input be destroyed during execution
		DCT2D(const size_t width, const size_t height, const flag::Plan pFlag, const bool reverse, const bool destroy = false);

		//@brief       : execute the planned cosine transform on a new array
		//@param input : input signal/spectra
		//@param output: location to write output signal/spectra
		void execute(Real* input, Real* output) const;
	};

	template <typename Real> struct DCT {
		detail::Plan<Real> plan;

		//@brief        : construct DCT plan
		//@param length : 1d array size
		//@param pFlag  : fft planning flag
		//@param reverse: true/false for reverse/forward cosine transform
		//@param destroy: can the input be destroyed during execution
		DCT(const size_t length, const flag::Plan pFlag, const bool reverse, const bool destroy = false);

		//@brief       : execute the planned cosine transform on a new array
		//@param input : input signal/spectra
		//@param output: location to write output signal/spectra
		void execute(Real* input, Real* output) const;
	};
}

////////////////////////////////////////////////////////////////////////
//                          Implementations                           //
////////////////////////////////////////////////////////////////////////

#include <vector>
#include <fstream>
#include <iostream>
#include <mutex>
#include <set>
#include <algorithm>
#include <csignal>

#include "sysnames.hpp"

namespace fft {
	namespace detail {
		inline std::mutex& fftwPlannerMutex() {
			static std::mutex mutex;
			return mutex;
		}

		template <typename Handle, void (*Destroy)(Handle)>
		struct FftwPlan {
			Handle p = nullptr;

			FftwPlan() = default;
			void adopt(Handle handle) {
				if(!handle) throw std::runtime_error("FFTW plan creation failed");
				p = handle;
			}
			FftwPlan(const FftwPlan&) = delete;
			FftwPlan& operator=(const FftwPlan&) = delete;
			~FftwPlan() {
				if(p == nullptr) return;
				std::lock_guard<std::mutex> lock(fftwPlannerMutex());
				Destroy(p);
			}
		};

	#ifdef EM_USE_F
		template <> struct Plan<float> : FftwPlan<fftwf_plan, fftwf_destroy_plan> {};
	#endif
	#ifdef EM_USE_D
		template <> struct Plan<double> : FftwPlan<fftw_plan, fftw_destroy_plan> {};
	#endif
	#ifdef EM_USE_L
		template <> struct Plan<long double> : FftwPlan<fftwl_plan, fftwl_destroy_plan> {};
	#endif

			//@brief    : custom signal handler for file reading
			//@param sig: signal number (SIGILL)
			//@note     : converts to exception in case the wisdom file contains SIMD -> illegal instruction
	#ifdef EM_USE_F
		template <> void Wisdom<     float >::IllegalInstructionHandler(int sig) {
			if(SIGILL == sig) {
				const std::string fileName = getSharedDataDir() + "fftwf.wisdom";
				throw std::runtime_error("illegal instruction while reading wisdom from " + fileName + ", try deleting wisdom file");
			}
			exit(sig);
		}
	#endif
	#ifdef EM_USE_D
		template <> void Wisdom<     double>::IllegalInstructionHandler(int sig) {
			if(SIGILL == sig) {
				const std::string fileName = getSharedDataDir() + "fftw.wisdom";
				throw std::runtime_error("illegal instruction while reading wisdom from " + fileName + ", try deleting wisdom file");
			}
			exit(sig);
		}
	#endif
	#ifdef EM_USE_L
		template <> void Wisdom<long double>::IllegalInstructionHandler(int sig) {
			if(SIGILL == sig) {
				const std::string fileName = getSharedDataDir() + "fftwl.wisdom";
				throw std::runtime_error("illegal instruction while reading wisdom from " + fileName + ", try deleting wisdom file");
			}
			exit(sig);
		}
	#endif

		//@brief: helper function to check if a file exists
		//@param name: name of file to look for
		//@return: true/false if file does/doesn't exist
			bool fileExists(std::string name) {
				std::ifstream is(name);
				return is.good();
			}

		//@brief: RAII signal handler scope for wisdom import
		struct SigIllGuard {
			using Handler = void(*)(int);
			Handler prev;
			explicit SigIllGuard(Handler handler) : prev(std::signal(SIGILL, handler)) {}
			~SigIllGuard() {std::signal(SIGILL, prev);}
		};

		//@brief            : guarded wisdom import helper
		//@param fileName   : wisdom file path
		//@param importFn   : FFTW import function pointer
		//@param sigIllHandler: SIGILL handler for SIMD mismatch
		//@param throwOnFail: true to throw on import failure, false to warn and continue
		//@return           : true on successful import
		template <typename ImportFn>
		bool importWisdomFile(const std::string& fileName, ImportFn importFn, SigIllGuard::Handler sigIllHandler, const bool throwOnFail) {
			std::lock_guard<std::mutex> lock(fftwPlannerMutex());
			if(!fileExists(fileName)) return false;
			SigIllGuard guard(sigIllHandler);
			const bool imported = importFn(fileName.c_str());
			if(imported) return true;

			const std::string msg = "failed to read wisdom from " + fileName + ", try deleting wisdom file";
			if(throwOnFail) throw std::runtime_error(msg);
			std::cerr << "warning: " << msg << ", ignoring wisdom file\n";
			return false;
		}

#ifdef EMSPHINX_USE_CUFFT
			inline bool cufftRequested() {
				return emsphinx::runtimeOptions().fftBackend == emsphinx::FFTBackend::CuFFTPreferred;
			}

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
			//@param out  : device output buffer (length 27), order k-major then n then m
			//@param pair : device argmax pair; pair->key is center index
			//@param slP  : full cube side length
			//@param bwP  : half-size (first dimension valid range)
			__global__ inline void gatherNeighborhood3x3x3FromPairKernel(
				const double* __restrict__ xc,
				const double* __restrict__ scale,
				double* __restrict__ out,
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
				out[t] = v;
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
					case CUFFT_INCOMPLETE_PARAMETER_LIST: return "CUFFT_INCOMPLETE_PARAMETER_LIST";
					case CUFFT_INVALID_DEVICE:       return "CUFFT_INVALID_DEVICE";
					case CUFFT_PARSE_ERROR:          return "CUFFT_PARSE_ERROR";
					case CUFFT_NO_WORKSPACE:         return "CUFFT_NO_WORKSPACE";
					case CUFFT_NOT_IMPLEMENTED:      return "CUFFT_NOT_IMPLEMENTED";
					case CUFFT_LICENSE_ERROR:        return "CUFFT_LICENSE_ERROR";
					case CUFFT_NOT_SUPPORTED:        return "CUFFT_NOT_SUPPORTED";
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
					return cufftMakePlanMany(handle, rank, dimensions, inputShape, inputStride, inputDistance,
					                         outputShape, outputStride, outputDistance, type, batch, &workSize);
				}

				cufftResult plan3d(int n, cufftType type) {
					auto result = cufftCreate(&handle);
					if(result != CUFFT_SUCCESS) return result;
					return cufftMakePlan3d(handle, n, n, n, type, &workSize);
				}

				void reset() noexcept {
					if(handle != 0) cufftDestroy(handle);
					handle = 0;
					workSize = 0;
				}

				size_t workspaceBytes() const noexcept { return workSize; }

			private:
				size_t workSize = 0;
				cufftHandle handle = 0;
			};

			struct Peak {
				cub::KeyValuePair<int, double> maximum;
				double neighbors[27];
			};

			// One pattern per grid row. Block partials carry the original linear
			// index, so ties select the same first maximum as the full-grid search.
			using PeakPair = cub::KeyValuePair<int, double>;
			constexpr int peakThreads = 256;
			using PeakReduce = cub::BlockReduce<PeakPair, peakThreads>;

			// Two Hermitian rows A and B can share one complex inverse.
			// Form A+iB, including the conjugate half, while inserting gaps.
			__global__ inline void pairSpectrum(const cufftDoubleComplex* packed,
			                                   cufftDoubleComplex* spectrum, int n, int rows, int period, int step, int planes) {
				const int r = 2 * blockIdx.x;
				const size_t stride = size_t(gridDim.y) * planes * n;
				const size_t offset = size_t(blockIdx.y) * planes * n;
				const auto* a = packed + offset + (r / n) * stride + r % n;
				const auto* b = packed + offset + ((r + 1) / n) * stride + (r + 1) % n;
				auto* dst = spectrum + (size_t(blockIdx.y) * gridDim.x + blockIdx.x) * period;
				for(int m = threadIdx.x; m <= period / 2; m += blockDim.x) {
					const int plane = m / step;
					cufftDoubleComplex x{0,0}, y{0,0};
					if(plane < planes && plane * step == m) {
						x = a[plane * n];
						if(r + 1 < rows) y = b[plane * n];
					}
					if(!m) dst[0] = {x.x, y.x};
					else {
						dst[m] = {x.x - y.y, x.y + y.x};
						dst[period - m] = {x.x + y.y, y.x - x.y};
					}
				}
			}

			__global__ inline void peakPartials(const double* values, const double* scale,
			                                     PeakPair* partials, int side, int period, int count, bool paired) {
				__shared__ PeakReduce::TempStorage temp;
				const unsigned start = blockIdx.x * blockDim.x + threadIdx.x;
				const unsigned stride = blockDim.x * gridDim.x;
				PeakPair best{INT_MAX, -DBL_MAX};
				if(paired) {
					// The real and imaginary components are consecutive rows.
					// Skip the unused imaginary row when the row count is odd.
					const int rows = count / period;
					const unsigned pairs = ((rows + 1) / 2) * period;
					const auto* data = reinterpret_cast<const cufftDoubleComplex*>(values) + size_t(blockIdx.y) * pairs;
					for(unsigned i = start; i < pairs; i += stride) {
						const int row = 2 * (i / period);
						const int idx = row * side + i % period;
						const auto v = data[i];
						best = cub::ArgMax()(best, PeakPair{idx, v.x * scale[idx]});
						if(row + 1 < rows) best = cub::ArgMax()(best, PeakPair{idx + side, v.y * scale[idx + side]});
					}
				} else {
					values += size_t(blockIdx.y) * count;
					for(unsigned i = start; i < unsigned(count); i += stride) {
						const int idx = period == side ? i : i + (i / period) * (side - period);
						best = cub::ArgMax()(best, PeakPair{idx, values[i] * scale[idx]});
					}
				}
				best = PeakReduce(temp).Reduce(best, cub::ArgMax());
				if(threadIdx.x == 0) partials[blockIdx.y * gridDim.x + blockIdx.x] = best;
			}

			__global__ inline void finishPeaks(const PeakPair* partials, int blocks,
			                                   const double* values, const double* scale, Peak* peaks,
			                                   int side, int half, int period, bool paired) {
				__shared__ PeakReduce::TempStorage temp;
				__shared__ int center;
				partials += blockIdx.x * blocks;
				const int rows = side * half;
				values += size_t(blockIdx.x) * (paired ? rows + (rows & 1) : rows) * period;
				PeakPair best{INT_MAX, -DBL_MAX};
				for(int i = threadIdx.x; i < blocks; i += blockDim.x) best = cub::ArgMax()(best, partials[i]);
				best = PeakReduce(temp).Reduce(best, cub::ArgMax());
				if(threadIdx.x == 0) {
					// No finite maximum (e.g. a blank input) must never address
					// a sentinel location while gathering the neighborhood.
					if(best.key == INT_MAX) best = PeakPair{0, values[0] * scale[0]};
					peaks[blockIdx.x].maximum = best;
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
			__global__ inline void expandSpectrum(const cufftDoubleComplex* packed,
			                                    cufftDoubleComplex* spectrum, int n, int h, int step, int planes) {
				const int k = blockIdx.y;
				const int y = blockIdx.x;
				const size_t planeBase = (size_t(k) * gridDim.z + blockIdx.z) * planes;
				const size_t row = (size_t(blockIdx.z) * gridDim.y + k) * n + y;
				for(int m = threadIdx.x; m < h; m += blockDim.x) {
					const int plane = m / step;
					const bool active = plane < planes && plane * step == m;
					spectrum[row * h + m] = active
						? packed[(planeBase + plane) * n + y] : cufftDoubleComplex{0, 0};
				}
			}

			__global__ inline void repeatRows(double* signal, int n, int period) {
				auto* row = signal + (size_t(blockIdx.y) * n + blockIdx.x) * n;
				for(int x = period + threadIdx.x; x < n; x += blockDim.x) row[x] = row[x % period];
			}

			struct CufftSepRealFFT3DDoubleState {
				int vN = 0;
				int vH = 0;
				size_t realCount = 0;
				emsphinx::cuda::DeviceBuffer<double> dReal;
				emsphinx::cuda::DeviceBuffer<cufftDoubleComplex> dSpec;
				emsphinx::cuda::DeviceBuffer<size_t> dGatherIdx;
				emsphinx::cuda::DeviceBuffer<double> dGatherVal;
				emsphinx::cuda::DeviceBuffer<unsigned char> dReduceTmp;
				emsphinx::cuda::DeviceBuffer<PeakPair> partials;
				struct FreePinned {
					void operator()(Peak* ptr) const { cudaFreeHost(ptr); }
				};
				emsphinx::cuda::DeviceBuffer<Peak> dPeak;
				std::unique_ptr<Peak, FreePinned> hostPeak;
				size_t reduceTmpBytes = 0;
				emsphinx::cuda::Stream stream;
				CufftPlan pX;
				CufftPlan pY;
				CufftPlan pZ;
				CufftPlan pXYZ;
				emsphinx::cuda::DeviceBuffer<unsigned char> packedWork;
				CufftPlan packedZ, packedY, packedX;
				int packedStep = 0, xPeriod = 0;
				int packedPlanes = 0, packedBatch = 0;
				bool compactRows = false, paired = false;
				bool enableFull3d = true;
				std::atomic<bool> ready{false};
				std::mutex mtx;

				CufftSepRealFFT3DDoubleState(const int n, const int h) : vN(n), vH(h) {
					enableFull3d = emsphinx::runtimeOptions().cufftFull3d;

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

				~CufftSepRealFFT3DDoubleState() {
					if(stream.get() != nullptr) cudaStreamSynchronize(stream.get());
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
				bool preparePacked(int planes, int step, int batch = 1, bool compact = false) {
					if(!ready || step < (compact ? 1 : 2) || step > vH || planes < 1 || planes > (vH + step - 1) / step) return false;
					if(batch < 1 || batch > 65535 || (!compact && batch != 1) || vN * vH > INT_MAX / batch) return false;
					if(planes == packedPlanes && step == packedStep && batch == packedBatch && compact == compactRows) return true;
					packedX.reset();
					packedZ.reset();
					packedY.reset();
					packedPlanes = 0;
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
					if(packedZ.planMany(1, length, length, 1, vN, length, orders * vN, 1, CUFFT_Z2Z, orders * vN, true) != CUFFT_SUCCESS ||
					   packedY.planMany(1, length, length, 1, vN, length, 1, vN, CUFFT_Z2Z, orders * vH, true) != CUFFT_SUCCESS ||
					   packedX.planMany(1, x, input, 1, input[0], output, 1, output[0], paired ? CUFFT_Z2Z : CUFFT_Z2D, transforms, true) != CUFFT_SUCCESS ||
					   !bindPackedPlans() ||
					   dSpec.reserve(std::max(scratch, size_t(transforms) * input[0])) != cudaSuccess ||
					   dReal.reserve(std::max(2 * scratch, size_t(transforms) * output[0] * (paired ? 2 : 1))) != cudaSuccess) {
						packedX.reset();
						packedZ.reset();
						packedY.reset();
						return false;
					}
					packedStep = step;
					packedPlanes = planes;
					packedBatch = batch;
					compactRows = compact;
					return true;
				}

				// Called only by the worker owning this stream. A group of patterns
				// shares one set of transforms, one readback and one completion wait.
				bool enqueuePeaks(const double* scale) {
					if(!ready || !scale || !compactRows || !packedPlanes || realCount > INT_MAX) return false;
					const int count = vN * vH * xPeriod;
					const int blocks = std::min(1024, 1 + (count - 1) / (peakThreads * 8));
					if(!reservePeaks(packedBatch) || !hostPeak ||
					   partials.reserve(size_t(blocks) * packedBatch) != cudaSuccess) return false;
					if(!packedInverse()) return false;
					peakPartials<<<dim3(blocks, packedBatch), peakThreads, 0, stream.get()>>>(
						dReal.get(), scale, partials.get(), vN, xPeriod, count, paired);
					if(cudaGetLastError() != cudaSuccess) return false;
					finishPeaks<<<packedBatch, peakThreads, 0, stream.get()>>>(
						partials.get(), blocks, dReal.get(), scale, dPeak.get(), vN, vH, xPeriod, paired);
					return cudaGetLastError() == cudaSuccess &&
					       cudaMemcpyAsync(hostPeak.get(), dPeak.get(), packedBatch * sizeof(Peak),
					                       cudaMemcpyDeviceToHost, stream.get()) == cudaSuccess;
				}

				const Peak* waitPeaks() {
					if(!ready || cudaStreamSynchronize(stream.get()) != cudaSuccess) {
						cleanup();
						return nullptr;
					}
					return hostPeak.get();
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
					// All three transforms execute sequentially on this worker's
					// stream, so only the largest work area needs to be reserved.
					bool bindPackedPlans() {
						const auto bytes = std::max({packedX.workspaceBytes(), packedY.workspaceBytes(), packedZ.workspaceBytes()});
						if(packedWork.reserve(bytes) != cudaSuccess) return false;
						for(auto* plan : {&packedX, &packedY, &packedZ}) {
							if(cufftSetStream(plan->get(), stream.get()) != CUFFT_SUCCESS) return false;
							if(plan->workspaceBytes() && cufftSetWorkArea(plan->get(), packedWork.get()) != CUFFT_SUCCESS) return false;
						}
						return true;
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

					bool packedInverse() {
						auto* tmp = reinterpret_cast<cufftDoubleComplex*>(dReal.get());
						if(cufftExecZ2Z(packedZ.get(), dSpec.get(), tmp, CUFFT_INVERSE) != CUFFT_SUCCESS ||
						   cufftExecZ2Z(packedY.get(), tmp, tmp, CUFFT_INVERSE) != CUFFT_SUCCESS) return false;
						if(paired) {
							pairSpectrum<<<dim3((vH * vN + 1) / 2, packedBatch), 64, 0, stream.get()>>>(
								tmp, dSpec.get(), vN, vH * vN, xPeriod, packedStep / (vN / xPeriod), packedPlanes);
							return cudaGetLastError() == cudaSuccess &&
							       cufftExecZ2Z(packedX.get(), dSpec.get(), tmp, CUFFT_INVERSE) == CUFFT_SUCCESS;
						}
						expandSpectrum<<<dim3(vN, vH, packedBatch), 128, 0, stream.get()>>>(
							tmp, dSpec.get(), vN, xPeriod / 2 + 1, packedStep / (vN / xPeriod), packedPlanes);
						return cudaGetLastError() == cudaSuccess &&
						       cufftExecZ2D(packedX.get(), dSpec.get(), dReal.get()) == CUFFT_SUCCESS;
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
								if(!packedInverse()) {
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

						if(copyOut) {
							if(nullptr == signal) {
								warnCufftFallback("cuFFT copyOut requested with null host buffer");
								cleanup();
								return false;
							}
							if(cudaSuccess != cudaMemcpyAsync(signal, dReal.get(), realCount * sizeof(double), cudaMemcpyDeviceToHost, stream.get())) {
								warnCufftFallback("cudaMemcpy(D2H) failed in cuFFT execution");
								cleanup();
								return false;
							}
							if(cudaSuccess != cudaStreamSynchronize(stream.get())) {
								warnCufftFallback("cudaStreamSynchronize failed after cuFFT copyOut");
								cleanup();
								return false;
							}
						}

						return true;
					}

					public:
					//@brief      : copy current real-space result from device to host
					//@param signal: host destination (size realCount)
					//@return     : true if copy succeeded
					bool copyToHost(double* signal) {
						std::lock_guard<std::mutex> lock(mtx);
						if(!ready || nullptr == signal) return false;
						if(cudaSuccess != cudaMemcpyAsync(signal, dReal.get(), realCount * sizeof(double), cudaMemcpyDeviceToHost, stream.get())) {
							warnCufftFallback("cudaMemcpy(D2H) failed while syncing xc");
							cleanup();
							return false;
						}
						if(cudaSuccess != cudaStreamSynchronize(stream.get())) {
							warnCufftFallback("cudaStreamSynchronize failed while syncing xc");
							cleanup();
							return false;
						}
						return true;
					}

				//@brief     : gather a set of scalar elements from current device xc buffer
				//@param idx : linear indices in [0, realCount)
				//@param n   : number of elements
				//@param out : host output buffer of length n
				//@return    : true if gather succeeded
				bool gather(const size_t* idx, const size_t n, double* out) {
					std::lock_guard<std::mutex> lock(mtx);
					if(!ready || nullptr == idx || nullptr == out) return false;
					if(n == 0) return true;

					for(size_t i = 0; i < n; ++i) {
						if(idx[i] >= realCount) {
							warnCufftFallback("device gather index out of range");
							cleanup();
							return false;
						}
					}

					if(!ensureGatherCapacity(n)) return false;
					if(cudaSuccess != cudaMemcpyAsync(dGatherIdx.get(), idx, n * sizeof(size_t), cudaMemcpyHostToDevice, stream.get())) {
						warnCufftFallback("cudaMemcpy(H2D) failed while uploading gather indices");
						cleanup();
						return false;
					}

					thrust::device_ptr<size_t> idxBegin(dGatherIdx.get());
					thrust::device_ptr<size_t> idxEnd  (dGatherIdx.get() + n);
					thrust::device_ptr<double> srcBegin(dReal.get());
					thrust::device_ptr<double> dstBegin(dGatherVal.get());
					thrust::gather(thrust::cuda::par.on(stream.get()), idxBegin, idxEnd, srcBegin, dstBegin);

					if(cudaSuccess != cudaMemcpyAsync(out, dGatherVal.get(), n * sizeof(double), cudaMemcpyDeviceToHost, stream.get())) {
						warnCufftFallback("cudaMemcpy(D2H) failed while gathering xc");
						cleanup();
						return false;
					}
					if(cudaSuccess != cudaStreamSynchronize(stream.get())) {
						warnCufftFallback("cudaStreamSynchronize failed while gathering xc");
						cleanup();
						return false;
					}
					return true;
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
					if(cudaSuccess != cudaMemcpyAsync(out, dGatherVal.get(), n * sizeof(double), cudaMemcpyDeviceToHost, stream.get())) {
						warnCufftFallback("cudaMemcpy(D2H) failed while gathering xc neighborhood");
						cleanup();
						return false;
					}
					if(cudaSuccess != cudaStreamSynchronize(stream.get())) {
						warnCufftFallback("cudaStreamSynchronize failed while gathering xc neighborhood");
						cleanup();
						return false;
					}
					return true;
				}

					//@brief   : scale xc in-place and find max element
					//@param scale: device pointer to multiplicative scale values (length realCount)
					//@param idx  : location to write linear index of max
					//@param val  : location to write max value
					//@return     : true if scaling and max search succeeded
					bool scaleAndMax(const double* scale, size_t& idx, double& val) {
						std::lock_guard<std::mutex> lock(mtx);
						if(!ready || 0 == realCount || nullptr == scale) return false;

					thrust::device_ptr<double> dataBegin(dReal.get());
					thrust::device_ptr<double> dataEnd  (dReal.get() + realCount);
					thrust::device_ptr<const double> sclBegin(scale);
					thrust::transform(thrust::cuda::par.on(stream.get()), dataBegin, dataEnd, sclBegin, dataBegin, thrust::multiplies<double>());

					auto iter = thrust::max_element(thrust::cuda::par.on(stream.get()), dataBegin, dataEnd);
					idx = size_t(iter - dataBegin);
					if(cudaSuccess != cudaMemcpyAsync(&val, dReal.get() + idx, sizeof(double), cudaMemcpyDeviceToHost, stream.get())) {
						warnCufftFallback("cudaMemcpy(D2H) failed while reading scaled xc peak");
						cleanup();
						return false;
					}
					if(cudaSuccess != cudaStreamSynchronize(stream.get())) {
						warnCufftFallback("cudaStreamSynchronize failed while reading scaled xc peak");
						cleanup();
						return false;
						}
						return true;
					}

					//@brief   : find argmax of pointwise-scaled xc without modifying dReal
					//@param scale: device pointer to multiplicative scale values (length realCount)
					//@param idx  : location to write linear index of max
					//@param val  : location to write max value
					//@return     : true if scaled max search succeeded
					bool maxScaledIndex(const double* scale, size_t& idx, double& val) {
						std::lock_guard<std::mutex> lock(mtx);
						if(!ready || 0 == realCount || nullptr == scale) return false;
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
							&dPeak.get()->maximum,
							int(realCount),
							stream.get()
						);
						if(cudaSuccess != redErr || cudaSuccess != cudaGetLastError()) {
							warnCufftFallback("DeviceReduce::ArgMax failed while finding scaled xc peak");
							cleanup();
							return false;
						}

						cub::KeyValuePair<int, double> outPair;
						if(cudaSuccess != cudaMemcpyAsync(&outPair, &dPeak.get()->maximum, sizeof(outPair), cudaMemcpyDeviceToHost, stream.get())) {
							warnCufftFallback("cudaMemcpy(D2H) failed while reading scaled xc argmax");
							cleanup();
							return false;
						}
						if(cudaSuccess != cudaStreamSynchronize(stream.get())) {
							warnCufftFallback("cudaStreamSynchronize failed while reading scaled xc peak");
							cleanup();
							return false;
						}
						idx = static_cast<size_t>(outPair.key);
						val = outPair.value;
						return true;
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
							&dPeak.get()->maximum,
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
							dPeak.get()->neighbors,
							&dPeak.get()->maximum,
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
						if(cudaSuccess != cudaMemcpyAsync(result, dPeak.get(), sizeof(Peak), cudaMemcpyDeviceToHost, stream.get()) ||
						   cudaSuccess != cudaStreamSynchronize(stream.get())) {
							warnCufftFallback("failed to read scaled xc neighborhood");
							cleanup();
							return false;
						}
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
					if(cudaSuccess != cudaMemcpyAsync(&val, dReal.get() + idx, sizeof(double), cudaMemcpyDeviceToHost, stream.get())) {
						warnCufftFallback("cudaMemcpy(D2H) failed while reading xc peak");
						cleanup();
						return false;
					}
					if(cudaSuccess != cudaStreamSynchronize(stream.get())) {
						warnCufftFallback("cudaStreamSynchronize failed while reading xc peak");
						cleanup();
						return false;
					}
						return true;
					}

						private:
						bool ensureGatherCapacity(const size_t n) {
							if(cudaSuccess != dGatherIdx.reserve(n) || cudaSuccess != dGatherVal.reserve(n)) {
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
							if(!reservePeaks(1)) {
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
								&dPeak.get()->maximum,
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
							if(stream.get() != nullptr) cudaStreamSynchronize(stream.get());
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
							dGatherIdx.reset();
							dGatherVal.reset();
							dReduceTmp.reset();
							partials.reset();
							dPeak.reset();
							hostPeak.reset();
							reduceTmpBytes = 0;
						}
			};
#endif

		//@brief: import existing wisdom from a file
	#ifdef EM_USE_F
		template <> void Wisdom<     float >::read() {
			const std::string fileName = getSharedDataDir() + "fftwf.wisdom";
			importWisdomFile(fileName, fftwf_import_wisdom_from_filename, &Wisdom<     float >::IllegalInstructionHandler, false);
		}
	#endif
	#ifdef EM_USE_D
		template <> void Wisdom<     double>::read() {
			const std::string fileName = getSharedDataDir() + "fftw.wisdom";
			importWisdomFile(fileName, fftw_import_wisdom_from_filename , &Wisdom<     double>::IllegalInstructionHandler, false);
		}
	#endif
	#ifdef EM_USE_L
		template <> void Wisdom<long double>::read() {
			const std::string fileName = getSharedDataDir() + "fftwl.wisdom";
			importWisdomFile(fileName, fftwl_import_wisdom_from_filename, &Wisdom<long double>::IllegalInstructionHandler, false);
		}
	#endif

		//@brief: export accumulated wisdom to a file
	#ifdef EM_USE_F
		template <> void Wisdom<     float >::write() {
			const std::string fileName = getSharedDataDir() + "fftwf.wisdom";
			std::lock_guard<std::mutex> lock(fftwPlannerMutex());
			if(!fftwf_export_wisdom_to_filename(fileName.c_str()))
				std::cerr << "failed to write wisdom to " << fileName << '\n';//destructor can't throw, at least print a warning
		}
	#endif
	#ifdef EM_USE_D
		template <> void Wisdom<     double>::write() {
			const std::string fileName = getSharedDataDir() + "fftw.wisdom";
			std::lock_guard<std::mutex> lock(fftwPlannerMutex());
			if(!fftw_export_wisdom_to_filename (fileName.c_str()))
				std::cerr << "failed to write wisdom to " << fileName << '\n';//destructor can't throw, at least print a warning
		}
	#endif
	#ifdef EM_USE_L
		template <> void Wisdom<long double>::write() {
			const std::string fileName = getSharedDataDir() + "fftwl.wisdom";
			std::lock_guard<std::mutex> lock(fftwPlannerMutex());
			if(!fftwl_export_wisdom_to_filename(fileName.c_str()))
				std::cerr << "failed to write wisdom to " << fileName << '\n';//destructor can't throw, at least print a warning
		}
	#endif
	}

#ifdef EM_USE_F
	//@brief   : load FFT wisdom
	//@param fn: file to import wisdom from
	template <> inline void loadWisdom<float>(char const * fn) {
		if(!detail::fileExists(fn)) throw std::runtime_error("wisdom file doesn't exist");
		detail::importWisdomFile(std::string(fn), fftwf_import_wisdom_from_filename, &detail::Wisdom<     float >::IllegalInstructionHandler, true);
	}

	//@brief   : export FFT wisdom
	//@param fn: file to export wisdom to
	template <> inline void saveWisdom<float>(char const * fn) {
		std::lock_guard<std::mutex> lock(detail::fftwPlannerMutex());
		if(!fftwf_export_wisdom_to_filename(fn)) throw std::runtime_error("failed to write wisdom");
	}

	//@brief: remove FFT wisdom
	template <> inline void clearWisdom<float>() {
		std::lock_guard<std::mutex> lock(detail::fftwPlannerMutex());
		fftwf_forget_wisdom();
	}
#endif

#ifdef EM_USE_D
	//@brief   : load FFT wisdom
	//@param fn: file to import wisdom from
	template <> inline void loadWisdom<double>(char const * fn) {
		if(!detail::fileExists(fn)) throw std::runtime_error("wisdom file doesn't exist");
		detail::importWisdomFile(std::string(fn), fftw_import_wisdom_from_filename , &detail::Wisdom<     double>::IllegalInstructionHandler, true);
	}

	//@brief   : export FFT wisdom
	//@param fn: file to export wisdom to
	template <> inline void saveWisdom<double>(char const * fn) {
		std::lock_guard<std::mutex> lock(detail::fftwPlannerMutex());
		if(!fftw_export_wisdom_to_filename(fn)) throw std::runtime_error("failed to write wisdom");
	}

	//@brief: remove FFT wisdom
	template <> inline void clearWisdom<double>() {
		std::lock_guard<std::mutex> lock(detail::fftwPlannerMutex());
		fftw_forget_wisdom();
	}

#endif

#ifdef EM_USE_L
	//@brief   : load FFT wisdom
	//@param fn: file to import wisdom from
	template <> inline void loadWisdom<long double>(char const * fn) {
		if(!detail::fileExists(fn)) throw std::runtime_error("wisdom file doesn't exist");
		detail::importWisdomFile(std::string(fn), fftwl_import_wisdom_from_filename, &detail::Wisdom<long double>::IllegalInstructionHandler, true);
	}

	//@brief   : export FFT wisdom
	//@param fn: file to export wisdom to
	template <> inline void saveWisdom<long double>(char const * fn) {
		std::lock_guard<std::mutex> lock(detail::fftwPlannerMutex());
		if(!fftwl_export_wisdom_to_filename(fn)) throw std::runtime_error("failed to write wisdom");
	}

	//@brief: remove FFT wisdom
	template <> inline void clearWisdom<long double>() {
		std::lock_guard<std::mutex> lock(detail::fftwPlannerMutex());
		fftwl_forget_wisdom();
	}
#endif

	//@brief: find the closest FFT size that is fast
	//@param x: minimum FFT
	//@return : smallest fast FFT size that is greater or equal to x
	uint32_t fastSize(const uint32_t x) {
		//handle special/easy cases
		if(x <= 16) return std::max<uint32_t>(1, x);//fftw explicitly implements all ffts from 1 -> 16

		//start by computing the next power of 2 up from x
		//https://graphics.stanford.edu/~seander/bithacks.html#RoundUpPowerOf2
		uint32_t v2x = x;//start with first power of 2 >= x
		v2x--;
		v2x |= v2x >>  1;
		v2x |= v2x >>  2;
		v2x |= v2x >>  4;
		v2x |= v2x >>  8;
		v2x |= v2x >> 16;
		v2x++;//v2x now holds first poewr of 2 >= x

		//now compute the log_2 of v2x
		//https://graphics.stanford.edu/~seander/bithacks.html#IntegerLog
		static const uint32_t b[] = {0xAAAAAAAA, 0xCCCCCCCC, 0xF0F0F0F0,  0xFF00FF00, 0xFFFF0000};
		uint32_t ln2x = (v2x & b[0]) != 0;
		for(int i = 4; i > 0; i--) ln2x |= ((v2x & b[i]) != 0) << i;

		//next compute log_2(log_2(v2x)) [since we'll be squaring in the last step]
		uint32_t maxIter = (ln2x & b[0]) != 0;
		for(int i = 4; i > 0; i--) maxIter |= ((ln2x & b[i]) != 0) << i;

		//now compute all combinations of 2^i * 3^j * 5^k... for fast (small) primes
		//small primes for fftw are: 2, 3, 5, 7, 11, and 13
		//i, j, k ... only need to be checked for i < r;
		std::set<uint32_t> s;
		s.insert( 2);
		s.insert( 3);
		s.insert( 5);
		s.insert( 7);
		s.insert(11);
		s.insert(13);
		uint32_t vMin = v2x;//our initial guess for smallest fast size is the next power of 2 up
		for(uint32_t iter = 0; iter < maxIter; iter++) {//loop over required iterations
			std::set<uint32_t> sNew;//set to hold new elements to be added
			for(const uint32_t& i : s) {//loop over current elements once
				for(const uint32_t& j : s) {//loop over current elements twice
					const uint32_t v = i * j;//compute product of elements
					if(v < vMin) {//is this element small enough to care about (smaller than our current best)
						if(v < x) {//values less than x are prefactors
							sNew.insert(v);
						} else {//otherwise (>= x) we've found a new best size
							vMin = v;
						}
					}
				}
			}
			s.insert(sNew.cbegin(), sNew.cend());//add our new pre factors
		}
		return vMin;
	}

	//@brief        : construct the forward and reverse FFT plans
	//@param n      : length of FFT
	//@param pFlag  : fft planning flag
	//@param destroy: can the input be destroyed during execution
#ifdef EM_USE_F
	template <> RealFFT<     float >::RealFFT(const size_t n, const flag::Plan pFlag, const bool destroy) {
		std::vector<     float > work1(n);
		std::vector< std::complex<     float > > work2(n);
		std::lock_guard<std::mutex> lock(detail::fftwPlannerMutex());
		pFor.adopt(fftwf_plan_dft_r2c_1d((int)n, work1.data(), (fftwf_complex*)work2.data(), (destroy ? FFTW_DESTROY_INPUT : FFTW_PRESERVE_INPUT) | (int)pFlag));
		pInv.adopt(fftwf_plan_dft_c2r_1d((int)n, (fftwf_complex*)work2.data(), work1.data(), (destroy ? FFTW_DESTROY_INPUT : FFTW_PRESERVE_INPUT) | (int)pFlag));
	}
#endif
#ifdef EM_USE_D
	template <> RealFFT<     double>::RealFFT(const size_t n, const flag::Plan pFlag, const bool destroy) {
		std::vector<     double> work1(n);
		std::vector< std::complex<     double> > work2(n);
		std::lock_guard<std::mutex> lock(detail::fftwPlannerMutex());
		pFor.adopt(fftw_plan_dft_r2c_1d ((int)n, work1.data(), (fftw_complex *)work2.data(), (destroy ? FFTW_DESTROY_INPUT : FFTW_PRESERVE_INPUT) | (int)pFlag));
		pInv.adopt(fftw_plan_dft_c2r_1d ((int)n, (fftw_complex *)work2.data(), work1.data(), (destroy ? FFTW_DESTROY_INPUT : FFTW_PRESERVE_INPUT) | (int)pFlag));
	}
#endif
#ifdef EM_USE_L
	template <> RealFFT<long double>::RealFFT(const size_t n, const flag::Plan pFlag, const bool destroy) {
		std::vector<long double> work1(n);
		std::vector< std::complex<long double> > work2(n);
		std::lock_guard<std::mutex> lock(detail::fftwPlannerMutex());
		pFor.adopt(fftwl_plan_dft_r2c_1d((int)n, work1.data(), (fftwl_complex*)work2.data(), (destroy ? FFTW_DESTROY_INPUT : FFTW_PRESERVE_INPUT) | (int)pFlag));
		pInv.adopt(fftwl_plan_dft_c2r_1d((int)n, (fftwl_complex*)work2.data(), work1.data(), (destroy ? FFTW_DESTROY_INPUT : FFTW_PRESERVE_INPUT) | (int)pFlag));
	}
#endif

	//@brief        : compute an FFT from input data
	//@param signal : data to compute FFT of
	//@param spectra: location to write FFT of signal
#ifdef EM_USE_F
	template <> void RealFFT<     float >::forward(     float * signal, std::complex<     float >* spectra) const {fftwf_execute_dft_r2c(pFor.p, signal, (fftwf_complex*)spectra);}
#endif
#ifdef EM_USE_D
	template <> void RealFFT<     double>::forward(     double* signal, std::complex<     double>* spectra) const {fftw_execute_dft_r2c (pFor.p, signal, (fftw_complex *)spectra);}
#endif
#ifdef EM_USE_L
	template <> void RealFFT<long double>::forward(long double* signal, std::complex<long double>* spectra) const {fftwl_execute_dft_r2c(pFor.p, signal, (fftwl_complex*)spectra);}
#endif

	//@brief        : compute an inverse FFT from input FFT
	//@param spectra: spectra to reconstruct signal from
	//@param signal : location to write reconstructed data
#ifdef EM_USE_F
	template <> void RealFFT<     float >::inverse(std::complex<     float >* spectra,      float * signal) const {fftwf_execute_dft_c2r(pInv.p, (fftwf_complex*)spectra, signal);}
#endif
#ifdef EM_USE_D
	template <> void RealFFT<     double>::inverse(std::complex<     double>* spectra,      double* signal) const {fftw_execute_dft_c2r (pInv.p, (fftw_complex *)spectra, signal);}
#endif
#ifdef EM_USE_L
	template <> void RealFFT<long double>::inverse(std::complex<long double>* spectra, long double* signal) const {fftwl_execute_dft_c2r(pInv.p, (fftwl_complex*)spectra, signal);}
#endif

	//@brief      : construct the forward and reverse FFT plans
	//@param n    : side length of 3D FFT
	//@param pFlag: fft planning flag
#ifdef EM_USE_F
	template <> RealFFT3D<     float >::RealFFT3D(const size_t n, const flag::Plan pFlag) {
		std::vector<     float > work1(n*n*n);
		std::vector< std::complex<     float > > work2(n*n*n);
		std::lock_guard<std::mutex> lock(detail::fftwPlannerMutex());
		pInv.adopt(fftwf_plan_dft_c2r_3d((int)n, (int)n, (int)n, (fftwf_complex*)work2.data(), work1.data(), (int)pFlag));
	}
#endif
#ifdef EM_USE_D
	template <> RealFFT3D<     double>::RealFFT3D(const size_t n, const flag::Plan pFlag) {
		std::vector<     double> work1(n*n*n);
		std::vector< std::complex<     double> > work2(n*n*n);
		std::lock_guard<std::mutex> lock(detail::fftwPlannerMutex());
		pInv.adopt(fftw_plan_dft_c2r_3d ((int)n, (int)n, (int)n, (fftw_complex *)work2.data(), work1.data(), (int)pFlag));
	}
#endif
#ifdef EM_USE_L
	template <> RealFFT3D<long double>::RealFFT3D(const size_t n, const flag::Plan pFlag) {
		std::vector<long double> work1(n*n*n);
		std::vector< std::complex<long double> > work2(n*n*n);
		std::lock_guard<std::mutex> lock(detail::fftwPlannerMutex());
		pInv.adopt(fftwl_plan_dft_c2r_3d((int)n, (int)n, (int)n, (fftwl_complex*)work2.data(), work1.data(), (int)pFlag));
	}
#endif

	//@brief        : compute an inverse FFT from input FFT
	//@param spectra: spectra to reconstruct signal from
	//@param signal : location to write reconstructed data
#ifdef EM_USE_F
	template <> void RealFFT3D<     float >::inverse(std::complex<     float >* spectra,      float * signal) const {fftwf_execute_dft_c2r(pInv.p, (fftwf_complex*)spectra, signal);}
#endif
#ifdef EM_USE_D
	template <> void RealFFT3D<     double>::inverse(std::complex<     double>* spectra,      double* signal) const {fftw_execute_dft_c2r (pInv.p, (fftw_complex *)spectra, signal);}
#endif
#ifdef EM_USE_L
	template <> void RealFFT3D<long double>::inverse(std::complex<long double>* spectra, long double* signal) const {fftwl_execute_dft_c2r(pInv.p, (fftwl_complex*)spectra, signal);}
#endif

	//@brief      : construct the FFT plans
	//@param n    : side length of 3D FFT
	//@param pFlag: fft planning flag
#ifdef EM_USE_F
	template <> SepRealFFT3D<     float >::SepRealFFT3D(const size_t n, const flag::Plan pFlag) : vN(detail::checkedSide(n)), vH(vN / 2 + 1) {
		std::vector<                   float   > work1(2*n*n);
		std::vector< std::complex<     float > > work2(n*n*vH);
		int rank           = 1                                   ;//individual transforms are all 1D
		int nn[1]          = {vN}                                ;//individual transforms are all of length n
		int howmany        = vN                                  ;//how many transformations will be performed (one down each z for each y at a single x)
		fftwf_complex* in  = (fftwf_complex*) work2.data()       ;//input data
		int* inembed       = NULL                                ;//dimensions of super array that input  is row major subarray of (null for not a subarray)
		int istride        = vN * vH                             ;//stride between sequential elements (z spacing)
		int idist          = vH                                  ;//kth fft input at in + k * idist (y spacing)
		fftwf_complex* out = (fftwf_complex*) work1.data()       ;//output data
		int* oenembed      = NULL                                ;//dimensions of super array that output is row major subarray of (null for not a subarray)
		int ostride        = 1                                   ;//output stride
		int odist          = vN                                  ;//kth fft outputs to out + k * odist
		int sign           = FFTW_BACKWARD                       ;//inverse transform
		unsigned flags     = FFTW_DESTROY_INPUT | (unsigned)pFlag;//planning flags
		std::lock_guard<std::mutex> lock(detail::fftwPlannerMutex());
		pZ.adopt(fftwf_plan_many_dft    (rank, nn, howmany, in , inembed, istride, idist, out         , oenembed, ostride, odist  , sign, flags));//1st: transform down z for all y at a single x (into output array)
		pX.adopt(fftwf_plan_many_dft_c2r(rank, nn, howmany, in , inembed, 1      , idist, work1.data(), oenembed, ostride, odist  ,       flags));//3rd: transform down x for all y at a single z (into output array)
		pY.adopt(fftwf_plan_many_dft    (rank, nn, vH     , out, inembed, vN     , 1    , in          , oenembed, vH     , vN * vH, sign, flags));//2nd: transform down y for all z at a single x (into original 3d input from output)
	}
#endif
#ifdef EM_USE_D
	template <> SepRealFFT3D<     double>::SepRealFFT3D(const size_t n, const flag::Plan pFlag) : vN(detail::checkedSide(n)), vH(vN / 2 + 1) {
		std::vector<                   double  > work1(2*n*n);
		std::vector< std::complex<     double> > work2(n*n*vH);
		int rank           = 1                                   ;//individual transforms are all 1D
		int nn[1]          = {vN}                                ;//individual transforms are all of length n
		int howmany        = vN                                  ;//how many transformations will be performed (one down each z for each y at a single x)
		fftw_complex * in  = (fftw_complex *) work2.data()       ;//input data
		int* inembed       = NULL                                ;//dimensions of super array that input  is row major subarray of (null for not a subarray)
		int istride        = vN * vH                             ;//stride between sequential elements (z spacing)
		int idist          = vH                                  ;//kth fft input at in + k * idist (y spacing)
		fftw_complex * out = (fftw_complex *) work1.data()       ;//output data
		int* oenembed      = NULL                                ;//dimensions of super array that output is row major subarray of (null for not a subarray)
		int ostride        = 1                                   ;//output stride
		int odist          = vN                                  ;//kth fft outputs to out + k * odist
		int sign           = FFTW_BACKWARD                       ;//inverse transform
		unsigned flags     = FFTW_DESTROY_INPUT | (unsigned)pFlag;//planning flags
		{
			std::lock_guard<std::mutex> lock(detail::fftwPlannerMutex());
			pZ.adopt(fftw_plan_many_dft     (rank, nn, howmany, in , inembed, istride, idist, out         , oenembed, ostride, odist  , sign, flags));//1st: transform down z for all y at a single x (into output array)
			pX.adopt(fftw_plan_many_dft_c2r (rank, nn, howmany, in , inembed, 1      , idist, work1.data(), oenembed, ostride, odist  ,       flags));//3rd: transform down x for all y at a single z (into output array)
			pY.adopt(fftw_plan_many_dft     (rank, nn, vH     , out, inembed, vN     , 1    , in          , oenembed, vH     , vN * vH, sign, flags));//2nd: transform down y for all z at a single x (into original 3d input from output)
		}
#ifdef EMSPHINX_USE_CUFFT
		if(detail::cufftRequested()) gpuState = std::make_unique<detail::CufftSepRealFFT3DDoubleState>(vN, vH);
#endif
	}
#endif
#ifdef EM_USE_L
	template <> SepRealFFT3D<long double>::SepRealFFT3D(const size_t n, const flag::Plan pFlag) : vN(detail::checkedSide(n)), vH(vN / 2 + 1) {
		std::vector<              long double  > work1(2*n*n);
		std::vector< std::complex<long double> > work2(n*n*vH);
		int rank           = 1                                   ;//individual transforms are all 1D
		int nn[1]          = {vN}                                ;//individual transforms are all of length n
		int howmany        = vN                                  ;//how many transformations will be performed (one down each z for each y at a single x)
		fftwl_complex* in  = (fftwl_complex*) work2.data()       ;//input data
		int* inembed       = NULL                                ;//dimensions of super array that input  is row major subarray of (null for not a subarray)
		int istride        = vN * vH                             ;//stride between sequential elements (z spacing)
		int idist          = vH                                  ;//kth fft input at in + k * idist (y spacing)
		fftwl_complex* out = (fftwl_complex*) work1.data()       ;//output data
		int* oenembed      = NULL                                ;//dimensions of super array that output is row major subarray of (null for not a subarray)
		int ostride        = 1                                   ;//output stride
		int odist          = vN                                  ;//kth fft outputs to out + k * odist
		int sign           = FFTW_BACKWARD                       ;//inverse transform
		unsigned flags     = FFTW_DESTROY_INPUT | (unsigned)pFlag;//planning flags
		std::lock_guard<std::mutex> lock(detail::fftwPlannerMutex());
		pZ.adopt(fftwl_plan_many_dft    (rank, nn, howmany, in , inembed, istride, idist, out         , oenembed, ostride, odist  , sign, flags));//1st: transform down z for all y at a single x (into output array)
		pX.adopt(fftwl_plan_many_dft_c2r(rank, nn, howmany, in , inembed, 1      , idist, work1.data(), oenembed, ostride, odist  ,       flags));//3rd: transform down x for all y at a single z (into output array)
		pY.adopt(fftwl_plan_many_dft    (rank, nn, vH     , out, inembed, vN     , 1    , in          , oenembed, vH     , vN * vH, sign, flags));//2nd: transform down y for all z at a single x (into original 3d input from output)
	}
#endif

	//@brief        : compute an inverse FFT from input FFT
	//@param spectra: spectra to reconstruct signal from
	//@param signal : location to write reconstructed data
	//@param dx     : frequency of YZ planes with non zero elements
#ifdef EM_USE_F
	template <> void SepRealFFT3D<     float >::inverse(std::complex<     float >* spectra,      float * signal, const size_t dx) const {
		const int delta = int(std::clamp<size_t>(dx, 1, vH));
		for(int i = 0; i < vH; i+= delta) {//loop over yz planes doing 2d transforms
			fftwf_execute_dft(pZ.p, (fftwf_complex*)spectra + i, (fftwf_complex*)signal     );
			fftwf_execute_dft(pY.p, (fftwf_complex*)signal     , (fftwf_complex*)spectra + i);
		}
		for(int i = 0; i < vH; i++) fftwf_execute_dft_c2r(pX.p, (fftwf_complex*)spectra + size_t(vN) * vH * i, signal + size_t(vN) * vN * i);//loop up xy planes doing batches of 1d c2r transforms, does 1 extra plane for extraction of 3x3x3 neighborhood at upper glide
	}
#endif
#ifdef EM_USE_D
	template <> void SepRealFFT3D<     double>::inverse(std::complex<     double>* spectra,      double* signal, const size_t dx) const {
#ifdef EMSPHINX_USE_CUFFT
		if(gpuState) {
			auto* st = gpuState.get();
			if(st && st->inverse(spectra, signal, dx)) return;
		}
#endif
		const int delta = int(std::clamp<size_t>(dx, 1, vH));
		for(int i = 0; i < vH; i+= delta) {//loop over yz planes doing 2d transforms
			fftw_execute_dft (pZ.p, (fftw_complex *)spectra + i, (fftw_complex *)signal     );
			fftw_execute_dft (pY.p, (fftw_complex *)signal     , (fftw_complex *)spectra + i);
		}
		for(int i = 0; i < vH; i++) fftw_execute_dft_c2r (pX.p, (fftw_complex *)spectra + size_t(vN) * vH * i, signal + size_t(vN) * vN * i);//loop up xy planes doing batches of 1d c2r transforms, does 1 extra plane for extraction of 3x3x3 neighborhood at upper glide
	}
#endif
#ifdef EM_USE_L
	template <> void SepRealFFT3D<long double>::inverse(std::complex<long double>* spectra, long double* signal, const size_t dx) const {
		const int delta = int(std::clamp<size_t>(dx, 1, vH));
		for(int i = 0; i < vH; i+= delta) {//loop over yz planes doing 2d transforms
			fftwl_execute_dft(pZ.p, (fftwl_complex*)spectra + i, (fftwl_complex*)signal     );
			fftwl_execute_dft(pY.p, (fftwl_complex*)signal     , (fftwl_complex*)spectra + i);
		}
		for(int i = 0; i < vH; i++) fftwl_execute_dft_c2r(pX.p, (fftwl_complex*)spectra + size_t(vN) * vH * i, signal + size_t(vN) * vN * i);//loop up xy planes doing batches of 1d c2r transforms, does 1 extra plane for extraction of 3x3x3 neighborhood at upper glide
	}
#endif

	//@brief        : construct DCT plan
	//@param width  : 2d array width (fast index)
	//@param height : 2d array height (slow index)
	//@param pFlag  : fft planning flag
	//@param reverse: true/false for reverse/forward cosine transform
	//@param destroy: can the input be destroyed during execution
#ifdef EM_USE_F
	template <> DCT2D<     float >::DCT2D(const size_t width, const size_t height, const flag::Plan pFlag, const bool reverse, const bool destroy) {
		std::vector<     float > work1(width*height), work2(width*height);
		std::lock_guard<std::mutex> lock(detail::fftwPlannerMutex());
		plan.adopt(fftwf_plan_r2r_2d((int)height , (int)width , work1.data(), work2.data(), reverse ? FFTW_REDFT01 : FFTW_REDFT10, reverse ? FFTW_REDFT01 : FFTW_REDFT10, (destroy ? FFTW_DESTROY_INPUT : FFTW_PRESERVE_INPUT) | (int)pFlag));
	}
#endif
#ifdef EM_USE_D
	template <> DCT2D<     double>::DCT2D(const size_t width, const size_t height, const flag::Plan pFlag, const bool reverse, const bool destroy) {
		std::vector<     double> work1(width*height), work2(width*height);
		std::lock_guard<std::mutex> lock(detail::fftwPlannerMutex());
		plan.adopt(fftw_plan_r2r_2d ((int)height , (int)width , work1.data(), work2.data(), reverse ? FFTW_REDFT01 : FFTW_REDFT10, reverse ? FFTW_REDFT01 : FFTW_REDFT10, (destroy ? FFTW_DESTROY_INPUT : FFTW_PRESERVE_INPUT) | (int)pFlag));
	}
#endif
#ifdef EM_USE_L
	template <> DCT2D<long double>::DCT2D(const size_t width, const size_t height, const flag::Plan pFlag, const bool reverse, const bool destroy) {
		std::vector<long double> work1(width*height), work2(width*height);
		std::lock_guard<std::mutex> lock(detail::fftwPlannerMutex());
		plan.adopt(fftwl_plan_r2r_2d((int)height , (int)width , work1.data(), work2.data(), reverse ? FFTW_REDFT01 : FFTW_REDFT10, reverse ? FFTW_REDFT01 : FFTW_REDFT10, (destroy ? FFTW_DESTROY_INPUT : FFTW_PRESERVE_INPUT) | (int)pFlag));
	}
#endif

	//@brief       : execute the planned cosine transform on a new array
	//@param input : input signal/spectra
	//@param output: location to write output signal/spectra
#ifdef EM_USE_F
	template <> void DCT2D<     float >::execute(     float * input,      float * output) const {fftwf_execute_r2r(plan.p, input, output);}
#endif
#ifdef EM_USE_D
	template <> void DCT2D<     double>::execute(     double* input,      double* output) const {fftw_execute_r2r (plan.p, input, output);}
#endif
#ifdef EM_USE_L
	template <> void DCT2D<long double>::execute(long double* input, long double* output) const {fftwl_execute_r2r(plan.p, input, output);}
#endif

	//@brief        : construct DCT plan
	//@param length : 1d array size
	//@param pFlag  : fft planning flag
	//@param reverse: true/false for reverse/forward cosine transform
	//@param destroy: can the input be destroyed during execution
#ifdef EM_USE_F
	template <> DCT<     float >::DCT(const size_t length, const flag::Plan pFlag, const bool reverse, const bool destroy) {
		std::vector<     float > work1(length), work2(length);
		std::lock_guard<std::mutex> lock(detail::fftwPlannerMutex());
		plan.adopt(fftwf_plan_r2r_1d((int)length, work1.data(), work2.data(), reverse ? FFTW_REDFT01 : FFTW_REDFT10, (destroy ? FFTW_DESTROY_INPUT : FFTW_PRESERVE_INPUT) | (int)pFlag));
	}
#endif
#ifdef EM_USE_D
	template <> DCT<     double>::DCT(const size_t length, const flag::Plan pFlag, const bool reverse, const bool destroy) {
		std::vector<     double> work1(length), work2(length);
		std::lock_guard<std::mutex> lock(detail::fftwPlannerMutex());
		plan.adopt(fftw_plan_r2r_1d ((int)length, work1.data(), work2.data(), reverse ? FFTW_REDFT01 : FFTW_REDFT10, (destroy ? FFTW_DESTROY_INPUT : FFTW_PRESERVE_INPUT) | (int)pFlag));
	}
#endif
#ifdef EM_USE_L
	template <> DCT<long double>::DCT(const size_t length, const flag::Plan pFlag, const bool reverse, const bool destroy) {
		std::vector<long double> work1(length), work2(length);
		std::lock_guard<std::mutex> lock(detail::fftwPlannerMutex());
		plan.adopt(fftwl_plan_r2r_1d((int)length, work1.data(), work2.data(), reverse ? FFTW_REDFT01 : FFTW_REDFT10, (destroy ? FFTW_DESTROY_INPUT : FFTW_PRESERVE_INPUT) | (int)pFlag));
	}
#endif

	//@brief       : execute the planned cosine transform on a new array
	//@param input : input signal/spectra
	//@param output: location to write output signal/spectra
#ifdef EM_USE_F
	template <> void DCT<     float >::execute(     float * input,      float * output) const {fftwf_execute_r2r(plan.p, input, output);}
#endif
#ifdef EM_USE_D
	template <> void DCT<     double>::execute(     double* input,      double* output) const {fftw_execute_r2r (plan.p, input, output);}
#endif
#ifdef EM_USE_L
	template <> void DCT<long double>::execute(long double* input, long double* output) const {fftwl_execute_r2r(plan.p, input, output);}
#endif
}

#endif//_FFTW_WRAP_
