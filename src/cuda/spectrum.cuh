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

#include <cufft.h>

namespace emsphinx::accelerator {

// Store each symmetry-related entry exactly once. The batched inverse
// consumes [m/step][n][k], the standard inverse consumes [k][n][m].
template<class T, class Complex>
__device__ inline void storeSpectrum(Complex* fxc, int side, int half, int step,
                                     bool packed, int k, int n, int m,
                                     T re, T im, T ncRe, T ncIm) {
	const size_t kStride = packed ? 1 : size_t(side) * half;
	const size_t nStride = packed ? side : half;
	const size_t offset = packed ? size_t(m / step) * side * side : size_t(m);
	const size_t pk = offset + k * kStride;
	const size_t nk = offset + (side - k) * kStride;
	const size_t pn = n * nStride;
	const size_t nn = (side - n) * nStride;
	const T sign = ((m + n) & 1) ? T(-1) : T(1);
	fxc[pk + pn] = {re, im};
	if(k) fxc[nk + pn] = {sign * re, sign * im};
	if(n) fxc[pk + nn] = {sign * ncRe, sign * ncIm};
	if(k && n) fxc[nk + nn] = {ncRe, ncIm};
}

//@brief : build half-complex cross-correlation spectra directly on device
//@note  : computes only non-negative (k,n,m) octant and fills symmetry-related entries
__global__ inline void buildSpectrumNaiveKernel(
	const cufftDoubleComplex* __restrict__ flm,
	const cufftDoubleComplex* __restrict__ gln,
	const double* __restrict__ wigD,
	cufftDoubleComplex* __restrict__ fxc,
	const int bw,
	const int slP,
	const int bwP,
	const int mStep,
	const bool fMir, const bool packed
) {
	const size_t idx = blockIdx.x * blockDim.x + threadIdx.x;
	const int mCount = (bw + mStep - 1) / mStep;
	const size_t total = size_t(bw) * size_t(bw) * size_t(mCount);
	if(idx >= total) return;

	const int nmCount = bw * mCount;
	const int idxI = int(idx);
	const int m = (idxI % mCount) * mStep;
	const int n = (idxI / mCount) % bw;
	const int k = idxI / nmCount;
	if(m >= bw) return;

	const int start0 = max(m, max(k, n));
	// Match prepareMaster: the master reads [m][k][j], the pattern [k][n][j].
	const int wigKmBase = (m * bw + k) * bw;
	const int wigKnBase = (k * bw + n) * bw;
	const int flmBase = m * bw;
	const int glnBase = n * bw;
	double vRe = 0;
	double vIm = 0;
	double vncRe = 0;
	double vncIm = 0;
	{
		if(fMir) {
			int start = start0;
			if(((start + m) & 1) != 0) ++start;
			const bool toggle = ((start + m) & 1) == 0;
			const double* pWigKm = wigD + wigKmBase + start;
			const double* pWigKn = wigD + wigKnBase + start;
			const cufftDoubleComplex* pFlm = flm + flmBase + start;
			const cufftDoubleComplex* pGln = gln + glnBase + start;
			for(int j = start; j < bw; j += 2, pWigKm += 2, pWigKn += 2, pFlm += 2, pGln += 2) {
				const double dlkm = *pWigKm;
				const double dlnk = *pWigKn;
				const cufftDoubleComplex f = *pFlm;
				const cufftDoubleComplex g = *pGln;
				const double gnRe =  g.x * dlnk;
				const double gnIm = -g.y * dlnk;
				const double fmRe =  f.x * dlkm;
				const double fmIm =  f.y * dlkm;

				const double rr = fmRe * gnRe;
				const double ii = fmIm * gnIm;
				const double ri = fmRe * gnIm;
				const double ir = fmIm * gnRe;
				vRe   += rr - ii;
				vIm   += ir + ri;
				vncRe += rr + ii;
				vncIm += ir - ri;
			}
			if(!toggle) {
				vncRe = -vncRe;
				vncIm = -vncIm;
			}
		} else {
			bool toggle = ((start0 + m) & 1) == 0;
			const double* pWigKm = wigD + wigKmBase + start0;
			const double* pWigKn = wigD + wigKnBase + start0;
			const cufftDoubleComplex* pFlm = flm + flmBase + start0;
			const cufftDoubleComplex* pGln = gln + glnBase + start0;
			for(int j = start0; j < bw; ++j, ++pWigKm, ++pWigKn, ++pFlm, ++pGln) {
				const double dlkm = *pWigKm;
				const double dlnk = *pWigKn;
				const cufftDoubleComplex f = *pFlm;
				const cufftDoubleComplex g = *pGln;
				const double gnRe =  g.x * dlnk;
				const double gnIm = -g.y * dlnk;
				const double fmRe =  f.x * dlkm;
				const double fmIm =  f.y * dlkm;

				const double rr = fmRe * gnRe;
				const double ii = fmIm * gnIm;
				const double ri = fmRe * gnIm;
				const double ir = fmIm * gnRe;
				vRe += rr - ii;
				vIm += ir + ri;
				if(toggle) {
					vncRe += rr + ii;
					vncIm += ir - ri;
				} else {
					vncRe -= rr + ii;
					vncIm -= ir - ri;
				}
				toggle = !toggle;
			}
		}
		if((k & 1) != 0) {
			vncRe = -vncRe;
			vncIm = -vncIm;
		}
	}

	storeSpectrum(fxc, slP, bwP, mStep, packed, k, n, m, vRe, vIm, vncRe, vncIm);
}

//@brief : device spectrum build that reuses precomputed fm = flm*d(j,k,m)
__global__ inline void buildSpectrumFmPreKernel(
	const cufftDoubleComplex* __restrict__ fmPre,
	const cufftDoubleComplex* __restrict__ gln,
	const double* __restrict__ wigD,
	cufftDoubleComplex* __restrict__ fxc,
	const int bw,
	const int slP,
	const int bwP,
	const int mStep,
	const bool fMir, const bool packed
) {
	const size_t idx = blockIdx.x * blockDim.x + threadIdx.x;
	const int mCount = (bw + mStep - 1) / mStep;
	const size_t total = size_t(bw) * size_t(bw) * size_t(mCount);
	if(idx >= total) return;

	const int nmCount = bw * mCount;
	const int idxI = int(idx);
	const int m = (idxI % mCount) * mStep;
	const int n = (idxI / mCount) % bw;
	const int k = idxI / nmCount;
	if(m >= bw) return;
	const int start0 = max(m, max(k, n));
	const int fmBase = (k * bw + m) * bw;
	const int wigKnBase = (k * bw + n) * bw;
	const int glnBase = n * bw;
	double vRe = 0;
	double vIm = 0;
	double vncRe = 0;
	double vncIm = 0;
	{
		if(fMir) {
			int start = start0;
			if(((start + m) & 1) != 0) ++start;
			const bool toggle = ((start + m) & 1) == 0;
			const double* pWigKn = wigD + wigKnBase + start;
			const cufftDoubleComplex* pFm = fmPre + fmBase + start;
			const cufftDoubleComplex* pGln = gln + glnBase + start;
			for(int j = start; j < bw; j += 2, pWigKn += 2, pFm += 2, pGln += 2) {
				const double dlnk = *pWigKn;
				const cufftDoubleComplex f = *pFm;
				const cufftDoubleComplex g = *pGln;
				const double gnRe =  g.x * dlnk;
				const double gnIm = -g.y * dlnk;
				const double fmRe =  f.x;
				const double fmIm =  f.y;

				const double rr = fmRe * gnRe;
				const double ii = fmIm * gnIm;
				const double ri = fmRe * gnIm;
				const double ir = fmIm * gnRe;
				vRe   += rr - ii;
				vIm   += ir + ri;
				vncRe += rr + ii;
				vncIm += ir - ri;
			}
			if(!toggle) {
				vncRe = -vncRe;
				vncIm = -vncIm;
			}
		} else {
			bool toggle = ((start0 + m) & 1) == 0;
			const double* pWigKn = wigD + wigKnBase + start0;
			const cufftDoubleComplex* pFm = fmPre + fmBase + start0;
			const cufftDoubleComplex* pGln = gln + glnBase + start0;
			for(int j = start0; j < bw; ++j, ++pWigKn, ++pFm, ++pGln) {
				const double dlnk = *pWigKn;
				const cufftDoubleComplex f = *pFm;
				const cufftDoubleComplex g = *pGln;
				const double gnRe =  g.x * dlnk;
				const double gnIm = -g.y * dlnk;
				const double fmRe =  f.x;
				const double fmIm =  f.y;

				const double rr = fmRe * gnRe;
				const double ii = fmIm * gnIm;
				const double ri = fmRe * gnIm;
				const double ir = fmIm * gnRe;
				vRe += rr - ii;
				vIm += ir + ri;
				if(toggle) {
					vncRe += rr + ii;
					vncIm += ir - ri;
				} else {
					vncRe -= rr + ii;
					vncIm -= ir - ri;
				}
				toggle = !toggle;
			}
		}
		if((k & 1) != 0) {
			vncRe = -vncRe;
			vncIm = -vncIm;
		}
	}

	storeSpectrum(fxc, slP, bwP, mStep, packed, k, n, m, vRe, vIm, vncRe, vncIm);
}

//@brief : fused device spectrum build for fmPre using gn in shared memory
//@note  : each thread row shares gn(j)=conj(gln)*d for one (k,n), then sweeps m
__global__ inline void buildSpectrumFmPreGnSharedKernel(
	const cufftDoubleComplex* __restrict__ fmPre,
	const cufftDoubleComplex* __restrict__ gln,
	const double* __restrict__ wigD,
	cufftDoubleComplex* __restrict__ fxc,
	const int bw,
	const int slP,
	const int bwP,
	const int mStep,
	const bool fMir, const bool packed
) {
	extern __shared__ cufftDoubleComplex tile[];
	auto* gnShared = tile + threadIdx.y * bw;
	const int orders = (bw + mStep - 1) / mStep;
	gln += size_t(blockIdx.z) * bw * bw;
	fxc += size_t(blockIdx.z) * orders * slP * slP;
	const int n = int(blockIdx.x * blockDim.y + threadIdx.y);
	const int k = int(blockIdx.y);

	const int maxKN = max(k, n);
	const int wigKnBase = (k * bw + n) * bw;
	const int glnBase = n * bw;
	for(int j = maxKN + int(threadIdx.x); j < bw; j += int(blockDim.x)) {
		const cufftDoubleComplex g = gln[glnBase + j];
		const double dlnk = wigD[wigKnBase + j];
		gnShared[j].x =  g.x * dlnk;
		gnShared[j].y = -g.y * dlnk;
	}
	__syncthreads();
	if(n >= (packed ? bwP : bw)) return;
	// Cover the padded rows and slices here instead of clearing the
	// entire packed spectrum before overwriting its active interior.
	if(maxKN >= bw) {
		for(int mi = int(threadIdx.x); mi < orders; mi += int(blockDim.x))
			storeSpectrum(fxc, slP, bwP, mStep, packed, k, n, mi * mStep, 0.0, 0.0, 0.0, 0.0);
		return;
	}

	for(int mi = int(threadIdx.x); mi < orders; mi += int(blockDim.x)) {
		const int m = mi * mStep;
		if(m >= bw) continue;
		const int start0 = max(m, maxKN);
		const int fmBase = k * bw * orders + mi;
		double vRe = 0;
		double vIm = 0;
		double vncRe = 0;
		double vncIm = 0;
		{
			if(fMir) {
				int start = start0;
				if(((start + m) & 1) != 0) ++start;
				// The mirror selects j+m even. Accumulate four dot
				// products and form both complex sums just once.
				double rr = 0, ii = 0, ri = 0, ir = 0;
				for(int j = start; j < bw; j += 2) {
					const auto f = fmPre[fmBase + j * orders];
					const auto g = gnShared[j];
					rr += f.x * g.x;
					ii += f.y * g.y;
					ri += f.x * g.y;
					ir += f.y * g.x;
				}
				vRe = rr - ii;
				vIm = ir + ri;
				vncRe = rr + ii;
				vncIm = ir - ri;
			} else {
				bool toggle = ((start0 + m) & 1) == 0;
				const cufftDoubleComplex* pGn = gnShared + start0;
				for(int j = start0; j < bw; ++j, ++pGn) {
					const cufftDoubleComplex f = fmPre[fmBase + j * orders];
					const cufftDoubleComplex g = *pGn;
					const double rr = f.x * g.x;
					const double ii = f.y * g.y;
					const double ri = f.x * g.y;
					const double ir = f.y * g.x;
					vRe += rr - ii;
					vIm += ir + ri;
					if(toggle) {
						vncRe += rr + ii;
						vncIm += ir - ri;
					} else {
						vncRe -= rr + ii;
						vncIm -= ir - ri;
					}
					toggle = !toggle;
				}
			}
			if((k & 1) != 0) {
				vncRe = -vncRe;
				vncIm = -vncIm;
			}
		}

		storeSpectrum(fxc, slP, bwP, mStep, packed, k, n, m, vRe, vIm, vncRe, vncIm);
	}
}

// Warps of the single-precision build. Each covers this many consecutive k.
constexpr int spectrumLanes = 32;

//@brief : single-precision spectrum build for the grouped search
//@note  : each warp handles one (n,m) and 32 consecutive k, the fastest index of
//         the packed spectrum, so every store is contiguous. Writing the spectrum
//         costs more than the sums when the lanes of a warp are spread over m.
//@note  : fm is [m/step][j][k] and wigD is [n][j][k], with k padded to pitch. Both
//         are zero where a degree j does not reach k, so lanes need no tests.
__global__ inline void buildSpectrumLanesKernel(
	const cufftComplex* __restrict__ fm,
	const cufftComplex* __restrict__ gln,
	const float* __restrict__ wigD,
	cufftComplex* __restrict__ fxc,
	const int bw,
	const int pitch,
	const int side,
	const int half,
	const int mStep,
	const bool fMir
) {
	const int orders = (bw + mStep - 1) / mStep;
	const int n = int(blockIdx.x);
	const int k0 = int(blockIdx.y) * spectrumLanes;
	const int k = k0 + int(threadIdx.x);
	if(k >= half) return;
	fxc += size_t(blockIdx.z) * orders * side * side;
	// Padded rows and whole warps beyond the input pitch have no input data.
	if(n >= bw || k0 >= bw) {
		for(int mi = int(threadIdx.y); mi < orders; mi += int(blockDim.y))
			storeSpectrum(fxc, side, half, mStep, true, k, n, mi * mStep, 0.0f, 0.0f, 0.0f, 0.0f);
		return;
	}
	gln += (size_t(blockIdx.z) * bw + n) * bw;
	wigD += size_t(n) * bw * pitch + k;
	for(int mi = int(threadIdx.y); mi < orders; mi += int(blockDim.y)) {
		const int m = mi * mStep;
		const cufftComplex* fmRow = fm + size_t(mi) * bw * pitch + k;
		// Sum degrees with even and odd j+m separately. The sums for -n
		// differ only in the sign of the odd part.
		struct Products { float rr = 0, ii = 0, ri = 0, ir = 0; } even, odd;
		const auto add = [&](Products& sum, int j) {
			const cufftComplex f = fmRow[size_t(j) * pitch];
			const cufftComplex g = gln[j];
			const float d = wigD[size_t(j) * pitch];
			const float re = g.x * d, im = -g.y * d;
			sum.rr += f.x * re;
			sum.ii += f.y * im;
			sum.ri += f.x * im;
			sum.ir += f.y * re;
		};
		int j = max(m, max(n, k0));
		if(fMir) {
			// The mirror leaves only even j+m.
			for(j += (j + m) & 1; j < bw; j += 2) add(even, j);
		} else {
			for(; j < bw; ++j) {
				if((j + m) & 1) add(odd, j);
				else add(even, j);
			}
		}
		const float vRe = (even.rr + odd.rr) - (even.ii + odd.ii);
		const float vIm = (even.ir + odd.ir) + (even.ri + odd.ri);
		float vncRe = (even.rr - odd.rr) + (even.ii - odd.ii);
		float vncIm = (even.ir - odd.ir) - (even.ri - odd.ri);
		if(k & 1) {
			vncRe = -vncRe;
			vncIm = -vncIm;
		}
		storeSpectrum(fxc, side, half, mStep, true, k, n, m, vRe, vIm, vncRe, vncIm);
	}
}

} // namespace emsphinx::accelerator
