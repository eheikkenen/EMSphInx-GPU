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

#ifndef _SHT_XCORR_H_
#define _SHT_XCORR_H_

#include <array>
#include <vector>
#include <complex>
#include <limits>
#include <memory>

#include "portability/options.hpp"
#include "util/fft.hpp"

namespace emsphinx {

	namespace sphere {

		// Padding samples the same band-limited function on a different
		// rotation grid. Keep the established sampling unless explicitly set.
		inline size_t correlationSide(size_t bw, size_t requested = 0) {
			const size_t minimum = 2 * bw - 1;
			if(!requested) return fft::fastSize(uint32_t(minimum));
			if(requested < minimum || requested > size_t(std::numeric_limits<int>::max()) / requested / (requested / 2 + 1))
				throw std::invalid_argument("correlation grid must cover 2*bw-1 and fit signed peak indices");
			return requested;
		}

		//@brief: helper struct to compute the cross correlation of 2 spherical functions from their spherical harmonic transformations
		//@reference: Gutman, B., Wang, Y., Chan, T., Thompson, P. M., & Toga, A. W. (2008, October). Shape registration with spherical cross correlation. In 2nd MICCAI workshop on mathematical foundations of computational anatomy (pp. 56-67).
		//@note: the reference is for the generic case (complex functions) but restricting to real valued functions allow for savings from symmetry:
		//    \hat{f}(l, -m) = \hat{f}(l, m) * (-1)^m
		//  additionally since the decomposition of the wigner D function to 2 wigner d functions @ pi/2 introduces more symmetry
		//    d^j_{-k,-m} = (-1)^(   k- m) d^j_{k,m}
		//    d^j_{ k,-m} = (-1)^(j+ k+2m) d^j_{k,m}
		//    d^j_{-k, m} = (-1)^(j+2k+3m) d^j_{k,m}
		//    d^j_{ m, k} = (-1)^(   k- m) d^j_{k,m}
		//  finally since the cross correlation of the real functions is also real there is another factor of 2 savings
		//@note: variable names are consistent with Gutman et. al. (see eq 12 for details) except 'j' is used in place of 'l'
		template <typename Real>
		struct Correlator {
			//@brief          : construct a spherical correlator for a given bandwidth
			//@param bandWidth: maximum bandwidth of spherical harmonic to use in correlation (exclusive)
			Correlator(const size_t bandWidth, size_t side = 0);
			Correlator(const Correlator& rhs);

			//@brief    : compute the rotation of the maximum cross correlation between two spherical functions
			//@param flm: spherical harmonic coefficients for the first function
			//@param gln: spherical harmonic coefficients for the second function
			//@param fMr: true/false if there is/isn't a mirror plane in the first fuction
			//@param fNf: rotational symmetry about z axis in first function (1 for no rotational symmetry)
			//@param eu : location to write rotation of maximum cross correlation as ZYZ euler angle
			//@param ref: true/false to use/not use real space refinement
			//@param eps: convergence criterion for refinement (step size in fractional pixels where, absolute precision is ~eps * pi / bw radians)
			//@return   : maximum cross correlation
			Real correlate(std::complex<Real> const * const flm, std::complex<Real> const * const gln, const bool fMr, const size_t fNf, Real * const eu, const bool ref = true, const Real eps = Real(0.01));

			//@brief     : compute a subpixel maxima in the cross correlation using interpolation
			//@param ind0: pixel to search from (should be near a local maxima)
			//@param eu  : location to write rotation of maximum cross correlation as ZYZ euler angle
			//@param scale: optional pointwise scale values (same linear indexing as xc)
			//@return    : estimated cross correlation of peak
			Real interpPeak(size_t ind0, Real * const eu, Real const * const scale = nullptr);
			
			//@brief     : compute a subpixel maxima in the cross correlation by either interpolation or refinement
			//@param flm : spherical harmonic coefficients for the first function
			//@param gln : spherical harmonic coefficients for the second function
			//@param fMr : true/false if there is/isn't a mirror plane in the first fuction
			//@param fNf : rotational symmetry about z axis in first function (1 for no rotational symmetry)
			//@param eu  : location to write rotation of maximum cross correlation as ZYZ euler angle
			//@param eps : convergence criterion for refinement (step size in fractional pixels where, absolute precision is ~eps * pi / bw radians)
			//@return    : cross correlation of peak
			Real refinePeak(std::complex<Real> const * const flm, std::complex<Real> const * const gln, const bool fMr, const size_t fNf, Real * const eu, const Real eps = Real(0.01));
			
			//@brief     : extract an (N+1)^3 neighborhood around a pixel using periodic boundary conditions
			//@template N: half window size of neighborhood to extract
			//@param idx : vectorized index to extract neighborhood around
			//@param nh  : 3D array of size (N+1)^3 to write neighborhood into
			template <size_t N> void extractNeighborhood(const size_t idx, Real (&nh)[N*2+1][N*2+1][N*2+1]) const;

			//@brief   : compute the index of the pixel closest to an orientation
			//@param eu: ZYZ euler angle to find nearest pixel of
			//@return  : vectorized pixel index
			size_t eulerIndex(Real const * const eu) const;

			//@brief    : compute the orientation of an index
			//@param idx: vectorized pixel index
			//@param eu : location to write ZYZ euler angles
			void indexEuler(const size_t idx, Real * const eu) const;

			//@brief : get the cross correlation from the previous call to correlate
			//@return: cross correlation grid
			const fft::vector<Real>& getXC() const;

			//@brief    : copy the cross correlation from the previous call and convert to ZXZ euler angles with origin at 0
			//@param zxz: zxz euler angle grid to write cross correlation to
			//@note     : phi1 (rotation about Z) increments fastest, phi2 (rotation about Z'') middle, and Phi (rotation about X') slowest
			void extractBunge(Real * const zxz) const;

			//@brief : get the maximum bandwidth
			//@return: maximum bandwidth
			size_t getBw() const {return bw;}

			//@brief : get the cross correlation grid size
			//@return: side length of correlation cube (at least 2 * bw - 1, may be zero padded larger)
			size_t getCubeSize() const {return slP;}

			//@brief : get half the cross correlation grid size
			//@return: side length of correlation cube (at least 2 * bw - 1, may be zero padded larger)
			size_t getHalfSize() const {return bwP;}

			//@brief    : compute the first and second derivatives of the cross correlation at a single rotation
			//@param flm: spherical harmonic coefficients for the first function
			//@param gln: spherical harmonic coefficients for the second function
			//@param eu : rotation to compute derivatives of cross correlation for as ZYZ euler angle
			//@param jac: location to write jacobian of cross correlation {d/(d eu[0]), d/(d eu[1]), d/(d eu[2])}
			//@param hes: location to write hessian (3x3 matrix as 9 component vector) of cross correlation hes_ij = d/(d eu[i]) * d/(d eu[j])
			//@param mBW: maximum bandwidth to use in calculation (must be <= bw)
			//@param fMr: true/false if there is/isn't a mirror plane in the first fuction
			//@param fNf: rotational symmetry about z axis in first function (1 for no rotational symmetry)
			//@param der: true/false to compute derivatives/only cross correlation
			//@return   : cross correlation for rotation eu
			Real derivatives(std::complex<Real> const * const flm, std::complex<Real> const * const gln, Real const * const eu, Real * const jac, Real * const hes, const size_t mBW, const bool fMr, const size_t fNf, const bool der = true);

			// Both normalization integrals use the same window and rotation.
			std::array<Real, 2> windowSums(const std::complex<Real>* flm, const std::complex<Real>* flm2,
			                               const std::complex<Real>* window, const Real* eu, bool mirror, size_t fold) {
				return evaluate<false, true>(flm, flm2, window, eu, nullptr, nullptr, bw, mirror, fold);
			}

			//@brief    : choose the refinement kernel
			//@param use: true to build the full Wigner d table at each beta (original kernel),
			//            false to run the recursion alongside the sums (default)
			//@note     : both kernels agree to rounding, the table form is kept for validation
			void setTableRefine(const bool use) {useTableRefine = use;}

		private:
			template<bool Derivatives, bool Pair>
			std::array<Real, 2> evaluate(const std::complex<Real>* flm, const std::complex<Real>* flm2,
			                             const std::complex<Real>* gln, const Real* eu, Real* jac, Real* hes,
			                             size_t mBW, bool mirror, size_t fold) {
				return useTableRefine ? evaluateTable<Derivatives, Pair>(flm, flm2, gln, eu, jac, hes, mBW, mirror, fold)
				                      : evaluateLanes<Derivatives, Pair>(flm, flm2, gln, eu, jac, hes, mBW, mirror, fold);
			}
			template<bool Derivatives, bool Pair>
			std::array<Real, 2> evaluateTable(const std::complex<Real>* flm, const std::complex<Real>* flm2,
			                                  const std::complex<Real>* gln, const Real* eu, Real* jac, Real* hes,
			                                  size_t mBW, bool mirror, size_t fold);
			template<bool Derivatives, bool Pair>
			std::array<Real, 2> evaluateLanes(const std::complex<Real>* flm, const std::complex<Real>* flm2,
			                                  const std::complex<Real>* gln, const Real* eu, Real* jac, Real* hes,
			                                  size_t mBW, bool mirror, size_t fold);
			std::vector<std::complex<Real>> alphaPhase, gammaPhase;
			std::vector<Real> betaScale;
			std::vector<Real> halfPowers;//powers of cos(beta/2) and sin(beta/2)
			std::vector<Real> laneWork;//per order scratch for evaluateLanes
			bool useTableRefine;

			protected:

				// Normalized phases prepare this once during construction. Correlators
				// accepting arbitrary masters keep a separate, replaceable cache.
				struct Master {
					size_t fold = 0;
					std::vector<std::complex<Real>> fmPre;
					accelerator::Storage<Real, accelerator::Master> device{};
				};
				void prepareMaster(Master& master, const std::complex<Real>* flm, size_t fold);

				//@brief    : compute the cross correlation between two spherical functions
				//@param flm: spherical harmonic coefficients for the first function
				//@param gln: spherical harmonic coefficients for the second function
				//@param fMr: true/false if there is/isn't a mirror plane in the first fuction
				//@param fNf: rotational symmetry about z axis in first function (1 for no rotational symmetry)
				//@param pXc: location to write cross correlation
				//@param master: shared reference coefficients, if fixed for this phase
				void compute(std::complex<Real> const * const flm, std::complex<Real> const * const gln, const bool fMr, const size_t fNf, Real * const pXc, const Master* master = nullptr);

				//@brief : find the maximum cross correlation grid point
				//@return: index of maximum cross correlation from previous call to correlate
				size_t findPeak();

				bool syncXcHost() const;
				Real fitPeak(const size_t knm[3], Real samples[3][3][3], Real* eu) const;

				struct Constants;
				const size_t                           bw   ;//maximum bandwidth to use (exclusive)
				const size_t                           sl   ;//side length of grid in euler space (2 * bandWidth - 1)
				const size_t                           slP  ;//zero padded side length of grid in euler space (2 * bandWidth - 1)
				const size_t                           bwP  ;//zero padded bandwidth (slP + 1) / 2
				const std::shared_ptr<const Constants> xcLut;//read only values (can be shared across threads)
				fft::SepRealFFT3D<Real>                plan ;//per-correlator FFT plan/state to avoid cross-thread serialization
				std::vector< std::complex<Real> >      fm   ;//2d lookup table to hold \hat{f}(j,m) * d^j_{m, k} for all j and m (for any given k)
				bool                                   precomputeFmEnabled;//cache flm*wigner terms across patterns
				const std::complex<Real>* cachedFlm = nullptr;
				Master cache;
				std::vector< std::complex<Real> >      gn   ;//1d lookup table to hold \bar{\hat{g}(j,n)} * d^j_{k,n} for all j (for any given k and n)
				std::vector< uint_fast8_t >            nz0  ;//reusable systemic-zero mask for even n parity
				std::vector< uint_fast8_t >            nz1  ;//reusable systemic-zero mask for odd  n parity
				fft::vector< std::complex<Real> >      fxc  ;//fft of cross correlation (in fftw multi dimensional real format)
				mutable fft::vector<      Real  >      xc   ;//real space cross correlation (this is what we're after)
				// Grouped CUDA searches return just the peak neighborhood.
				// Allocate full host grids only for scalar searches, reads or fallback.
				Real* localGrid() const {
					if(xc.empty()) xc.resize(slP * slP * bwP);
					return xc.data();
				}
				struct BetaKey {
					Real angle = 0;
					size_t bandwidth = 0, fold = 0;
				} betaKey;
				std::vector<              Real  >      dBeta;//wigner (lowercase) d lookup table for arbitrary beta (for realspace refinement)
		};

		//@brief: intermediate class to impose condition that makes abstracting (un)normalized easier
		template <typename Real>
		struct PhaseCorrelator : protected Correlator<Real> {
			//@brief   : require bandwidth for construction
			//@param bw: bandwidth
			PhaseCorrelator(const size_t bw, size_t side = 0) : Correlator<Real>(bw, side) {}

			//@brief: default destructor (for unique_ptr)
			virtual ~PhaseCorrelator() = default;

			//@brief : get a copy of the stored spherical correlator
			//@return: unique pointer to copy of current correlator
			virtual std::unique_ptr<PhaseCorrelator> clone() const = 0;

			//@brief    : compute the rotation of the maximum (un)normalized cross correlation between two spherical functions
			//@param gln: spherical harmonic coefficients for the template function
			//@param eu : location to write rotation of maximum normalized cross correlation as ZYZ euler angle
			//@param ref: true/false to use/not use real space refinement
			//@param eps: convergence criterion for refinement (step size in fractional pixels where, absolute precision is ~eps * pi / bw radians)
			//@return   : maximum (un)normalized cross correlation
			//@note     : flm, fMr, and fNf stored in derived class
			virtual Real correlate(std::complex<Real> const * const gln, Real * const eu, const bool ref = true, const Real eps = Real(0.01)) = 0;

			//@brief     : compute a subpixel maxima in the (un)normalized cross correlation by either interpolation or refinement
			//@param gln : spherical harmonic coefficients for the second function
			//@param eu  : location to write rotation of maximum cross correlation as ZYZ euler angle
			//@param eps : convergence criterion for refinement (step size in fractional pixels where, absolute precision is ~eps * pi / bw radians)
			//@return    : cross correlation of peak
			virtual Real refinePeak(std::complex<Real> const * const gln, Real * const eu, const Real eps = Real(0.01)) = 0;
		};

		//@brief    : dervied class to compute un-normalized cross correlation
		template <typename Real>
		struct UnNormalizedCorrelator : public PhaseCorrelator<Real> {
			std::shared_ptr< std::vector< std::complex<Real> > > flm;//actual harmonics
			const bool                                           fMr;//z mirror flag
			const size_t                                         fNf;//n fold symmetry

			//@brief          : construct a spherical correlator for a given bandwidth
			//@param bandWidth: maximum bandwidth of spherical harmonic to use in correlation (exclusive)
			//@param flm      : spherical harmonic coefficients for the reference function
			//@param fMr      : true/false if there is/isn't a mirror plane in the reference fuction
			//@param fNf      : rotational symmetry about z axis in reference function (1 for no rotational symmetry)
			UnNormalizedCorrelator(const size_t bandWidth, std::shared_ptr< std::vector< std::complex<Real> > > flm, const bool fMr, const size_t fNf, size_t side = 0) : PhaseCorrelator<Real>(bandWidth, side), flm(flm), fMr(fMr), fNf(fNf) {}

			//@brief    : compute the rotation of the maximum cross correlation between two spherical functions
			//@param gln: spherical harmonic coefficients for the template function
			//@param eu : location to write rotation of maximum cross correlation as ZYZ euler angle
			//@param ref: true/false to use/not use real space refinement
			//@param eps: convergence criterion for refinement (step size in fractional pixels where, absolute precision is ~eps * pi / bw radians)
			//@return   : maximum
			Real correlate(std::complex<Real> const * const gln, Real * const eu, const bool ref = true, const Real eps = Real(0.01)) {return Correlator<Real>::correlate(flm->data(), gln, fMr, fNf, eu, ref, eps);}

			//@brief     : compute a subpixel maxima in the cross correlation by either interpolation or refinement
			//@param gln : spherical harmonic coefficients for the second function
			//@param eu  : location to write rotation of maximum cross correlation as ZYZ euler angle
			//@param eps : convergence criterion for refinement (step size in fractional pixels where, absolute precision is ~eps * pi / bw radians)
			//@return    : cross correlation of peak
			Real refinePeak(std::complex<Real> const * const gln, Real * const eu, const Real eps = Real(0.01)) {return Correlator<Real>::refinePeak(flm->data(), gln, fMr, fNf, eu, eps);}

			//@brief : get a copy of the stored spherical correlator
			//@return: unique pointer to copy of current correlator
			std::unique_ptr<PhaseCorrelator<Real> > clone() const {return std::unique_ptr<PhaseCorrelator<Real> >(new UnNormalizedCorrelator(*this));}
		};

		//@brief    : dervied class to compute normalized cross correlation
		//@reference: Huhle, B., Schairer, T., and Strasser, W. (2009) Normalized Cross-Correlation Using SOFT
		//@note     : this class assumes the refernce function has full support
		template <typename Real>
		struct NormalizedCorrelator : public PhaseCorrelator<Real> {
			struct Constants;//helper struct to hold read only constants
			const std::shared_ptr<const Constants> ncLut;//read only values (can be shared across threads)

			//@brief          : construct a spherical correlator for a given bandwidth
			//@param bandWidth: maximum bandwidth of spherical harmonic to use in correlation (exclusive)
			//@param flm      : spherical harmonic coefficients for the reference function
			//@param flm2     : spherical harmonic coefficients for the reference (function^2)
			//@param fMr      : true/false if there is/isn't a mirror plane in the reference fuction
			//@param fNf      : rotational symmetry about z axis in reference function (1 for no rotational symmetry)
			//@param mlm      : spherical harmonic coefficients for the mask function
			NormalizedCorrelator(const size_t bandWidth, std::complex<Real> const * const flm, std::complex<Real> const * const flm2, const bool fMr, const size_t fNf, std::complex<Real> const * const mlm, size_t side = 0);

			// Each worker owns its stream. Only CPU refinement and harmonic
			// analysis may run between submission and collection of the peaks.
			int batchWidth() const;
			bool submitBatch(const std::complex<Real>* gln, int batch);
			const accelerator::Peak* waitBatch();
			Real interpolatePeak(size_t index, const double* values, Real* eu) const;

			//@brief    : compute the rotation of the maximum normalized cross correlation between two spherical functions
			//@param gln: spherical harmonic coefficients for the template function
			//@param eu : location to write rotation of maximum normalized cross correlation as ZYZ euler angle
			//@param ref: true/false to use/not use real space refinement
			//@param eps: convergence criterion for refinement (step size in fractional pixels where, absolute precision is ~eps * pi / bw radians)
			//@return   : maximum (semi)normalized cross correlation [still needs to be divided by the standard deviation of the pattern function]
			Real correlate(std::complex<Real> const * const gln, Real * const eu, const bool ref = true, const Real eps = Real(0.01));

			//@brief     : compute a subpixel maxima in the normalized cross correlation by either interpolation or refinement
			//@param gln : spherical harmonic coefficients for the second function
			//@param eu  : location to write rotation of maximum cross correlation as ZYZ euler angle
			//@param eps : convergence criterion for refinement (step size in fractional pixels where, absolute precision is ~eps * pi / bw radians)
			//@return    : cross correlation of peak
			//@note      : to be fully robust this should use the chain rule to account for the effects of shifting the window (which it doesn't currently do)
			//             not using the chain rule assumes that the effect of the window is small near the peak
			Real refinePeak(std::complex<Real> const * const gln, Real * const eu, const Real eps = Real(0.01));

			//@brief : get a copy of the stored spherical correlator
			//@return: unique pointer to copy of current correlator
			std::unique_ptr<PhaseCorrelator<Real> > clone() const {return std::unique_ptr<PhaseCorrelator<Real> >(new NormalizedCorrelator(*this));}
		};
	}

}

////////////////////////////////////////////////////////////////////////
//                          Implementations                           //
////////////////////////////////////////////////////////////////////////

#include <algorithm>
#include <cmath>
#include <cstdlib>

#include "constants.hpp"
#include "wigner.hpp"
#include "util/linalg.hpp"

#ifndef EMSPHINX_RESTRICT
#if defined(_MSC_VER)
#define EMSPHINX_RESTRICT __restrict
#else
#define EMSPHINX_RESTRICT __restrict__
#endif
#endif

namespace emsphinx {

	namespace sphere {
		//helper struct to hold read only constants needed by Correlator (for sharing across threads)
		template <typename Real>
		struct Correlator<Real>::Constants {
			//these members could be shared across threads since they should be read only after construction
			// const size_t                      bw  ;//maximum bandwidth to use (exclusive)
			// const size_t                      sl  ;//side length of grid in euler space (2 * bandWidth - 1)
			accelerator::Storage<Real, accelerator::Wigner> deviceWigD{};
			std::vector<              Real  > wigD;//lookup table for wigner d functions
			std::vector<              Real  > wigE;//lookup table for dTablePre
			std::vector<              Real  > wigW;//lookup table for dTablePre
			std::vector<              Real  > wigB;//lookup table for dTablePre
			size_t                            lanes;    //bw rounded up to a whole number of SIMD vectors
			std::vector<              Real  > rootJX;   //sqrt(j^2 - x^2) at [j * lanes + x] (zero for x >= j)
			std::vector<              Real  > invRootJX;//1 / sqrt(j^2 - x^2) at [j * lanes + x] (zero for x >= j)
			std::vector<              Real  > seedKM;   //sqrt((2k+1) / ((k+m+1) * (k-m+1))) at [k * bw + m] for m <= k

			//@brief   : construct a set of constants for a given max bandwidth
			//@param bw: maximum bandwidth of spherical harmonic to use in correlation (exclusive)
			//@param fs: fft size (cube side length)
			Constants(const size_t bw, const size_t fs);
		};

		//helper struct to hold additional read only constants needed by NormalizedCorrelator (for sharing across threads)
		template <typename Real>
		struct NormalizedCorrelator<Real>::Constants {
			//these members could be shared across threads since they should be read only after construction
			typename Correlator<Real>::Master master;
			std::vector<              Real  > rDen;//reciprocal of denominator for normalization over euler angle grid (computed via equation 8 in reference)
			fft::vector< std::complex<Real> > flm ;//spherical harmonic coefficients for the reference function
			fft::vector< std::complex<Real> > flm2;//spherical harmonic coefficients for the reference (function^2)
			fft::vector< std::complex<Real> > mlm ;//spherical harmonic coefficients for the mask function
			bool                              mr  ;//does flm have a mirror plane at the equator
			size_t                            nf  ;//rotational symmetry of flm about z axis
			accelerator::Storage<Real, accelerator::Normalization> normalization{};

			//@brief     : construct a spherical correlator for a given bandwidth
			//@param cor : correlator object
			//@param flm : spherical harmonic coefficients for the reference function
			//@param flm2: spherical harmonic coefficients for the reference (function^2)
			//@param fMr : true/false if there is/isn't a mirror plane in the reference fuction
			//@param fNf : rotational symmetry about z axis in reference function (1 for no rotational symmetry)
			//@param mlm : spherical harmonic coefficients for the mask function
			Constants(NormalizedCorrelator<Real>* cor, std::complex<Real> const * const flm, std::complex<Real> const * const flm2, const bool fMr, const size_t fNf, std::complex<Real> const * const mlm);

			//@brief    : compute the normalization denominator at an arbitrary rotation
			//@param cor: correlator object
			//@param eu : rotation to compute normalization for
			//@return   : normalization
			Real denominator(Correlator<Real>& cor, Real * const eu) const;
		};

		namespace detail {
			//@brief   : compute product of ab * cd and ad * conj(cd) without duplicate flops
			//@param ab: first  complex number (a + bi)
			//@param cd: second complex number (c + di)
			//@param vp: location to write ab *      cd
			//@param vc: location to write ab * conj(cd)
			template <typename T>
			inline void conjMult(const std::complex<T>& ab, const std::complex<T>& cd, std::complex<T>& vp, std::complex<T>& vc);

			//@brief    : convert a vectorized index in the 3d cross correlation grid to individual components
			//@param idx: vectorized index
			//@param sl : side length of cube
			//@param knm: location to write indices (z,y,x)
			inline void extractInds(size_t idx, const size_t sl, size_t knm[3]);

			// The stored grid contains only 0 <= k <= floor(side/2). When
			// reflecting a beta slice, shift *every* alpha and gamma in that
			// slice by half a turn. The adjacent slices remain unchanged.
			inline size_t neighborhoodIndex(const size_t center[3], size_t side, size_t radius,
			                                size_t k, size_t n, size_t m) {
				const size_t offset = side - radius % side;
				k = (center[0] + offset + k) % side;
				const bool reflected = k > side / 2;
				const size_t shift = offset + (reflected ? side / 2 : 0);
				n = (center[1] + shift + n) % side;
				m = (center[2] + shift + m) % side;
				return ((reflected ? side - k : k) * side + n) * side + m;
			}

			//@brief: interpolate subpixel peak location from a 3d voxel grid
			//@param p: neighborhood around peak
			//@param x: location to store subpixel maxima location within neighborhood (z, y, x from -1->1)
			//@param return: value of fit quadratic at maxima
			template <typename Real, typename PixelType>
			Real interpolateMaxima(PixelType p[3][3][3], Real x[3]);

		}

		//@brief   : construct a set of constants for a given max bandwidth
		//@param bw: maximum bandwidth of spherical harmonic to use in correlation (exclusive)
		//@param fs: fft size (cube side length)
		template <typename Real>
		Correlator<Real>::Constants::Constants(const size_t bw, const size_t fs) : 
			wigD(bw * bw * bw),
			wigE(bw * bw     ),
			wigW(bw * bw * bw),
			wigB(bw * bw * bw),
			lanes((bw + 7) / 8 * 8),
			rootJX(bw * lanes),
			invRootJX(bw * lanes),
			seedKM(bw * bw)
		{
			(void)fs;
			wigner::dTable<Real>(bw, wigD.data(), true);
			wigner::dTablePreBuild<Real>(bw, wigE.data(), wigW.data(), wigB.data());
			for(size_t j = 0; j < bw; j++) {
				for(size_t x = 0; x < j; x++) {
					const Real r = std::sqrt(Real((j + x) * (j - x)));
					rootJX   [j * lanes + x] = r;
					invRootJX[j * lanes + x] = Real(1) / r;
				}
				for(size_t m = 0; m <= j; m++) {//same expression as wigner::a_km_*
					const int64_t k = int64_t(j), mm = int64_t(m);
					seedKM[j * bw + m] = std::sqrt( Real( 2*k+1 ) / ( (k+mm+1) * (k-mm+1) ) );
				}
			}
			if constexpr(accelerator::supported<Real>) {
				deviceWigD = accelerator::uploadWigner(wigD.data(), wigD.size());
			}
		}

		template <typename Real>
		Correlator<Real>::Correlator(const size_t bandWidth, size_t side) :
			bw   (bandWidth                                 ),
			sl   (2 * bw - 1                                ),
			slP  (correlationSide(bw, side)                 ),
			bwP  ( (slP) / 2 + 1                            ),
			xcLut(std::make_shared<const Constants>(bw, slP)),
			plan (slP, fft::flag::Plan::Patient             ),
			fm   (bw * bw                                   ),
			precomputeFmEnabled(runtimeOptions().precomputeFm),
			gn   (bw                                        ),
			nz0  (bwP                                       ),
			nz1  (bwP                                       ),
			useTableRefine(runtimeOptions().tableRefine     )
		{}

		template <typename Real>
		Correlator<Real>::Correlator(const Correlator<Real>& rhs) :
			bw   (rhs.bw                                    ),
			sl   (rhs.sl                                    ),
			slP  (rhs.slP                                   ),
			bwP  (rhs.bwP                                   ),
			xcLut(rhs.xcLut                                 ),
			plan (slP, fft::flag::Plan::Patient             ),
			fm   (rhs.fm.size()                             ),
			precomputeFmEnabled(rhs.precomputeFmEnabled     ),
			gn   (rhs.gn.size()                             ),
			nz0  (rhs.nz0.size()                            ),
			nz1  (rhs.nz1.size()                            ),
			useTableRefine(rhs.useTableRefine               )
		{}

		template <typename Real>
		void Correlator<Real>::prepareMaster(Master& master, const std::complex<Real>* flm, size_t fold) {
			master.fold = fold;
			auto& fmPre = master.fmPre;
			if(precomputeFmEnabled) {
				fmPre.assign(bw * bw * bw, std::complex<Real>(0));
				for(size_t k = 0; k < bw; ++k) {
					Real const * pWig = xcLut->wigD.data() + k * bw;
					for(size_t m = 0; m < bw; ++m) {
						const size_t start = std::max(k, m);
						const size_t base = (k * bw + m) * bw;
						for(size_t j = start; j < bw; ++j) {
							fmPre[base + j] = flm[m * bw + j] * pWig[j];
						}
						pWig += bw * bw;
					}
				}
			}
			if constexpr(accelerator::supported<Real>) {
				master.device = accelerator::uploadMaster(plan.gpuState.get(), xcLut->deviceWigD.get(),
					precomputeFmEnabled ? fmPre.data() : flm, bw, fold, precomputeFmEnabled);
			}
		}

		//@brief : ensure host xc buffer is synchronized from device when needed
		//@return: true if host xc is valid after return
		template <typename Real>
		bool Correlator<Real>::syncXcHost() const {
			Real* grid = localGrid();
			if constexpr(accelerator::supported<Real>) return accelerator::download(plan.gpuState.get(), grid);
			return true;
		}

		//@brief : get the cross correlation from the previous call to correlate
		//@return: cross correlation grid
		template <typename Real>
		const fft::vector<Real>& Correlator<Real>::getXC() const {
			if(!syncXcHost()) throw std::runtime_error("failed to download correlation grid");
			return xc;
		}

		//@brief: compute the cross correlation between two spherical functions
		//@param flm: spherical harmonic coefficients for the first function
		//@param gln: spherical harmonic coefficients for the second function
		//@param fMr: true/false if there is/isn't a mirror plane in the first fuction
		//@param fNf: rotational symmetry about z axis in first function (1 for no rotational symmetry)
		//@param eu : location to write rotation of maximum cross correlation as ZYZ euler angle
		//@param ref: true/false to use/not use real space refinement
		//@param eps: convergence criterion for refinement (step size in fractional pixels where, absolute precision is ~eps * pi / bw radians)
		//@return   : maximum cross correlation
		template <typename Real>
		Real Correlator<Real>::correlate(std::complex<Real> const * const flm, std::complex<Real> const * const gln, const bool fMr, const size_t fNf, Real * const eu, const bool ref, const Real eps) {
			compute(flm, gln, fMr, fNf, localGrid());//compute cross correlation on euler grid
			const size_t ind0 = findPeak();//find maximum cross correlation
			const Real peak = interpPeak(ind0, eu);
			return ref ? refinePeak(flm, gln, fMr, fNf, eu, eps) : peak;//refine peak if needed
		}

		//@brief     : compute a subpixel maxima in the cross correlation using interpolation
		//@param ind0: pixel to search from (should be near a local maxima)
		//@param eu  : location to write rotation of maximum cross correlation as ZYZ euler angle
		//@return    : estimated cross correlation of peak
		template <typename Real>
		Real Correlator<Real>::interpPeak(size_t ind0, Real * const eu, Real const * const scale) {
			//convert from vectored index to k,n,m indices
			size_t knm[3];
			detail::extractInds(ind0, slP, knm);

			Real samples[3][3][3];
			double values[27];
			bool gathered = false;
			if constexpr(accelerator::supported<Real>) {
				gathered = accelerator::neighborhood(plan.gpuState.get(), ind0, values);
			}
			if(!gathered && !syncXcHost()) throw std::runtime_error("failed to download correlation grid");
			for(size_t k = 0; k < 3; ++k) for(size_t n = 0; n < 3; ++n) for(size_t m = 0; m < 3; ++m) {
				const size_t index = detail::neighborhoodIndex(knm, slP, 1, k, n, m);
				Real sample = gathered ? Real(values[9*k + 3*n + m]) : xc[index];
				if(scale) sample *= scale[index];
				samples[k][n][m] = sample;
			}
			return fitPeak(knm, samples, eu);
		}

		// Use the same peak fit and Euler conversion for every backend and batch size.
		template <typename Real>
		Real Correlator<Real>::fitPeak(const size_t knm[3], Real samples[3][3][3], Real* eu) const {
			Real x[3] = {0,0,0};
			Real peak = detail::interpolateMaxima(samples, x);
			if(std::max(std::fabs(x[0]), std::fabs(x[1])) > Real(1)) {
				std::fill(x, x + 3, Real(0));
				peak = samples[1][1][1];
			}
			eu[0] = ((Real(knm[2]) + x[2])*4 - slP) * emsphinx::Constants<Real>::pi / (2 * slP);
			eu[1] = ((Real(knm[0]) + x[0])*2 - slP) * emsphinx::Constants<Real>::pi / slP;
			eu[2] = ((Real(knm[1]) + x[1])*4 - slP) * emsphinx::Constants<Real>::pi / (2 * slP);
			return peak;
		}

		//@brief     : compute a subpixel maxima in the cross correlation by either interpolation or refinement
		//@param flm : spherical harmonic coefficients for the first function
		//@param gln : spherical harmonic coefficients for the second function
		//@param fMr : true/false if there is/isn't a mirror plane in the first fuction
		//@param fNf : rotational symmetry about z axis in first function (1 for no rotational symmetry)
		//@param eu  : location to write rotation of maximum cross correlation as ZYZ euler angle
		//@param eps : convergence criterion for refinement (step size in fractional pixels where, absolute precision is ~eps * pi / bw radians)
		//@return    : cross correlation of peak
		template <typename Real>
		Real Correlator<Real>::refinePeak(std::complex<Real> const * const flm, std::complex<Real> const * const gln, const bool fMr, const size_t fNf, Real * const eu, const Real eps) {
			//initial setup
			Real eu0[3] = {eu[0], eu[1], eu[2]};//save a copy of the original orientation
			const Real   absEps  = eps * emsphinx::Constants<Real>::pi2 / slP     ;//compute stopping criterion is factor of grid resolution
			const Real   euEps   = std::sqrt(std::numeric_limits<Real>::epsilon());//epsilon for eu[1] being too close to 0 or pi
			const size_t maxIter = 15;//in tests of perfect rotations convergence generally takes at most 3 iterations (some edge cases near degeneracies are slower)
			Real hes[9], jac[3], step[3];//working space for hessian, jacobian, and euler update
			Real prevMag2 = emsphinx::Constants<Real>::pi2 * 3 / slP;//first step better not be more than 1 pixel in each direction

			//newton's method refinement
			try {
				Real peak;
				for(size_t iter = 1; iter <= maxIter; iter++) {
					//build hessian and derivatives
					peak = derivatives(flm, gln, eu, jac, hes, bw, fMr, fNf);

					//the hessian may be (nearly) non positive definate 
					try {//standard newton update computation
						if(std::isnan(hes[4])) throw std::runtime_error("degenerate");
						solve::cholesky(hes, step, jac, 3);//solve for step (this will fail for non definate matricies but thats good since we don't want a saddle point)
						const Real mag2 = step[0]*step[0] + step[1]*step[1] + step[2]*step[2];//compute step size
						if(mag2 > prevMag2) throw std::runtime_error("newton steps must always decrease in magnitude");//so far only a observed near degeneracies
						prevMag2 = mag2;//update step size
					} catch(...) {//there was a problem with the newton update
						//handle degeneracy near eu[1] = 0 and +/-pi
						if(std::isnan(hes[4])) {
							//if we're actually on the degeneracy the beta^2 derivative is undefined, do the 1x1 sub problem
							step[0] = jac[0] / hes[0];
							step[1] = 0;
							step[2] = 0;
						} else {//not degenerate but probably close
							//if we're just close to the degeneracy sovle 2x2 sub problem manually (3rd euler angle is false DoF)
							const Real det = hes[0] * hes[4] - hes[1] * hes[1];
							if(det < euEps) {
								if(std::fabs(det) < euEps) throw std::runtime_error("singular matrix during newton iteration");//don't divide by 0 this should be extremely rare
								if(det < euEps) throw std::runtime_error("converging to saddle during newton iteration");//it isn't clear how often this can happen (limiting the step size prevents occurance in all testing)
							}
							step[0] = (jac[0] * hes[4] - jac[1] * hes[1]) / det;
							step[1] = (jac[1] * hes[0] - jac[0] * hes[1]) / det;
							step[2] = 0;
						}
					}

					//note that we've computed the step, apply and check for convergence
					std::transform(eu, eu + 3, step, eu, std::minus<Real>());//apply step
					std::transform(step, step + 3, step, [](const Real& i){return std::fabs(i);});//convert steps to absolute value
					if(*std::max_element(step, step + 3) < absEps) break;//check for convergence
					if(iter == maxIter) throw std::runtime_error("failed to converge during cross correlation refinement");
				}
				return peak;

			} catch(...) {
				//there are still occasional failures due to the degeneracies behaving as saddle points
				std::copy(eu0, eu0 + 3, eu);//use original orientation
				return derivatives(flm, gln, eu, NULL, NULL, bw, fMr, fNf, false);//compute cross correlation at eu
			}
		}

		//@brief     : extract an (N+1)^3 neighborhood around a pixel using periodic boundary conditions
		//@template N: half window size of neighborhood to extract
		//@param idx : vectorized index to extract neighborhood around
		//@param nh  : 3D array of size (N+1)^3 to write neighborhood into
		template <typename Real>
		template <size_t N>
		void Correlator<Real>::extractNeighborhood(const size_t idx, Real (&nh)[N*2+1][N*2+1][N*2+1]) const {
			if(!syncXcHost()) throw std::runtime_error("failed to download correlation grid");

			//convert from vectored index to k,n,m indices
			size_t knm[3];
			detail::extractInds(idx, slP, knm);

			constexpr size_t W = N * 2 + 1;
			for(size_t k = 0; k < W; ++k) for(size_t n = 0; n < W; ++n) for(size_t m = 0; m < W; ++m)
				nh[k][n][m] = xc[detail::neighborhoodIndex(knm, slP, N, k, n, m)];
		}

		//@brief   : compute the index of the pixel closest to an orientation
		//@param eu: ZYZ euler angle to find nearest pixel of
		//@return  : vectorized pixel index
		template <typename Real>
		size_t Correlator<Real>::eulerIndex(Real const * const eu) const {
			//convert from euler angle to fractional indices
			Real knmR[3] = {
				((eu[1] * (    slP)) / emsphinx::Constants<Real>::pi + slP ) / 2,//beta  -> k
				((eu[2] * (2 * slP)) / emsphinx::Constants<Real>::pi + slP ) / 4,//gamma -> n
				((eu[0] * (2 * slP)) / emsphinx::Constants<Real>::pi + slP ) / 4,//alpha -> m
			};

			//move beta -> [-pi,0] if needed
			const Real sl2 = Real(slP) / 2;
			if(knmR[0] > sl2) {//we're in the upper half of the euler cube
				knmR[0] = Real(slP) - knmR[0];//glide beta
				knmR[1] = std::fmod(knmR[1] + sl2, slP);;//glide gamma
				knmR[2] = std::fmod(knmR[2] + sl2, slP);;//glide gamma
			}

			//convert to nearest neighbors
			const size_t knm[3] = {
				(size_t) std::round(knmR[0]),
				(size_t) std::round(knmR[1]),
				(size_t) std::round(knmR[2]),
			};

			//vectorize
			return knm[0] * slP * slP + knm[1] * slP + knm[2];
		}

		//@brief    : compute the orientation of an index
		//@param idx: vectorized pixel index
		//@param eu : location to write ZYZ euler angles
		template <typename Real>
		void Correlator<Real>::indexEuler(const size_t idx, Real * const eu) const {
			//convert from vectorized to k,n,m
			size_t knm[3];
			detail::extractInds(idx, slP, knm);

			//convert from knm to alpha,beta, gamma
			eu[0] = (Real(knm[2])*4 - slP) * emsphinx::Constants<Real>::pi / (2 * slP);//alpha = 2 * pi * m / slP - pi / 2
			eu[1] = (Real(knm[0])*2 - slP) * emsphinx::Constants<Real>::pi / (    slP);//beta  = 2 * pi * k / slP - pi
			eu[2] = (Real(knm[1])*4 - slP) * emsphinx::Constants<Real>::pi / (2 * slP);//gamma = 2 * pi * n / slP - pi / 2
		}

		//@brief    : copy the cross correlation from the previous call and convert to ZXZ euler angles with origin at 0
		//@param zxz: zxz euler angle grid to write cross correlation to
		//@note     : phi1 (rotation about Z) increments fastest, phi2 (rotation about Z'') middle, and Phi (rotation about X') slowest
		template <typename Real>
		void Correlator<Real>::extractBunge(Real * const zxz) const {
			if(!syncXcHost()) throw std::runtime_error("failed to download correlation grid");

			/*
			//this is extremely poorly implemented as written to keep things obvious
			//this hasn't been updated since zero padding was added
			for(size_t k = 0; k < bw; k++) {
				Real Phi = Real(k) / sl;//[0,0.5)
				for(size_t m = 0; m < sl; m++) {
					Real phi2 = Real(m) / sl;//[0,1)
					phi2 -= Real(0.25);//convert from zxz -> zyz: [-0.25,0.75)
					for(size_t n = 0; n < sl; n++) {
						Real phi1 = Real(n) / sl;//[0,1)
						phi1 += Real(0.25);//convert from zxz -> zyz: [0.25,1.25)

						//we now have fractional zyz euler angles, convert to fractional indices (correct for origin)
						double rm = phi1 + Real(0.25);//[0.5,1.5)
						double rk = Phi  + Real(0.5 );//[0.5,1.0)
						double rn = phi2 + Real(0.25);//[0.0,1.0)

						//now we have indices in the +beta half but we only have the -beta cube, move to bottom half using glide plane
						rm = rm - Real(0.5);//glide alpha: [ 0.0,1.0)
						rk = Real(1.0) - rk;//glide beta : ( 0.0,0.5]
						rn = rn - Real(0.5);//glide gamma: [-0.5,0.5)
						if(std::signbit(rn)) rn += Real(1.0);//[0.0,1.5)

						//finally convert to integer indices in our knm grid
						size_t ik = (size_t)std::round(rk * sl);//, sl-1);
						size_t in = (size_t)std::round(rn * sl);//, bw-1);//if rk == 0.5 we'll round up to bw but we can actually just mirror back instead of glide back
						size_t im = (size_t)std::round(rm * sl);//, sl-1);
						if(ik == bw) ik = bw - 1; 
						if(in == sl) in = 0; 
						if(im == sl) in = 0; 
						if(ik >= bw || in >= sl || im >= sl) continue;

						zxz[k * sl * sl + m * sl + n] = xc[ik * sl * sl + im * sl + in];
					}
				}
			}
			*/

			//slightly more difficult to understand but significantly more efficient
			//this isn't exactly correct since there is a half pixel shift (I picked the rounding direction that puts high correlation near the origin instead of the opposite corner)
			Real * pOut = zxz;//copy pointer to output start
			auto pIn = xc.cbegin() + bwP * slP * slP;//get pointer past last slice
			for(size_t k = 0; k < bwP; k++) {//loop over z slices
				pIn -= slP * slP;//move to previous slice start
				for(size_t m = 0; m < slP; m++) {//loop over rows
					const size_t im = ( slP - 1 - m + bwP + 1) % slP;//get index of row to copy
					auto iter = pIn + im * slP;//get pointer to input row start
					*pOut = *iter;
					std::reverse_copy(iter + 1, iter + slP, pOut + 1);//mirror copy into output row
					pOut += slP;//increment output
				}
			}
		}

		//@brief    : compute the cross correlation between two spherical functions
		//@param flm: spherical harmonic coefficients for the first function
		//@param gln: spherical harmonic coefficients for the second function
		//@param fMr: true/false if there is/isn't a mirror plane in the first fuction
		//@param fNf: rotational symmetry about z axis in first function (1 for no rotational symmetry)
		//@param pXc: location to write cross correlation
		template <typename Real>
		void Correlator<Real>::compute(std::complex<Real> const * const flm, std::complex<Real> const * const gln, const bool fMr, const size_t fNf, Real * const pXc, const Master* master) {
			//naive implementation (no symmetry) to make summation clear
			//this also assumes no zero padding
			/*
			std::fill(fxc.begin(), fxc.end(), std::complex<Real>(0));
			const bool realFft = true;//true/false to use half sized fft format
			const size_t dm = realFft ? bw : sl;//length of fastest indexing dimension
			for(size_t ic = 0; ic < sl; ic++) {
				const int k = ic >= bw ? int(ic) - sl : ic;
				const size_t ak = std::abs(k);
				for(size_t ib = 0; ib < sl; ib++) {
					const int n = ib >= bw ? int(ib) - sl : ib;
					const size_t an = std::abs(n);
					const size_t maxKN = std::max(ak, an);
					for(size_t ia = 0; ia < dm; ia++) {
						const int m = ia >= bw ? int(ia) - sl : ia;
						const size_t am = std::abs(m);
						const size_t start = std::max<size_t>(am, maxKN);
						for(size_t j = start; j < bw; j++) {
							const Real dlkm = wigD[ak * bw * bw + am * bw + j] * wigner::dSign(j, k, m);//wigner::d<Real>(j, k, m);//this is for trans=false
							const Real dlnk = wigD[an * bw * bw + ak * bw + j] * wigner::dSign(j, n, k);//wigner::d<Real>(j, n, k);//this is for trans=false
							const std::complex<Real>& vflm = flm[am * bw + j];//\hat{f}^l_{|m|}
							const std::complex<Real>& vgln = gln[an * bw + j];//\hat{g}^l_{|n|}
							const std::complex<Real> f = std::signbit(m) ? std::conj(vflm) * Real(0 == am % 2 ? 1 : -1) : vflm;//symmetry of real SHT coefficients
							const std::complex<Real> g = std::signbit(n) ? std::conj(vgln) * Real(0 == an % 2 ? 1 : -1) : vgln;//symmetry of real SHT coefficients
							fxc[ic * sl * dm + ib * dm + ia] += f * std::conj(g) * dlkm * dlnk;
						}
					}
				}
			}
			*/

			//the above loop is conceptually simple but has many redundant calculations
			//the loop that follows is mathematically equivalent (for SHT of real functions only!!) much faster:
			// -use \hat{f}^l_{-m} = (-1)^m * \hat{f}^l_{m} for real valued functions (and the same for \hat{g}^l_{-n})
			// -build the fft of a real valued cross correlation
			// -precompute values of \hat{f}^l_{m} * d^l_{k,m}(\frac{\pi}{2}) [stored in fm]
			// -precompute values of \hat{g}^l_{n} * d^l_{n,k}(\frac{\pi}{2}) [stored in gn]
			// -eliminate redundant calculations from f * g and f * conj(g)

			//save some useful values
			const std::complex<Real> cz(0);
			const size_t mBw     = bw          ;//maximum bandwidth to use in calculation (better be <= bw but could be smaller for slight speedup, effectively a top hat filter size)
			const size_t flmFold = std::max(size_t(1), fNf);//rotational symmetry of flm about z axis (flm[m*bw+j] == 0 if m % flmFold != 0)
			const size_t glnFold = 1           ;//rotational symmetry of gln about z axis (gln[n*bw+j] == 0 if n % glnFold != 0)
			const bool   fMir    = fMr         ;//true/false if (flm[m*bw+j] == 0 if (m+j) % 2 != 0)
			const bool   gMir    = false       ;//true/false if (gln[n*bw+j] == 0 if (n+j) % 2 != 0)
			const bool   mirror  = fMir || gMir;//is there at least 1 mirror
			const bool outIsLocalXc = (pXc == xc.data());
			const bool useFmPre = precomputeFmEnabled;
			if(!master) {
				if(cachedFlm != flm || cache.fold != flmFold) {
					prepareMaster(cache, flm, flmFold);
					cachedFlm = flm;
				}
				master = &cache;
			}
			const auto& fmPre = master->fmPre;

			if constexpr(accelerator::supported<Real>) {
				if(accelerator::correlate(plan.gpuState.get(), xcLut->deviceWigD.get(), master->device.get(),
				                          gln, mBw, flmFold, fMir, outIsLocalXc ? nullptr : pXc)) return;
			}

			if(fxc.empty()) fxc.resize(slP * slP * bwP);

			//one value for each column for n % 2 == 0 and n % 2 == 1
			//true if cross correlation at n, m is nonzero, false if it is a systemic zero
			//using an integer array is much faster than bools because of the vector<bool> specialization
			std::fill(nz0.begin(), nz0.end(), uint_fast8_t(0));//false for zero pad columns
			std::fill(nz1.begin(), nz1.end(), uint_fast8_t(0));//false for zero pad columns
			const bool bMirror = fMir && gMir;//do both functions have a mirror
			for(size_t m = 0; m < mBw; m++) {
				const bool match0 = (m + 0) % 2 == 0;//check if parity of m matches parity of n == 0
				const bool match1 = (m + 1) % 2 == 0;//check if parity of m matches parity of n == 1
				const bool mir0   = bMirror && !match0;//there are systemic zeros if both functions have a mirror plane and a parity mismatch
				const bool mir1   = bMirror && !match1;//there are systemic zeros if both functions have a mirror plane and a parity mismatch
				const bool mFold  = 0 != m % flmFold;//there are systemic zeros from rotational symmetry in flm
				nz0[m] = !(mFold || mir0);//for n%2 == 0
				nz1[m] = !(mFold || mir1);//for n%2 == 1
			}

				//loop over planes
				std::complex<Real> v, vnc, vp, vc;
				std::complex<Real>* pK = fxc.data()                  ;//pointer to slice        k
				std::complex<Real>* nK = fxc.data() + slP * slP * bwP;//pointer to slice (slP - k)
				std::complex<Real> *pKpN, *pKnN, *nKpN, *nKnN;//row pointers
				for(size_t k = 0; k < mBw; k++) {//loop over non-zero z slices
					//build per-k lookup of f^j_m * d^j_{m,k}; cached across calls when enabled
					if(!useFmPre) {
						Real const * pWigFm = xcLut->wigD.data() + k * bw;
						std::complex<Real>       * pFm  = fm .data();
						std::complex<Real> const * pFlm = flm       ;
						for(size_t m = 0; m < mBw; m++) {
							for(size_t j = std::max<size_t>(m, k); j < mBw; j++) pFm[j] = pFlm[j] * pWigFm[j];//f^j_m * wigner::d<Real>(j, k, m)
							pWigFm += bw * bw;
							pFm    += bw     ;
							pFlm   += bw     ;
						}
					}
					std::complex<Real> const * fmK = useFmPre ? fmPre.data() + k * mBw * mBw : fm.data();

					//compute pointers to row starts
					pKpN = pK            ;
					nKpN = k ? nK : pK   ;
					pKnN = pK + slP * bwP;
					nKnN = nKpN + slP * bwP;
					const bool posK = k > 0;

					//loop over rows
					for(size_t n = 0; n < bwP; n++) {
					const bool posN = n > 0;
					const bool posKN = posK && posN;
					if(0 == n % glnFold && n < mBw) {//we haven't reached 0 padded rows and gln values are non-zero, compute dot product
						//precompute gln values * wigner d function
						Real const * pWig = xcLut->wigD.data() + (k * bw + n) * bw;
						std::complex<Real> const * pGln = gln + n * bw;
						const size_t maxKN = std::max<size_t>(k, n);
						for(size_t j = maxKN; j < mBw; j++) gn[j] = std::conj(pGln[j]) * pWig[j];//\hat{g}^j_n * wigner::d<Real>(j, n, k)

						// FFTW can overwrite its input. Restore the zero padding
						// on every call along with the active columns.
						const auto& nonZero = n % 2 == 0 ? nz0 : nz1;
						for(size_t m = 0; m < bwP; m++) {
							const size_t indMatch = (m + n) % 2;
							if(nonZero[m]) {//checking for systemic zeros from double mirror and parity mismatch here makes subsequent logic easy
								//build a pair of values as dot product

								v = vnc = std::complex<Real>(0);
								size_t start = std::max<size_t>(m, maxKN);//first valid j
								if(mirror) {//there is a single mirror or double mirror with parity matching
										if(fMir && (start + m) % 2 != 0) ++start;//if fm[start] == 0 skip to next value (first value is zero)
										if(gMir && (start + n) % 2 != 0) ++start;//if gn[start] == 0 skip to next value (first value is zero) [for double mirrors no change here since parities match]
										const bool toggle = (start + m) % 2 == 0;//we don't need to toggle since we're incrementing by 2 but we still may need to negate the result
										for(size_t j = start; j < mBw; j+=2) {
											//do complex multiplication components by hand to eliminate duplicate flops from multiplying with conjugate
											detail::conjMult(fmK[m * mBw + j], gn[j], vp, vc);
											v   += vp;//pF[j] *           gn[j]
											vnc += vc;//pF[j] * std::conj(gn[j])
										}
										if(!toggle) vnc = -vnc;
									} else {
										bool toggle = (start + m) % 2 == 0;
										for(size_t j = start; j < mBw; j++) {
											//do complex multiplication components by hand to eliminate duplicate flops from multiplying with conjugate
											detail::conjMult(fmK[m * mBw + j], gn[j], vp, vc);
											v   +=          vp      ;//   pF[j] *           gn[j]
											vnc += toggle ? vc : -vc;//+/-pF[j] * std::conj(gn[j])
											toggle = !toggle;
										}
									}
								if(!(k % 2 == 0)) vnc = -vnc;//correct for computing negative vnc depending on j/m parity

								//fill in symmetric values using symmetry from: wigner d function, sht of real signal, sht of real pattern
								const bool match = 0 == indMatch;
								if(posKN) {
									pKpN    [m] =  v  ;//fxc( k,  n, m)
									nKnN    [m] =  vnc;//fxc(-k, -n, m)
									if(match) {
										nKpN[m] =  v  ;//fxc(-k,  n, m)
										pKnN[m] =  vnc;//fxc( k, -n, m)
									} else {
										nKpN[m] = -v  ;//fxc(-k,  n, m)
										pKnN[m] = -vnc;//fxc( k, -n, m)
									}
								} else {
									pKpN                  [m] =  v  ;//fxc( k,  n, m)
									if(match) {
										if     (posK) nKpN[m] =  v  ;//fxc(-k,  n, m)
										else if(posN) pKnN[m] =  vnc;//fxc( k, -n, m)
									} else {
										if     (posK) nKpN[m] = -v  ;//fxc(-k,  n, m)
										else if(posN) pKnN[m] = -vnc;//fxc( k, -n, m)
									}
								}
							} else {//in systemic zero
								if(posKN) {
									pKpN[m] = cz;//fxc( k,  n, m)
									nKpN[m] = cz;//fxc(-k,  n, m)
									pKnN[m] = cz;//fxc( k, -n, m)
									nKnN[m] = cz;//fxc(-k, -n, m)
								} else {
									              pKpN[m] = cz;//fxc( k,  n, m)
									if     (posK) nKpN[m] = cz;//fxc(-k,  n, m)
									else if(posN) pKnN[m] = cz;//fxc( k, -n, m)
								}
							}
						}
					} else {//we're in a row of systemic zeros or zero padding
						//fill in systemic zeros from rotational symmetry in gln
						std::fill          (pKpN, pKpN + bwP, cz);//fxc( k,  n, m)
						if(posKN) std::fill(nKnN, nKnN + bwP, cz);//fxc(-k, -n, m)
						if(posK ) std::fill(nKpN, nKpN + bwP, cz);//fxc(-k,  n, m)
						if(posN ) std::fill(pKnN, pKnN + bwP, cz);//fxc( k, -n, m)
					}

					//increment row pointers
					pKpN += bwP;
					nKpN += bwP;
					pKnN -= bwP;
					nKnN -= bwP;
				}

				//increment slice pointers
				pK += slP * bwP;
				nK -= slP * bwP;
			}

			//fill in zero pad slices
			if(mBw < bwP) std::fill(pK, nK + slP * bwP, cz);

			//compute cross correlation via fft
			if constexpr(accelerator::supported<Real>) {
				if(outIsLocalXc && accelerator::inverse(plan.gpuState.get(), fxc.data(), nullptr, flmFold)) return;
			}
			plan.inverse(fxc.data(), pXc, flmFold);
		}

		//@brief : find the maximum cross correlation grid point
		//@return: index of maximum cross correlation from previous call to correlate
		template <typename Real>
		size_t Correlator<Real>::findPeak() {
			if constexpr(accelerator::supported<Real>) {
				size_t index;
				if(accelerator::maximum(plan.gpuState.get(), index)) return index;
			}

			//profiler says this is noticeably faster than std::max_element:
			if(!syncXcHost()) throw std::runtime_error("failed to download correlation grid");
			size_t iMax = 0;
			Real   vMax = xc.front();
			for(size_t i = 0; i < xc.size(); i++) {
				if(xc[i] > vMax) {
					vMax = xc[i];
					iMax = i;
				}
			}
			return iMax;
		}

		//@brief    : compute the first and second derivatives of the cross correlation at a single rotation
		//@param flm: spherical harmonic coefficients for the first function
		//@param gln: spherical harmonic coefficients for the second function
		//@param eu : rotation to compute derivatives of cross correlation for as ZYZ euler angle
		//@param jac: location to write jacobian of cross correlation {d/(d eu[0]), d/(d eu[1]), d/(d eu[2])}
		//@param hes: location to write hessian (3x3 matrix as 9 component vector) of cross correlation hes_ij = d/(d eu[i]) * d/(d eu[j])
		//@param mBW: maximum bandwidth to use in calculation (must be <= bw)
		//@param fMr: true/false if there is/isn't a mirror plane in the first fuction
		//@param fNf: rotational symmetry about z axis in first function (1 for no rotational symmetry)
		//@param der: true/false to compute derivatives/only cross correlation
		//@return   : cross correlation for rotation eu
		template <typename Real>
		Real Correlator<Real>::derivatives(std::complex<Real> const * const flm, std::complex<Real> const * const gln, Real const * const eu, Real * const jac, Real * const hes, const size_t mBW, const bool fMr, const size_t fNf, const bool der) {
			if(der) return evaluate<true, false>(flm, nullptr, gln, eu, jac, hes, mBW, fMr, fNf)[0];
			return evaluate<false, false>(flm, nullptr, gln, eu, nullptr, nullptr, mBW, fMr, fNf)[0];
		}

		namespace detail {
			// Generate exp(i*m*angle) once per rotation. In particular the gamma
			// phases are independent of the master order in the outer loop.
			template<typename Real>
			void orderPhases(Real angle, size_t count, std::vector<std::complex<Real>>& phases) {
				phases.resize(count);
				if(!count) return;
				phases[0] = {1, 0};
				if(count == 1) return;
				const Real s = std::sin(angle), c = std::cos(angle);
				phases[1] = {c, s};
				Real uPrev = 1, u = 2 * s;
				for(size_t m = 2; m < count; ++m) {
					const Real next = s * u * 2 - uPrev;
					const Real sm = m % 2 ? next - s * u : u * c;
					const Real cm = c * phases[m-1].real() * 2 - phases[m-2].real();
					phases[m] = {cm, ((m-1)/2) % 2 ? -sm : sm};
					uPrev = u;
					u = next;
				}
			}
		}

		template<typename Real>
		template<bool Derivatives, bool Pair>
		std::array<Real, 2> Correlator<Real>::evaluateTable(const std::complex<Real>* flm, const std::complex<Real>* flm2,
		                                              const std::complex<Real>* gln, const Real* eu, Real* jac, Real* hes,
		                                              size_t mBW, bool mirror, size_t fold) {
			Real wrk[10] = {}; // correlation, gradient and upper Hessian entries
			Real secondary = 0;
			detail::orderPhases(eu[0], mBW, alphaPhase);
			detail::orderPhases(eu[2], mBW, gammaPhase);
			//bring middle euler angle to [-pi,pi] for wigner calculations
			Real beta = std::fmod(eu[1], emsphinx::Constants<Real>::pi2);
			if(beta > emsphinx::Constants<Real>::pi)
				beta -= emsphinx::Constants<Real>::pi2;
			else if(beta < -emsphinx::Constants<Real>::pi)
				beta += emsphinx::Constants<Real>::pi2;

			//precompute some values for on the fly wigner (uppercase) D calculation
			const Real t = std::cos(beta);
			const bool nB = std::signbit(beta);
			Real csc = 0;
			if constexpr(Derivatives) {
				csc = Real(1) / std::sqrt(Real(1) - t * t) * (nB ? -1 : 1);
				betaScale.resize(mBW);
				for(size_t j = 1; j < mBW; ++j) betaScale[j] = csc / j;
			}
			const size_t flmFold = std::max(size_t(1), std::min(mBW, fold));
			// A failed Newton step can revisit a rotation for a score-only evaluation.
			if(dBeta.size() != bw * bw * bw * 2) {//the table is only needed by this kernel
				dBeta.resize(bw * bw * bw * 2);
				betaKey = BetaKey{};
			}
			if(betaKey.bandwidth != mBW || betaKey.fold != flmFold ||
			   betaKey.angle != beta || std::signbit(betaKey.angle) != nB) {
				wigner::dTablePreRows(mBW, t, nB, dBeta.data(), xcLut->wigE.data(),
				                      xcLut->wigW.data(), xcLut->wigB.data(), flmFold, 0);
				betaKey = {beta, mBW, flmFold};
			}

			const int dJ = mirror ? 2 : 1;
			const int iBW = static_cast<int>(mBW);
			for(int m = 0; m < iBW; m += flmFold) {
				for(int n = 0; n < iBW; ++n) {
					std::complex<Real> agP, agN;
					detail::conjMult(alphaPhase[m], gammaPhase[n], agP, agN);
					if((m + n) % 2) agP = -agP;
					if(m % 2) agN = -agN;
					const int first = std::max(m, n);
					const int start = first + (mirror && (first + m) % 2);
					const Real* row = dBeta.data() + (m * mBW + n) * mBW * 2;

					if constexpr(Derivatives) {
						//compute some prefactors for calculating derivatives of d^j_{m,n}(beta)
						const bool both = m || n;
						const Real weight = (m && n) ? 2 : 1;
						const int mm = m * m;
						const int mn = m * n;
						const int nn = n * n;
						const Real wP = ((m-n)*(m-n) + Real(2) * mn * (1-t)) * csc * csc;
						const Real wN = ((m-n)*(m-n) + Real(2) * mn * (1+t)) * csc * csc;
						for(int j = start; j < iBW; j += dJ) {
							// Differentiate using adjacent degrees of the same Wigner row.
							// The coefficient of degree j-1 vanishes at j=max(m,n).
							const Real d0P = row[2*j], d0N = row[2*j+1];
							const Real jj = Real(j * j);
							const Real scale = betaScale[j];
							const Real prev = std::sqrt((jj - mm) * (jj - nn));
							const Real d1P = ((jj * t - mn) * d0P - (prev ? prev * row[2*j-2] : 0)) * scale;
							const Real d1N = ((jj * t + mn) * d0N + (prev ? prev * row[2*j-1] : 0)) * scale;
							// The Wigner differential equation supplies the second derivative.
							const Real d2P = (wP - j * (j+1)) * d0P - t * csc * d1P;
							const Real d2N = (wN - j * (j+1)) * d0N - t * csc * d1N;

							//compute f^l_m * g^l_n
							std::complex<Real> vp, vc;//\hat{f}^l_{+m} * hat{g}^l_{+n} and \hat{f}^l_{+m} * conj(hat{g}^l_{+n})
							detail::conjMult(flm[m * bw + j], gln[n * bw + j], vp, vc);//do complex multiplication components by hand to eliminate duplicate flops from multiplying with conjugate
							if((j+m)%2 != 0) vp = -vp;

							// For real inputs the negative orders supply the same real
							// contributions. Accumulate each signed pair only once.
							const Real rp = vc.real() * agP.real() - vc.imag() * agP.imag();
							const Real ip = vc.real() * agP.imag() + vc.imag() * agP.real();
							const Real rn = vp.real() * agN.real() - vp.imag() * agN.imag();
							const Real in = vp.real() * agN.imag() + vp.imag() * agN.real();
							const Real p = rp * d0P;
							const Real q = rn * d0N;
							const Real value = weight * (both ? p + q : p);
							wrk[0] += value;
							wrk[1] -= weight * m * (ip * d0P + in * d0N);
							wrk[2] += weight * (both ? rp * d1P + rn * d1N : rp * d1P);
							wrk[3] -= weight * n * (ip * d0P - in * d0N);
							wrk[4] -= mm * value;
							wrk[5] += weight * (both ? rp * d2P + rn * d2N : rp * d2P);
							wrk[6] -= nn * value;
							wrk[7] -= weight * m * (ip * d1P + in * d1N);
							wrk[8] -= weight * n * (ip * d1P - in * d1N);
							wrk[9] -= weight * mn * (p - q);
						}
					} else {
						for(int j = start; j < iBW; j += dJ) {
							auto accumulate = [&](const std::complex<Real>* f, Real& sum) {
								std::complex<Real> vp, vc;
								detail::conjMult(f[m*bw+j], gln[n*bw+j], vp, vc);
								if((j+m) % 2) vp = -vp;
								const Real p = (vc.real()*agP.real() - vc.imag()*agP.imag()) * row[2*j];
								const Real q = (vp.real()*agN.real() - vp.imag()*agN.imag()) * row[2*j+1];
								sum += p;
								if(n) sum += q;
								if(m) {
									sum += q;
									if(n) sum += p;
								}
							};
							accumulate(flm, wrk[0]);
							if constexpr(Pair) accumulate(flm2, secondary);
						}
					}
				}
			}

			//copy result to outputs and return correlation
			if constexpr(Derivatives) {
				std::copy(wrk + 1, wrk + 4, jac);
				hes[0] = wrk[4+0]; hes[1] = wrk[4+3]; hes[2] = wrk[4+5];
				                   hes[4] = wrk[4+1]; hes[5] = wrk[4+4];
				                                      hes[8] = wrk[4+2];
				hes[3] = hes[1]; 
				hes[6] = hes[2]; hes[7] = hes[5]; 
			}
			return {wrk[0], secondary};
		}

		// Newton refinement evaluates the correlation at an arbitrary rotation.
		// Instead of building the full d^j_{m,n}(beta) table and then reading it
		// back, run the three term recursion in degree j for every n at once and
		// accumulate as each degree becomes available. Lanes are indexed by n so
		// the inner loops are contiguous and independent. The recursion weights
		// factor into products of sqrt(j^2 - x^2) for each order, so the only
		// per-pattern tables are small. Results agree with evaluateTable to
		// rounding: the summation order and the factored weights differ.
		template<typename Real>
		template<bool Derivatives, bool Pair>
		std::array<Real, 2> Correlator<Real>::evaluateLanes(const std::complex<Real>* flm, const std::complex<Real>* flm2,
		                                                   const std::complex<Real>* gln, const Real* eu, Real* jac, Real* hes,
		                                                   size_t mBW, bool mirror, size_t fold) {
			const int    B = static_cast<int>(mBW);
			const size_t S = bw;//stride of spectra and lookup tables
			detail::orderPhases(eu[0], mBW, alphaPhase);
			detail::orderPhases(eu[2], mBW, gammaPhase);
			//bring middle euler angle to [-pi,pi] for wigner calculations
			Real beta = std::fmod(eu[1], emsphinx::Constants<Real>::pi2);
			if(beta > emsphinx::Constants<Real>::pi)
				beta -= emsphinx::Constants<Real>::pi2;
			else if(beta < -emsphinx::Constants<Real>::pi)
				beta += emsphinx::Constants<Real>::pi2;
			const Real t  = std::cos(beta);
			const bool nB = std::signbit(beta);
			Real csc = 0;
			if constexpr(Derivatives) {
				csc = Real(1) / std::sqrt(Real(1) - t * t) * (nB ? -1 : 1);
				betaScale.resize(mBW);
				for(int j = 1; j < B; ++j) betaScale[j] = csc / j;
			}

			//recursion constants, see wigner::dTablePreRows
			const bool isType0 = !std::signbit(t);
			const Real tc  = Real(1) - t;
			const Real tcN = Real(1) + t;
			const Real c2  = std::sqrt(tcN / 2);
			const Real s2  = std::sqrt(tc  / 2);
			const Real t0  = isType0 ? tc : t  ;
			const Real tN  = isType0 ? -t : tcN;
			halfPowers.resize(4 * mBW);
			Real* const pc2 = halfPowers.data();
			Real* const ps2 = halfPowers.data() + 2 * mBW;
			for(int i = 0; i < 2 * B; i++) {
				pc2[i] = std::pow(c2, Real(i));
				ps2[i] = std::pow(s2, Real(i));
			}
			// Each chain uses u_jkm_0 (x = 1-c) when c = cos >= 0, otherwise u_jkm_2 (x = c):
			//   u_jkm_0 = -x * J - (KM - J), u_jkm_2 = x * J - KM with J = j (j-1).
			// The forward chain has c = t and the reflected chain (pi - beta) has c = -t.
			const Real sxP = isType0 ? -t0 : t0;
			const Real sxN = isType0 ? tN : -tN;
			const bool jP  = isType0;//forward chain subtracts KM - J
			const bool jN  = !isType0;//reflected chain subtracts KM - J

			//lookup tables
			const Real* const rootJX = xcLut->rootJX.data();
			const Real* const invRoot = xcLut->invRootJX.data();
			const Real* const seedKM = xcLut->seedKM.data();
			const Real* const pE = xcLut->wigE.data();

			//scratch: transposed spectrum, recursion state, per order constants and sums
			constexpr int nState = 4, nConst = 8, nSum = Derivatives ? 12 : (Pair ? 8 : 4);
			constexpr int nFixed = 5, nTotal = Derivatives ? 10 : (Pair ? 2 : 1);
			// Rows are padded to whole vectors. Rows that are not active yet hold
			// zeros and the padded table entries are zero, so they contribute
			// nothing and the loops run without scalar remainders.
			const size_t L = xcLut->lanes;//lane stride
			auto vecEnd = [L](const int count) {return static_cast<int>(std::min(L, (size_t(count) + 7) / 8 * 8));};
			laneWork.resize(2 * S * L + L * (nState + nConst + nSum + nFixed + nTotal));
			Real* const gRe = laneWork.data();
			Real* const gIm = gRe + S * L;
			Real* const lane = gIm + S * L;
			Real* const dP  = lane +  0 * L;//d^j_{m,n}(beta) * sign
			Real* const dPm = lane +  1 * L;//previous degree
			Real* const dN  = lane +  2 * L;//d^j_{m,n}(pi - beta) * sign
			Real* const dNm = lane +  3 * L;//previous degree
			Real* const mnL = lane +  4 * L;//m * n
			Real* const sgn = lane +  5 * L;//sign relating this row to the recursion for max(m,n), min(m,n)
			Real* const wPL = lane +  6 * L;//second derivative weights
			Real* const wNL = lane +  7 * L;
			Real* const agR = lane +  8 * L;//alpha and gamma phases for +n
			Real* const agI = lane +  9 * L;
			Real* const anR = lane + 10 * L;//alpha and gamma phases for -n
			Real* const anI = lane + 11 * L;
			Real* const sum = lane + (nState + nConst) * L;
			Real* const gmR = sum + nSum * L;//gamma phases
			Real* const gmI = gmR + L;
			Real* const nV  = gmI + L;//n
			Real* const nPr = nV  + L;//(-1)^n
			Real* const nNz = nPr + L;//1 for n > 0
			Real* const tot = nNz + L;//per row totals over all orders
			for(int n = 0; n < int(L); ++n) {
				const bool live = n < B;
				gmR[n] = live ? gammaPhase[n].real() : Real(0);
				gmI[n] = live ? gammaPhase[n].imag() : Real(0);
				nV [n] = Real(n);
				nPr[n] = n % 2 ? Real(-1) : Real(1);
				nNz[n] = n ? Real(1) : Real(0);
			}
			std::fill(tot, tot + nTotal * L, Real(0));

			// Transpose to [degree][order]. Padded lanes read entries with order > degree,
			// which the spectra leave unspecified, so store zeros there.
			for(int j = 0; j < B; ++j) {
				Real* const re = gRe + j * L;
				Real* const im = gIm + j * L;
				for(int n = 0; n <= j; ++n) {
					re[n] = gln[n * S + j].real();
					im[n] = gln[n * S + j].imag();
				}
				std::fill(re + j + 1, re + L, Real(0));
				std::fill(im + j + 1, im + L, Real(0));
			}

			const int flmFold = static_cast<int>(std::max(size_t(1), std::min(mBW, fold)));
			for(int m = 0; m < B; m += flmFold) {
				//per order constants, padded rows stay finite and inactive
				std::fill(dP, dP + nState * L, Real(0));
				{
					const Real aR = alphaPhase[m].real(), aI = alphaPhase[m].imag();
					const Real mV = Real(m);
					const Real mPr = m % 2 ? Real(-1) : Real(1);
					const Real low = nB ? Real(1) : Real(0);//rows with n > m take the sign when beta >= 0
					const Real csc2 = csc * csc;
					for(int n = 0; n < int(L); ++n) {
						//detail::conjMult(alpha_m, gamma_n), negated for odd m + n and odd m respectively
						const Real rr = aR * gmR[n], ii = aI * gmI[n];
						const Real ri = aR * gmI[n], ir = aI * gmR[n];
						const Real par = mPr * nPr[n];
						agR[n] = (rr - ii) * par;
						agI[n] = (ir + ri) * par;
						anR[n] = (rr + ii) * mPr;
						anI[n] = (ir - ri) * mPr;
						mnL[n] = mV * nV[n];
						const Real flip = nV[n] <= mV ? low : Real(1) - low;
						sgn[n] = flip * par + (Real(1) - flip);
						if constexpr(Derivatives) {
							const Real d = mV - nV[n];
							wPL[n] = (d * d + Real(2) * mnL[n] * (1-t)) * csc2;
							wNL[n] = (d * d + Real(2) * mnL[n] * (1+t)) * csc2;
						}
					}
				}
				std::fill(sum, sum + nSum * L, Real(0));

				//first and second recursion terms for d^j_{K,M} with K = max(m,n), M = min(m,n)
				auto seed1 = [&](const int n) {
					const int K = std::max(m, n), M = std::min(m, n);
					const Real e = pE[K * S + M];
					dP [n] = pc2[K+M] * ps2[K-M] * e * sgn[n];
					dN [n] = ps2[K+M] * pc2[K-M] * e * sgn[n];
					dPm[n] = 0;
					dNm[n] = 0;
				};
				auto seed2 = [&](const int n) {
					const int K = std::max(m, n), M = std::min(m, n);
					const Real s = seedKM[K * S + M];
					const Real u0 = -t0 * (K + 1) - (M - 1 - K);//wigner::u_km_0
					const Real u2 =  t0 * (K + 1) -  M         ;//wigner::u_km_2
					const Real v0 = -tN * (K + 1) - (M - 1 - K);
					const Real v2 =  tN * (K + 1) -  M         ;
					const Real aP = s * (isType0 ? u0 : u2);
					const Real aN = s * (isType0 ? v2 : v0);
					dPm[n] = dP[n];
					dNm[n] = dN[n];
					dP[n] *= aP;
					dN[n] *= aN;
				};

				for(int j = m; j < B; ++j) {
					//advance every active row to degree j
					if(j == m) {
						for(int n = 0; n <= m; ++n) seed1(n);
					} else if(j == m + 1) {
						for(int n = 0; n <= m; ++n) seed2(n);
						seed1(j);
					} else {
						const Real J    = Real((j - 1) * j);
						const Real tw   = Real(2 * j - 1);
						const Real wM   = invRoot[j * L + m] / Real(j - 1);
						const Real bM   = rootJX[(j - 1) * L + m] * Real(j);
						const Real offP = jP ? J : Real(0);
						const Real offN = jN ? J : Real(0);
						const Real sxPJ = sxP * J;
						const Real sxNJ = sxN * J;
						const Real* const EMSPHINX_RESTRICT wRow = invRoot + j * L;
						const Real* const EMSPHINX_RESTRICT bRow = rootJX + (j - 1) * L;
						Real* const EMSPHINX_RESTRICT p0 = dP;
						Real* const EMSPHINX_RESTRICT p1 = dPm;
						Real* const EMSPHINX_RESTRICT q0 = dN;
						Real* const EMSPHINX_RESTRICT q1 = dNm;
						const Real* const EMSPHINX_RESTRICT km = mnL;
						// Rows j-1 and j are seeded below. The padded loop also passes over
						// them, so take the second seed from the value before the loop.
						const Real keepP = dP[j - 1], keepN = dN[j - 1];
						const int nEnd = vecEnd(j - 1);
						for(int n = 0; n < nEnd; ++n) {
							const Real w  = wRow[n] * wM;
							const Real b  = w * (bRow[n] * bM);
							const Real aP = w * ((sxPJ - (km[n] - offP)) * tw);
							const Real aN = w * ((sxNJ - (km[n] - offN)) * tw);
							const Real nP = aP * p0[n] - b * p1[n];
							const Real nN = aN * q0[n] - b * q1[n];
							p1[n] = p0[n];
							q1[n] = q0[n];
							p0[n] = nP;
							q0[n] = nN;
						}
						dP[j - 1] = keepP;
						dN[j - 1] = keepN;
						seed2(j - 1);
						seed1(j);
					}

					//accumulate this degree for all rows with max(m, n) <= j
					if(mirror && (j + m) % 2) continue;
					const Real fr = flm[m * S + j].real();
					const Real fi = flm[m * S + j].imag();
					const Real sv = (j + m) % 2 ? Real(-1) : Real(1);//sign of f^j_m g^j_n
					const Real* const EMSPHINX_RESTRICT gr = gRe + j * L;
					const Real* const EMSPHINX_RESTRICT gi = gIm + j * L;
					const Real* const EMSPHINX_RESTRICT p0 = dP;
					const Real* const EMSPHINX_RESTRICT q0 = dN;
					const int nEnd = vecEnd(j + 1);
					if constexpr(Derivatives) {
						const Real jj    = Real(j * j);
						const Real c1    = jj * t;
						const Real jj1   = Real(j * (j + 1));
						const Real scale = betaScale[j];
						const Real tcsc  = t * csc;
						const Real qM    = rootJX[j * L + m];
						const Real* const EMSPHINX_RESTRICT qRow = rootJX + j * L;
						const Real* const EMSPHINX_RESTRICT p1 = dPm;
						const Real* const EMSPHINX_RESTRICT q1 = dNm;
						const Real* const EMSPHINX_RESTRICT km = mnL;
						const Real* const EMSPHINX_RESTRICT wp = wPL;
						const Real* const EMSPHINX_RESTRICT wn = wNL;
						Real* const EMSPHINX_RESTRICT s0 = sum + 0 * L;
						Real* const EMSPHINX_RESTRICT s1 = sum + 1 * L;
						Real* const EMSPHINX_RESTRICT s2 = sum + 2 * L;
						Real* const EMSPHINX_RESTRICT s3 = sum + 3 * L;
						Real* const EMSPHINX_RESTRICT s4 = sum + 4 * L;
						Real* const EMSPHINX_RESTRICT s5 = sum + 5 * L;
						Real* const EMSPHINX_RESTRICT s6 = sum + 6 * L;
						Real* const EMSPHINX_RESTRICT s7 = sum + 7 * L;
						Real* const EMSPHINX_RESTRICT s8 = sum + 8 * L;
						Real* const EMSPHINX_RESTRICT s9 = sum + 9 * L;
						Real* const EMSPHINX_RESTRICT sA = sum + 10 * L;
						Real* const EMSPHINX_RESTRICT sB = sum + 11 * L;
						for(int n = 0; n < nEnd; ++n) {
							const Real rr = fr * gr[n], ii = fi * gi[n];
							const Real ri = fr * gi[n], ir = fi * gr[n];
							const Real vcr = rr + ii, vci = ir - ri;
							const Real vpr = (rr - ii) * sv, vpi = (ir + ri) * sv;
							const Real Q   = qM * qRow[n];
							const Real d0P = p0[n], d0N = q0[n];
							const Real d1P = ((c1 - km[n]) * d0P - Q * p1[n]) * scale;
							const Real d1N = ((c1 + km[n]) * d0N + Q * q1[n]) * scale;
							const Real d2P = (wp[n] - jj1) * d0P - tcsc * d1P;
							const Real d2N = (wn[n] - jj1) * d0N - tcsc * d1N;
							s0[n] += vcr * d0P; s1[n] += vci * d0P;
							s2[n] += vpr * d0N; s3[n] += vpi * d0N;
							s4[n] += vcr * d1P; s5[n] += vci * d1P;
							s6[n] += vpr * d1N; s7[n] += vpi * d1N;
							s8[n] += vcr * d2P; s9[n] += vci * d2P;
							sA[n] += vpr * d2N; sB[n] += vpi * d2N;
						}
					} else {
						const auto accumulate = [](const int count, const Real ar, const Real ai, const Real sign, const size_t stride,
						                           const Real* const EMSPHINX_RESTRICT gr, const Real* const EMSPHINX_RESTRICT gi,
						                           const Real* const EMSPHINX_RESTRICT p0, const Real* const EMSPHINX_RESTRICT q0,
						                           Real* const s) {
							Real* const EMSPHINX_RESTRICT s0 = s + 0 * stride;
							Real* const EMSPHINX_RESTRICT s1 = s + 1 * stride;
							Real* const EMSPHINX_RESTRICT s2 = s + 2 * stride;
							Real* const EMSPHINX_RESTRICT s3 = s + 3 * stride;
							for(int n = 0; n < count; ++n) {
								const Real rr = ar * gr[n], ii = ai * gi[n];
								const Real ri = ar * gi[n], ir = ai * gr[n];
								s0[n] += (rr + ii) * p0[n];
								s1[n] += (ir - ri) * p0[n];
								s2[n] += (rr - ii) * sign * q0[n];
								s3[n] += (ir + ri) * sign * q0[n];
							}
						};
						accumulate(nEnd, fr, fi, sv, L, gr, gi, p0, q0, sum);
						if constexpr(Pair) accumulate(nEnd, flm2[m * S + j].real(), flm2[m * S + j].imag(), sv, L, gr, gi, p0, q0, sum + 4 * L);
					}
				}

				//combine the per row sums with the alpha and gamma phases, keeping a total per row
				{
					const Real mV  = Real(m);
					const Real mNz = m ? Real(1) : Real(0);
					const int nEnd = vecEnd(B);
					if constexpr(Derivatives) {
						const Real* const EMSPHINX_RESTRICT s0 = sum;
						Real* const EMSPHINX_RESTRICT w0 = tot;
						for(int n = 0; n < nEnd; ++n) {
							const Real pr = agR[n], pi = agI[n], nr = anR[n], ni = anI[n];
							const Real rp0 = pr * s0[ 0*L+n] - pi * s0[ 1*L+n], ip0 = pi * s0[ 0*L+n] + pr * s0[ 1*L+n];
							const Real rn0 = nr * s0[ 2*L+n] - ni * s0[ 3*L+n], in0 = ni * s0[ 2*L+n] + nr * s0[ 3*L+n];
							const Real rp1 = pr * s0[ 4*L+n] - pi * s0[ 5*L+n], ip1 = pi * s0[ 4*L+n] + pr * s0[ 5*L+n];
							const Real rn1 = nr * s0[ 6*L+n] - ni * s0[ 7*L+n], in1 = ni * s0[ 6*L+n] + nr * s0[ 7*L+n];
							const Real rp2 = pr * s0[ 8*L+n] - pi * s0[ 9*L+n];
							const Real rn2 = nr * s0[10*L+n] - ni * s0[11*L+n];
							const Real both   = mNz + nNz[n] - mNz * nNz[n];//1 if m or n is nonzero
							const Real weight = Real(1) + mNz * nNz[n];//2 if both are nonzero
							const Real wm = weight * mV, wn = weight * nV[n];
							const Real value = weight * (rp0 + both * rn0);
							w0[0*L+n] += value;
							w0[1*L+n] -= wm * (ip0 + in0);
							w0[2*L+n] += weight * (rp1 + both * rn1);
							w0[3*L+n] -= wn * (ip0 - in0);
							w0[4*L+n] -= mV * mV * value;
							w0[5*L+n] += weight * (rp2 + both * rn2);
							w0[6*L+n] -= nV[n] * nV[n] * value;
							w0[7*L+n] -= wm * (ip1 + in1);
							w0[8*L+n] -= wn * (ip1 - in1);
							w0[9*L+n] -= wm * nV[n] * (rp0 - rn0);
						}
					} else {
						for(int k = 0; k < nTotal; ++k) {
							const Real* const EMSPHINX_RESTRICT s0 = sum + 4 * k * L;
							Real* const EMSPHINX_RESTRICT w0 = tot + k * L;
							for(int n = 0; n < nEnd; ++n) {
								const Real p = agR[n] * s0[n] - agI[n] * s0[L+n];
								const Real q = anR[n] * s0[2*L+n] - anI[n] * s0[3*L+n];
								const Real weight = Real(1) + mNz * nNz[n];
								w0[n] += weight * p + (nNz[n] + mNz) * q;
							}
						}
					}
				}
			}

			Real wrk[10] = {};
			for(int k = 0; k < nTotal; ++k) {
				for(int n = 0; n < B; ++n) wrk[k] += tot[k * L + n];
			}
			const Real secondary = Pair ? wrk[1] : Real(0);

			//copy result to outputs and return correlation
			if constexpr(Derivatives) {
				std::copy(wrk + 1, wrk + 4, jac);
				hes[0] = wrk[4+0]; hes[1] = wrk[4+3]; hes[2] = wrk[4+5];
				                   hes[4] = wrk[4+1]; hes[5] = wrk[4+4];
				                                      hes[8] = wrk[4+2];
				hes[3] = hes[1];
				hes[6] = hes[2]; hes[7] = hes[5];
			}
			return {wrk[0], secondary};
		}

		//@brief          : construct a spherical correlator for a given bandwidth
		//@param bandWidth: maximum bandwidth of spherical harmonic to use in correlation (exclusive)
		//@param flm      : spherical harmonic coefficients for the reference function
		//@param flm2     : spherical harmonic coefficients for the reference (function^2)
		//@param fMr      : true/false if there is/isn't a mirror plane in the reference fuction
		//@param fNf      : rotational symmetry about z axis in reference function (1 for no rotational symmetry)
		//@param mlm      : spherical harmonic coefficients for the mask function
		template <typename Real>
		NormalizedCorrelator<Real>::NormalizedCorrelator(const size_t bandWidth, std::complex<Real> const * const flm, std::complex<Real> const * const flm2, const bool fMr, const size_t fNf, std::complex<Real> const * const mlm, size_t side) :
		PhaseCorrelator<Real>::PhaseCorrelator(bandWidth, side),
		ncLut(std::make_shared<const Constants>(this, flm, flm2, fMr, fNf, mlm)) {}

		template <typename Real>
		int NormalizedCorrelator<Real>::batchWidth() const {
			if constexpr(accelerator::supported<Real>) {
				return accelerator::batchWidth(this->plan.gpuState.get(), ncLut->master.device.get(),
				                               ncLut->normalization.get());
			}
			return 0;
		}

		template <typename Real>
		bool NormalizedCorrelator<Real>::submitBatch(const std::complex<Real>* gln, int batch) {
			if constexpr(accelerator::supported<Real>) {
				return accelerator::submit(this->plan.gpuState.get(), this->xcLut->deviceWigD.get(),
				                           ncLut->master.device.get(), ncLut->normalization.get(), gln, ncLut->mr, batch);
			}
			return false;
		}

		template <typename Real>
		const accelerator::Peak* NormalizedCorrelator<Real>::waitBatch() {
			if constexpr(accelerator::supported<Real>) return accelerator::wait(this->plan.gpuState.get());
			return nullptr;
		}

		template <typename Real>
		Real NormalizedCorrelator<Real>::interpolatePeak(size_t index, const double* values, Real* eu) const {
			Real samples[3][3][3];
			for(auto& slice : samples) for(auto& row : slice) for(auto& sample : row) sample = Real(*values++);
			size_t knm[3];
			detail::extractInds(index, this->slP, knm);
			return this->fitPeak(knm, samples, eu);
		}

		//@brief    : compute the rotation of the maximum normalized cross correlation between two spherical functions
		//@param gln: spherical harmonic coefficients for the template function
		//@param eu : location to write rotation of maximum normalized cross correlation as ZYZ euler angle
		//@param ref: true/false to use/not use real space refinement
		//@param eps: convergence criterion for refinement (step size in fractional pixels where, absolute precision is ~eps * pi / bw radians)
		//@return   : maximum (semi)normalized cross correlation [still needs to be divided by the standard deviation of the pattern function]
		template <typename Real>
		Real NormalizedCorrelator<Real>::correlate(std::complex<Real> const * const gln, Real * const eu, const bool ref, const Real eps) {
			//compute cross correlation on euler grid
			Correlator<Real>::compute(ncLut->flm.data(), gln, ncLut->mr, ncLut->nf, this->localGrid(), &ncLut->master);

			if constexpr(accelerator::supported<Real>) {
				size_t index;
				double samples[27];
				if(accelerator::normalizedPeak(this->plan.gpuState.get(), ncLut->normalization.get(), index, samples)) {
					const Real peak = interpolatePeak(index, samples, eu);
					return ref ? refinePeak(gln, eu, eps) : peak;
				}
			}

			//fallback path: host-side normalization
			if(!Correlator<Real>::syncXcHost()) {
				// Device assembly leaves the host spectrum stale. Rebuild it after a device failure.
				Correlator<Real>::compute(ncLut->flm.data(), gln, ncLut->mr, ncLut->nf, this->localGrid(), &ncLut->master);
				if(!Correlator<Real>::syncXcHost()) throw std::runtime_error("failed to download correlation grid");
			}

			//normalize and find peak in single pass
			size_t iMax = 0;
			Real   vMax = Correlator<Real>::xc.front() * ncLut->rDen.front();
			for(size_t i = 0; i < Correlator<Real>::xc.size(); i++) {
				const Real vI = Correlator<Real>::xc[i] * ncLut->rDen[i];//normalize
				if(vI > vMax) {//check for new max
					vMax = vI;
					iMax = i;
				}
			}

			//refine peak
			const Real peak = Correlator<Real>::interpPeak(iMax, eu, ncLut->rDen.data());
			return ref ? NormalizedCorrelator<Real>::refinePeak(gln, eu, eps) : peak;
		}

		//@brief     : compute a subpixel maxima in the normalized cross correlation by either interpolation or refinement
		//@param gln : spherical harmonic coefficients for the second function
		//@param eu  : location to write rotation of maximum cross correlation as ZYZ euler angle
		//@param eps : convergence criterion for refinement (step size in fractional pixels where, absolute precision is ~eps * pi / bw radians)
		//@return    : cross correlation of peak
		//@note      : to be fully robust this should use the chain rule to account for the effects of shifting the window (which it doesn't currently do)
		//             not using the chain rule assumes that the effect of the window is small near the peak
		template <typename Real>
		Real NormalizedCorrelator<Real>::refinePeak(std::complex<Real> const * const gln, Real * const eu, const Real eps) {
			const Real cor = Correlator<Real>::refinePeak(ncLut->flm.data(), gln, ncLut->mr, ncLut->nf, eu, eps);//find unnormalized peak
			return cor / ncLut->denominator(*this, eu);//normalize peak
		}

		//@brief     : construct a spherical correlator for a given bandwidth
		//@param cor : correlator object
		//@param flm : spherical harmonic coefficients for the reference function
		//@param flm2: spherical harmonic coefficients for the reference (function^2)
		//@param fMr : true/false if there is/isn't a mirror plane in the reference fuction
		//@param fNf : rotational symmetry about z axis in reference function (1 for no rotational symmetry)
		//@param mlm : spherical harmonic coefficients for the mask function
		template <typename Real>
		NormalizedCorrelator<Real>::Constants::Constants(NormalizedCorrelator<Real>* cor, std::complex<Real> const * const flm, std::complex<Real> const * const flm2, const bool fMr, const size_t fNf, std::complex<Real> const * const mlm) :
			rDen(cor->getCubeSize() * cor->getCubeSize() * cor->getHalfSize()),//allocate space for denominator
			flm (flm , flm  + cor->bw * cor->bw                              ),//save reference spectra
			flm2(flm2, flm2 + cor->bw * cor->bw                              ),//save reference^2 spectra
			mlm (mlm , mlm  + cor->bw * cor->bw                              ),//save mask spectra
			mr  (fMr                                                         ),//save reference mirror
			nf  (fNf                                                         ) //save reference rotational symmetry
		{
			//first compute window function correlated with reference function
			cor->prepareMaster(master, this->flm.data(), nf);
			cor->compute(this->flm.data(), mlm, mr, nf, rDen.data(), &master);//store result in rDen array

			//next compute window function correlated with reference function^2
			cor->compute(this->flm2.data(), mlm, mr, nf, cor->localGrid());//store result in working array of cor
			if(!cor->syncXcHost()) throw std::runtime_error("failed to download normalization grid");

			//finally compute the integral of the window function
			const Real s2m = mlm[0].real() * std::sqrt(emsphinx::Constants<Real>::pi * Real(4));//assumes the window function is a binary mask [0,4pi]

			//now we have all the parts needed to fill in the first part of the denominator (equation 8)
			std::transform(rDen.cbegin(), rDen.cend(), cor->xc.cbegin(), rDen.begin(), [s2m](const Real& mrf, const Real& mrf2){
				const Real fWbar = mrf / s2m;//equation 9
				return Real(1) / std::sqrt(mrf2 - Real(2) * fWbar * mrf + fWbar * fWbar * s2m);//compute reciprocal once to convert subsequent divisions into multiplications
			});

			if constexpr(accelerator::supported<Real>) {
				normalization = accelerator::uploadNormalization(cor->plan.gpuState.get(), rDen.data(),
				                                                  rDen.size(), cor->bw, nf);
			}
		}

		//@brief    : compute the normalization denominator at an arbitrary rotation
		//@param cor: correlator object
		//@param eu : rotation to compute normalization for
		//@return   : normalization
		template <typename Real>
		Real NormalizedCorrelator<Real>::Constants::denominator(Correlator<Real>& cor, Real * const eu) const {
			const auto [mrf, mrf2] = cor.windowSums(flm.data(), flm2.data(), mlm.data(), eu, mr, nf);

			//finally compute the integral of the window function
			// const Real s2m = mlm[0].real() / std::sqrt(emsphinx::Constants<Real>::pi * Real(4));//assumes the window function is a binary mask, {fractional from [0,1]}
			const Real s2m = mlm[0].real() * std::sqrt(emsphinx::Constants<Real>::pi * Real(4));//assumes the window function is a binary mask [0,4pi]

			//now we have all the parts needed to compute the denominator (equation 8)
			const Real fWbar = mrf / s2m;
			return std::sqrt(mrf2 - Real(2) * fWbar * mrf + fWbar * fWbar * s2m);
		}

		namespace detail {
			//@brief   : compute product of ab * cd and ad * conj(cd) without duplicate flops
			//@param ab: first  complex number (a + bi)
			//@param cd: second complex number (c + di)
			//@param vp: location to write ab *      cd
			//@param vc: location to write ab * conj(cd)
			template <typename T>
			inline void conjMult(const std::complex<T>& ab, const std::complex<T>& cd, std::complex<T>& vp, std::complex<T>& vc) {
				T rr = ab.real() * cd.real();//ac (real * real)
				T ii = ab.imag() * cd.imag();//bd (imag * imag)
				T ri = ab.real() * cd.imag();//ad (real * imag)
				T ir = ab.imag() * cd.real();//bc (imag * real)
				vp.real(rr - ii);
				vc.real(rr + ii);
				vp.imag(ir + ri);
				vc.imag(ir - ri);
			}

			//@brief    : convert a vectorized index in the 3d cross correlation grid to individual components
			//@param idx: vectorized index
			//@param sl : side length of cube
			//@param knm: location to write indices (z,y,x)
			inline void extractInds(size_t idx, const size_t sl, size_t knm[3]) {
				knm[0] = idx / (sl * sl);//k component of idx
				idx -= knm[0] * sl * sl;
				knm[1] = idx / sl;//n component of idx
				idx -= knm[1] * sl;
				knm[2] = idx;//m component of idx
			}

			//@brief: interpolate subpixel peak location from a 3d voxel grid
			//@param p: neighborhood around peak
			//@param x: location to store subpixel maxima location within neighborhood (z, y, x from -1->1)
			//@param return: value of fit quadratic at maxima
			template <typename Real, typename PixelType>
			Real interpolateMaxima(PixelType p[3][3][3], Real x[3]) {
				//compute the 27 biquadradic coefficients, f(x,y,z) = a_{kji} x^i y^j z^k
				//f(0, 0, 0) == a000
				const Real a000 = Real(p[1][1][1]);

				//f(1,0,0) = a000 + a100 + a200 && f(-1,0,0) = a000 - a100 + a200
				const Real a001 = Real(p[1][1][2] - p[1][1][0]) / 2;
				const Real a002 = Real(p[1][1][2] + p[1][1][0]) / 2 - a000;

				//same relationships for y and z
				const Real a010 = Real(p[1][2][1] - p[1][0][1]) / 2;
				const Real a020 = Real(p[1][2][1] + p[1][0][1]) / 2 - a000;
				const Real a100 = Real(p[2][1][1] - p[0][1][1]) / 2;
				const Real a200 = Real(p[2][1][1] + p[0][1][1]) / 2 - a000;
				
				//f( 1, 1,0) = a000 + a100 + a200 + a010 + a020 + a110 + a210 + a120 + a220
				//f( 1,-1,0) = a000 + a100 + a200 - a010 + a020 - a110 - a210 + a120 + a220
				//f(-1, 1,0) = a000 - a100 + a200 + a010 + a020 - a110 + a210 - a120 + a220
				//f(-1,-1,0) = a000 - a100 + a200 - a010 + a020 + a110 - a210 - a120 + a220
				// --> f( 1, 1,0) + f( 1,-1,0) + f(-1, 1,0) + f(-1,-1,0) = 4 * (a000 + a020 + a200 + a220)
				// --> f( 1, 1,0) - f( 1,-1,0) - f(-1, 1,0) + f(-1,-1,0) = 4 * a110
				// --> f( 1, 1,0) - f( 1,-1,0) + f(-1, 1,0) - f(-1,-1,0) = 4 * (a100 + a120)
				// --> f( 1, 1,0) + f( 1,-1,0) - f(-1, 1,0) - f(-1,-1,0) = 4 * (a010 + a210)
				const Real a022 = Real(p[1][2][2] + p[1][2][0] + p[1][0][2] + p[1][0][0]) / 4 - a000 - a020 - a002;
				const Real a011 = Real(p[1][2][2] - p[1][2][0] - p[1][0][2] + p[1][0][0]) / 4;
				const Real a012 = Real(p[1][2][2] + p[1][2][0] - p[1][0][2] - p[1][0][0]) / 4 - a010;
				const Real a021 = Real(p[1][2][2] - p[1][2][0] + p[1][0][2] - p[1][0][0]) / 4 - a001;

				//same relationships for yz and zx
				const Real a220 = Real(p[2][2][1] + p[2][0][1] + p[0][2][1] + p[0][0][1]) / 4 - a000 - a200 - a020;
				const Real a110 = Real(p[2][2][1] - p[2][0][1] - p[0][2][1] + p[0][0][1]) / 4;
				const Real a120 = Real(p[2][2][1] + p[2][0][1] - p[0][2][1] - p[0][0][1]) / 4 - a100;
				const Real a210 = Real(p[2][2][1] - p[2][0][1] + p[0][2][1] - p[0][0][1]) / 4 - a010;
				const Real a202 = Real(p[2][1][2] + p[0][1][2] + p[2][1][0] + p[0][1][0]) / 4 - a000 - a002 - a200;
				const Real a101 = Real(p[2][1][2] - p[0][1][2] - p[2][1][0] + p[0][1][0]) / 4;
				const Real a201 = Real(p[2][1][2] + p[0][1][2] - p[2][1][0] - p[0][1][0]) / 4 - a001;
				const Real a102 = Real(p[2][1][2] - p[0][1][2] + p[2][1][0] - p[0][1][0]) / 4 - a100;

				//similar relationships for corners
				const Real a222 = Real(p[2][2][2] + p[0][0][0] + p[0][2][2] + p[2][0][2] + p[2][2][0] + p[2][0][0] + p[0][2][0] + p[0][0][2]) / 8 - a000 - a200 - a020 - a002 - a022 - a202 - a220;
				const Real a211 = Real(p[2][2][2] + p[0][0][0] + p[0][2][2] - p[2][0][2] - p[2][2][0] + p[2][0][0] - p[0][2][0] - p[0][0][2]) / 8 - a011;
				const Real a121 = Real(p[2][2][2] + p[0][0][0] - p[0][2][2] + p[2][0][2] - p[2][2][0] - p[2][0][0] + p[0][2][0] - p[0][0][2]) / 8 - a101;
				const Real a112 = Real(p[2][2][2] + p[0][0][0] - p[0][2][2] - p[2][0][2] + p[2][2][0] - p[2][0][0] - p[0][2][0] + p[0][0][2]) / 8 - a110;
				const Real a111 = Real(p[2][2][2] - p[0][0][0] - p[0][2][2] - p[2][0][2] - p[2][2][0] + p[2][0][0] + p[0][2][0] + p[0][0][2]) / 8;
				const Real a122 = Real(p[2][2][2] - p[0][0][0] - p[0][2][2] + p[2][0][2] + p[2][2][0] + p[2][0][0] - p[0][2][0] - p[0][0][2]) / 8 - a100 - a120 - a102;
				const Real a212 = Real(p[2][2][2] - p[0][0][0] + p[0][2][2] - p[2][0][2] + p[2][2][0] - p[2][0][0] + p[0][2][0] - p[0][0][2]) / 8 - a010 - a012 - a210;
				const Real a221 = Real(p[2][2][2] - p[0][0][0] + p[0][2][2] + p[2][0][2] - p[2][2][0] - p[2][0][0] - p[0][2][0] + p[0][0][2]) / 8 - a001 - a201 - a021;

				//newton iterate to find maxima
				x[0] = x[1] = x[2] = 0;//initial guess at maximum voxel (z,y,x)
				const size_t maxIter = 25;
				const Real eps = std::sqrt(std::numeric_limits<Real>::epsilon());
				for(size_t i = 0; i < maxIter; i++) {
					//compute components of hessian matrix
					const Real xx = x[0] * x[0]; const Real yy = x[1] * x[1]; const Real zz = x[2] * x[2];
					const Real xy = x[0] * x[1]; const Real yz = x[1] * x[2]; const Real zx = x[2] * x[0];
					const Real h00 = (a200 + a210 * x[1] + a201 * x[2] + a220 * yy + a202 * zz + a211 * yz + a221 * yy * x[2] + a212 * x[1] * zz + a222 * yy * zz) * 2;
					const Real h11 = (a020 + a021 * x[2] + a120 * x[0] + a022 * zz + a220 * xx + a121 * zx + a122 * zz * x[0] + a221 * x[2] * xx + a222 * zz * xx) * 2;
					const Real h22 = (a002 + a102 * x[0] + a012 * x[1] + a202 * xx + a022 * yy + a112 * xy + a212 * xx * x[1] + a122 * x[0] * yy + a222 * xx * yy) * 2;
					const Real h01 = a110 + a111 * x[2] + a112 * zz + (a210 * x[0] + a120 * x[1] + a211 * zx + a121 * yz + a212 * x[0] * zz + a122 * x[1] * zz + (a220 * xy + a221 * xy * x[2] + a222 * xy * zz) * 2) * 2;
					const Real h12 = a011 + a111 * x[0] + a211 * xx + (a021 * x[1] + a012 * x[2] + a121 * xy + a112 * zx + a221 * x[1] * xx + a212 * x[2] * xx + (a022 * yz + a122 * yz * x[0] + a222 * yz * xx) * 2) * 2;
					const Real h02 = a101 + a111 * x[1] + a121 * yy + (a102 * x[2] + a201 * x[0] + a112 * yz + a211 * xy + a122 * x[2] * yy + a221 * x[0] * yy + (a202 * zx + a212 * zx * x[1] + a222 * zx * yy) * 2) * 2;
					
					//build inverse of hessian matrix
					const Real det = h00 * h11 * h22 - h00 * h12 * h12 - h11 * h02 * h02 - h22 * h01 * h01 + h01 * h12 * h02 * 2;
					const Real i00 = (h11 * h22 - h12 * h12) / det;
					const Real i11 = (h22 * h00 - h02 * h02) / det;
					const Real i22 = (h00 * h11 - h01 * h01) / det;
					const Real i01 = (h02 * h12 - h01 * h22) / det;
					const Real i12 = (h01 * h02 - h12 * h00) / det;
					const Real i02 = (h12 * h01 - h02 * h11) / det;

					//compute gradient
					const Real d0 = a100 + a110 * x[1] + a101 * x[2] + a120 * yy + a102 * zz + a111 * yz + a121 * yy * x[2] + a112 * x[1] * zz + a122 * yy * zz + x[0] * (a200 + a210 * x[1] + a201 * x[2] + a220 * yy + a202 * zz + a211 * yz + a221 * yy * x[2] + a212 * x[1] * zz + a222 * yy * zz) * 2;
					const Real d1 = a010 + a011 * x[2] + a110 * x[0] + a012 * zz + a210 * xx + a111 * zx + a112 * zz * x[0] + a211 * x[2] * xx + a212 * zz * xx + x[1] * (a020 + a021 * x[2] + a120 * x[0] + a022 * zz + a220 * xx + a121 * zx + a122 * zz * x[0] + a221 * x[2] * xx + a222 * zz * xx) * 2;
					const Real d2 = a001 + a101 * x[0] + a011 * x[1] + a201 * xx + a021 * yy + a111 * xy + a211 * xx * x[1] + a121 * x[0] * yy + a221 * xx * yy + x[2] * (a002 + a102 * x[0] + a012 * x[1] + a202 * xx + a022 * yy + a112 * xy + a212 * xx * x[1] + a122 * x[0] * yy + a222 * xx * yy) * 2;

					//update x
					const Real step[3] = {
						i00 * d0 + i01 * d1 + i02 * d2,
						i01 * d0 + i11 * d1 + i12 * d2,
						i02 * d0 + i12 * d1 + i22 * d2
					};
					x[0] -= step[0]; x[1] -= step[1]; x[2] -= step[2];

					//check for convergence
					const Real maxStep = std::max(std::max(std::fabs(step[0]), std::fabs(step[1])), std::fabs(step[2]));
					if(maxStep < eps) break;
					if(i+1 == maxIter) std::fill(x, x+3, Real(0));//don't interpolate if convergence wasn't reached
				}

				//compute interpolated value of maxima
				const Real xx = x[0] * x[0]; const Real yy = x[1] * x[1]; const Real zz = x[2] * x[2];
				const Real xy = x[0] * x[1]; const Real yz = x[1] * x[2]; const Real zx = x[2] * x[0];
				const Real vPeak = a000                    + a111 * x[0] * x[1] * x[2] + a222 * xx   * yy   * zz
				                 + a100 * x[0]             + a010 * x[1]               + a001 * x[2]
				                 + a200 * xx               + a020 * yy                 + a002 * zz
				                 + a110 * xy               + a011 * yz                 + a101 * zx
				                 + a120 * x[0] * yy        + a012 * x[1] * zz          + a201 * x[2] * xx
				                 + a210 * xx   * x[1]      + a021 * yy   * x[2]        + a102 * zz   * x[0]
				                 + a220 * xx   * yy        + a022 * yy   * zz          + a202 * zz   * xx
				                 + a112 * xy   * zz        + a211 * yz   * xx          + a121 * zx   * yy
				                 + a122 * x[0] * yy   * zz + a212 * xx   * x[1] * zz   + a221 * xx   * yy   * x[2];
				return vPeak;
			}
		}
	}

}

#endif//_SHT_XCORR_H_
