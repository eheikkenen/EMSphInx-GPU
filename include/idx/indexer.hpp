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

#ifndef _SPHERE_INDEXER_H_
#define _SPHERE_INDEXER_H_

#include <memory>
#include <type_traits>
#include <vector>
#include <array>
#include <chrono>
#include <limits>

#include "idx/base.hpp"
#include "idx/master.hpp"
#include "idx/pseudosymmetry.hpp"
#include "portability/options.hpp"
#include "sht/square_sht.hpp"
#include "sht/sht_xcorr.hpp"
#include "xtal/quaternion.hpp"


namespace emsphinx {

	//@brief: a single indexing result
	template <typename Real>
	struct Result {
		Real corr ;//maximum cross correlation
		Real iq   ;//image quality metric
		int  phase;//phase of maximum cross correlation
		Real qu[4];//orientation of maximum cross correlation

		//@brief    : comparison operator
		//@param rhs: result to compare against
		//@return   : this < rhs (such that sort is in descending corr)
		bool operator<(const Result& rhs) const {return corr > rhs.corr;}//sort from largest to smallest cross correlation
	};

	//@brief: abstract indexer base class
	template <typename Real>	
	struct Indexer {
		using Clock = std::chrono::steady_clock;

		struct StageStats {
			bool     enabled     = false;
			uint64_t harmCalls   = 0;
			uint64_t corrCalls   = 0;
			uint64_t refineCalls = 0;
			uint64_t batchCalls  = 0;//patterns times phases completed through the GPU pipeline
			uint64_t closeCalls  = 0;//searches that single precision could not settle
			uint64_t repeatCalls = 0;//close calls that needed a complete double precision search
			double   processSec  = 0;
			double   unprojSec   = 0;
			double   shtSec      = 0;
			double   corrSec     = 0;
			double   refineSec   = 0;
		};

		//configuration and phase data
		const size_t                                                    mBw ;//bandwidth to use for indexing
		const size_t                                                    dim ;//side length of square legendre grid for spherical harmonic transformer
		const std::array<Real, 4>                                       quNp;//quaternion to rotate detector such that is centered around the north pole (correction in orientation is then required)
		Real                                                            sum2;//sumsq of the back projected image in sph (integral over the window of sph^2 * dOmega)
		std::vector <std::vector< xtal::Quat<Real> > >                  pSym;//pseudosymmetric rotations to check for each phase (all distinct variants, see pseudosymmetry.hpp)
		std::vector<xtal::PointGroup> pSymGroups;//proper crystal rotations for comparing refined matches
		
		//per-worker scratch buffers
		std::vector<Result<Real>> batchResults;
		std::vector<Real>                                               wrk ;//space to hold processed image
		std::vector<Real>                                               sph ;//space to hold image back projected onto sphere
		std::vector< std::complex<Real> >                               gln ;//space to hold SHT of image begin indexed
		StageStats                                                      stageStats;

		//calculators
		std::unique_ptr< ImageProcessor<Real> >                         prc ;//image processor
		std::unique_ptr< BackProjector <Real> >                         prj ;//back projector
		square::DiscreteSHT<Real>                                       sht ;//spherical harmonic transform calculator
#if defined(EM_USE_F)
		std::unique_ptr<square::DiscreteSHT<float>>                     shtF;//optional float spherical harmonic transformer
		std::vector<float>                                              sphF;//float copy of spherical grid for mixed precision SHT
		std::vector< std::complex<float> >                             glnF;//float harmonic coefficients
#endif
		std::vector< std::unique_ptr< sphere::PhaseCorrelator<Real> > > xc  ;//spherical correlator (for each phase)

		//@brief        : construct an indexer
		//@param bw     : bandwidth
		//@param imPrc  : image processor
		//@param backPrj: back projector
		//@param corr   : cross correlator
		Indexer(const size_t bw, std::unique_ptr< ImageProcessor<Real> > imPrc, std::unique_ptr< BackProjector<Real> > backPrj, const std::vector< std::unique_ptr< sphere::PhaseCorrelator<Real> > >& corrs);

		//@brief   : estimate a reasonable batch size
		//@param bw: bandwidth
		//@param nt: number of worker threads
		//@param np: number of images to index
		//@return  : a reasonable batch size (a number of images that should take on the order of 1s to index
		static size_t BatchEstimate(const size_t bw, const size_t nt, const size_t np);

		//@brief       : index a single image
		//@param    pat: pointer to image to index in row major order
		//@param    n  : number of results to keep (top n), user is responsible for making sure this is reasonable (extra points will be filled with an invalid phase)
		//@param    res: location to write results
		//@param    ref: true/false to use newton's method refinement/triquadratic interpolation
		//@template Pix: pixel type of image (will be cast to Real)
		//@note        : multiple results can be written (currently there is an additional result per psuedosymmetric orientation to check)
		//@note        : phases with pseudosymmetric rotations are always refined
		template <typename Pix>
		void indexImage(Pix* pat, Result<Real>*const res, const size_t n, const bool ref);

		// Two host groups share each phase stream. The GPU only needs the
		// current group's scratch while the CPU refines the preceding one.
		std::array<std::vector<std::complex<Real>>, 2> spectra;
		std::vector<sphere::NormalizedCorrelator<Real>*> batchPhases;
		bool pipelineFailed = false;
		template <typename Pix>
		bool tryIndexBatch(const Pix* images, size_t count, Result<Real>* results, size_t ranks, bool ref);

		//@brief       : refine the orientation of a single image
		//@param    pat: pointer to image to refine in row major order
		//@param    res: location to write result (and read initial phase + orientation)
		//@template Pix: pixel type of image (will be cast to Real)
		template <typename Pix>
		void refineImage(Pix* pat, Result<Real>& res);

		//@brief : get a copy of the stored image processor
		//@return: unique pointer to copy of current processor
		std::unique_ptr<Indexer> clone() const {return std::unique_ptr<Indexer>(new Indexer(mBw, prc->clone(), prj->clone(), xc, this));}

		//@brief : read profiling statistics for this worker-local indexer
		//@return: stage profiling statistics
		const StageStats& getStageStats() const {return stageStats;}

		bool usesMixedSht() const {
#if defined(EM_USE_F)
			return bool(shtF);
#else
			return false;
#endif
		}

		private:
			Indexer(size_t bw, std::unique_ptr<ImageProcessor<Real>> imPrc, std::unique_ptr<BackProjector<Real>> backPrj,
			        const std::vector<std::unique_ptr<sphere::PhaseCorrelator<Real>>>& corrs, const Indexer* source);

		protected:
			// Insert after equal scores so ties keep the input phase order.
			static void insertMatch(Result<Real>* results, size_t n, const Result<Real>& match) {
				auto* pos = std::upper_bound(results, results + n, match);
				if(pos == results + n) return;
				std::move_backward(pos, results + n - 1, results + n);
				*pos = match;
			}

			// Distinct starts can converge on the same peak. Compare crystal-to-sample
			// rotations modulo the crystal's proper rotations, at the angular precision
			// of refinement (about 1% of a grid step). Keep the higher score.
			static void insertVariant(Result<Real>* results, size_t n, const Result<Real>& match,
			                          const xtal::PointGroup& group, Real toleranceDegrees) {
				if(!n || !(match < results[n - 1])) return;
				const auto* ops = reinterpret_cast<const xtal::Quat<Real>*>(group.rotOps<Real>());
				xtal::Quat<Real> candidate, previous;
				xtal::zyz2qu(match.qu, candidate.data());
				for(size_t i = 0; i < n && results[i].phase >= 0; ++i) {
					if(results[i].phase != match.phase) continue;
					xtal::zyz2qu(results[i].qu, previous.data());
					if(detail::nearestTurn(previous.conj() * candidate, ops, group.numRotOps()) > toleranceDegrees) continue;
					if(!(match < results[i])) return;
					n = i + 1; // Replace the duplicate without displacing any lower distinct matches.
					break;
				}
				insertMatch(results, n, match);
			}

			//@brief        : refine the pseudosymmetric orientations of a match and rank them along with it
			//@param results: matches of the pattern so far, best first
			//@param n      : number of matches to keep
			//@param match  : refined match (with ZYZ euler angle stored in qu[0,1,2])
			//@param gln    : spectra of the pattern
			void checkPseudosymmetry(Result<Real>* results, size_t n, const Result<Real>& match, std::complex<Real> const * gln) {
				if(pSym[match.phase].empty()) return;
				xtal::Quat<Real> found;
				xtal::zyz2qu(match.qu, found.data());//rotates from the crystal to the sample
				for(const xtal::Quat<Real>& turn : pSym[match.phase]) {
					Real eu[3];
					const xtal::Quat<Real> start = found * turn;//turn the crystal, then orient it
					xtal::qu2zyz(start.data(), eu);
					Result<Real> r = refine(match.phase, gln, eu);
					r.iq = match.iq;
					insertVariant(results, n, r, pSymGroups[match.phase], Real(0.01) * 180 / mBw);
				}
			}

			void toSampleFrame(Result<Real>* results, size_t n) const {
				for(size_t i = 0; i < n; ++i) {
					auto* q = results[i].qu;
					xtal::zyz2qu(q, q);
					xtal::quat::mul(quNp.data(), q, q);
					for(size_t j = 1; j < 4; ++j) q[j] = -q[j];
				}
			}


			//@brief   : process an image, unproject to the sphere, and compute spherical harmonic coefficients
			//@param im: image to process
			//@return  : image quality
			template <typename Pix>
			Real computeHarmonics(Pix* im);

			//@brief    : index the spherical function currently held in sph
			//@param p  : phase to correlate with
			//@param gln: spectra of image to index
			//@param ref: true/false to use newton's method refinement/triquadratic interpolation
			//@return   : correlation result (with ZYZ euler angle stored in qu[0,1,2])
			Result<Real> correlate(const size_t p, std::complex<Real> const * gln, const bool ref);

			//@brief    : refine the spherical function currently held in sph
			//@param p  : phase to refine with
			//@param gln: spectra of image to refine
			//@param eu : initial ZYZ euler angle to refine from
			//@return   : refinement result (with ZYZ euler angle stored in qu[0,1,2])
			Result<Real> refine(const size_t p, std::complex<Real> const * gln, Real const * const eu);
	};


}

////////////////////////////////////////////////////////////////////////
//                          Implementations                           //
////////////////////////////////////////////////////////////////////////

namespace emsphinx {

	////////////////////////////////////////////////////////////////////////
	//                              Indexer                               //
	////////////////////////////////////////////////////////////////////////

	//@brief        : construct an indexer
	//@param bw     : bandwidth
	//@param imPrc  : image processor
	//@param backPrj: back projector
	//@param corr   : cross correlator
	template <typename Real>
		Indexer<Real>::Indexer(const size_t bw, std::unique_ptr< ImageProcessor<Real> > imPrc, std::unique_ptr< BackProjector<Real> > backPrj, const std::vector< std::unique_ptr< sphere::PhaseCorrelator<Real> > >& corrs) :
			Indexer(bw, std::move(imPrc), std::move(backPrj), corrs, nullptr) {}

	// Copies share read-only transform plans and tables. Each worker owns
	// its FFT scratch buffers, processed patterns and harmonic coefficients.
	template <typename Real>
	Indexer<Real>::Indexer(size_t bw, std::unique_ptr<ImageProcessor<Real>> imPrc, std::unique_ptr<BackProjector<Real>> backPrj,
	                       const std::vector<std::unique_ptr<sphere::PhaseCorrelator<Real>>>& corrs, const Indexer* source) :
			mBw (bw                                       ),//save bandwidth
			dim (mBw + (mBw % 2 == 0 ? 3 : 2)             ),//compute smallest odd dimension for bandwidth
			quNp(backPrj->northPoleQuat()                 ),//get back projection rotation
			wrk (imPrc->numPix()                          ),//allocate space for image processing
			sph (dim * dim * 2                            ),//allocate space for back projection
			gln (mBw  * mBw                               ),//allocate space for SHT of a single pattern
			stageStats(),
			prc (std::move(imPrc)                         ),//copy image processor
			prj (std::move(backPrj)                       ),//copy back projector
			sht (source ? source->sht : square::DiscreteSHT<Real>::Legendre(dim))
	{
		const auto& options = runtimeOptions();
#if defined(EM_USE_F)
		if constexpr(std::is_same_v<Real, double>) {
			if(options.shtPrecision == ShtPrecision::Mixed) {
				using Transform = square::DiscreteSHT<float>;
				shtF = std::make_unique<Transform>(source ? *source->shtF : Transform::Legendre(dim));
				if(!source) shtF->cacheLegendre();
				sphF.resize(sph.size());
				glnF.resize(gln.size());
			}
		}
#endif
		if(!source && !usesMixedSht()) sht.cacheLegendre();
		stageStats.enabled = options.profileStages;
		if(source) {
			pSym = source->pSym;
			pSymGroups = source->pSymGroups;
		} else {
			pSym.resize(corrs.size());
			pSymGroups.resize(corrs.size());
		}
		xc.reserve(corrs.size());
		for(const auto& ptr : corrs) xc.push_back(ptr->clone());
	}

	//@brief   : estimate a reasonable batch size
	//@param bw: bandwidth
	//@param nt: number of worker threads
	//@param np: number of patterns to index
	//@return  : a reasonable batch size (a number of patterns that should take on the order of 1s to index
	template <typename Real>
	size_t Indexer<Real>::BatchEstimate(const size_t bw, const size_t nt, const size_t np) {
		//first compute an estimate assuming a large number of patterns to index compared to the available thread count
		if(np == 0 || bw < 2) return 1;
		const double bw3 = double(bw) * bw * bw;
		const double secondsPerPattern = 1e-8 * bw3 * std::log(bw3);
		constexpr double targetSeconds = 0.6180339887498948482;
		const double scale = runtimeOptions().batchScale;
		const double estimate = (1.0 / secondsPerPattern) * targetSeconds * scale;

		// The namelist stores batch sizes in a signed 32-bit field.
		constexpr auto limit = std::numeric_limits<int32_t>::max();
		size_t batchSize = static_cast<size_t>(std::min(estimate, double(limit)));
		batchSize = std::max<size_t>(batchSize, scale > 1.0 ? 32 : 1);

		// Aim for at least one batch per pair of workers for load balancing.
		const size_t workers = std::max<size_t>(1, nt);
		if(workers > np / workers) return 1;
		const size_t targetBatches = workers * workers;
		const size_t numBatches = 1 + (np - 1) / batchSize;
		if(numBatches < targetBatches) return 1 + (np - 1) / targetBatches;
		return batchSize;
	}

	//@brief       : index a single image
	//@param    pat: pointer to image to index in row major order
	//@param    n  : number of results to keep (top n), user is responsible for making sure this is reasonable (extra points will be filled with an invalid phase)
	//@param    res: location to write results
	//@param    ref: true/false to use newton's method refinement/triquadratic interpolation
	//@template Pix: pixel type of image (will be cast to Real)
	//@note        : multiple results can be written (currently there is an additional result per psuedosymmetric orientation to check)
	template <typename Real>
	template <typename Pix>
	void Indexer<Real>::indexImage(Pix* pat, Result<Real>*const res, const size_t n, const bool ref) {
		std::fill_n(res, n, Result<Real>{0, 0, -1, {}});
		const Real iq = computeHarmonics(pat);//do image processing, back project to sphere, and compute spherical harmonic transform

		//loop over phases
		for(size_t p = 0; p < pSym.size(); p++) {
			//compute cross correlation with phase
			//refine the match if pseudosymmetry is checked, so that all orientations compete on equal terms
			Result<Real> r = correlate(p, gln.data(), ref || !pSym[p].empty());
			r.iq = iq;
			r.phase = (int)p;

			insertMatch(res, n, r);
			checkPseudosymmetry(res, n, r, gln.data());
		}

		toSampleFrame(res, n);
	}

	template <typename Real>
	template <typename Pix>
	bool Indexer<Real>::tryIndexBatch(const Pix* images, size_t count, Result<Real>* results, size_t ranks, bool ref) {
		if(pipelineFailed || xc.empty() || !count) return false;
		// Only single-phase scans can check pseudosymmetry, which adds a result per rotation.
		const auto& pseudosymmetric = pSym.front();
		if(ranks != xc.size() + (xc.size() > 1 ? 1 : pseudosymmetric.size())) return false;
		ref = ref || !pseudosymmetric.empty();
		if(!ref && !accelerator::supportsScalar<Real>) return false;
		// All phases use the same spectra. Choose a width that fits every
		// phase, and fall back as a group if any needs individual indexing.
		size_t width = count;
		batchPhases.clear();
		for(size_t p = 0; p < xc.size(); ++p) {
			auto* phase = dynamic_cast<sphere::NormalizedCorrelator<Real>*>(xc[p].get());
			if(!phase || (p && !pSym[p].empty())) return false;
			width = std::min(width, size_t(phase->batchWidth()));
			if(!width) return false;
			batchPhases.push_back(phase);
		}
		const size_t stride = mBw * mBw;
		for(auto& group : spectra) group.resize(width * stride);
		auto prepare = [&](size_t base, size_t slot) {
			for(size_t j = 0; j < width && base + j < count; ++j) {
				results[(base + j) * ranks].iq = computeHarmonics(images + (base + j) * wrk.size());
				std::copy(gln.begin(), gln.end(), spectra[slot].begin() + j * stride);
			}
		};
		auto finish = [&](size_t base, size_t slot) {
			for(size_t j = 0; j < width && base + j < count; ++j) {
				auto* row = results + (base + j) * ranks;
				const Real iq = row[0].iq;
				for(size_t p = 0; p < batchPhases.size(); ++p) {
					// Entries after p still hold unranked, interpolated angles.
					auto match = row[p];
					match.iq = iq;
					match.phase = int(p);
					if(ref) {
						const auto start = stageStats.enabled ? Clock::now() : Clock::time_point{};
						match.corr = batchPhases[p]->refinePeak(spectra[slot].data() + j * stride, match.qu);
						if(stageStats.enabled) {
							++stageStats.refineCalls;
							stageStats.refineSec += std::chrono::duration<double>(Clock::now() - start).count();
						}
					}
					row[p] = Result<Real>{0, 0, -1, {}};
					insertMatch(row, p + 1, match);
					checkPseudosymmetry(row, ranks, match, spectra[slot].data() + j * stride);
				}
				toSampleFrame(row, ranks);
			}
		};

		size_t slot = 0, last = 0;
		prepare(0, slot);
		for(size_t base = 0; base < count; base += width) {
			const auto start = stageStats.enabled ? Clock::now() : Clock::time_point{};
			size_t pending = 0;
			for(auto* phase : batchPhases) {
				if(!phase->submitBatch(spectra[slot].data(), int(width), ref)) break;
				++pending;
			}
			if(pending != batchPhases.size()) {
				for(size_t p = 0; p < pending; ++p) batchPhases[p]->waitBatch();
				if constexpr(accelerator::supported<Real>) accelerator::reportBatchFallback();
				pipelineFailed = true;
				return false;
			}
			const auto submitted = stageStats.enabled ? Clock::now() : Clock::time_point{};
			try {
				if(base) finish(base - width, 1 - slot);
				if(base + width < count) prepare(base + width, 1 - slot);
			} catch(...) {
				for(auto* phase : batchPhases) phase->waitBatch();
				throw;
			}
			const auto wait = stageStats.enabled ? Clock::now() : Clock::time_point{};
			const size_t valid = std::min(count - base, width);
			for(size_t p = 0; p < batchPhases.size(); ++p) {
				auto* phase = batchPhases[p];
				const auto* peaks = phase->waitBatch();
				if(!peaks) {
					pipelineFailed = true;
					continue; // Drain all streams before reusing either host group.
				}
				for(size_t j = 0; j < valid; ++j) {
					auto& r = results[(base + j) * ranks + p];
					stageStats.closeCalls += peaks[j].candidates != 1;
					stageStats.repeatCalls += peaks[j].candidates > accelerator::peakCandidates;
					r.corr = phase->batchPeak(peaks[j], spectra[slot].data() + j * stride, r.qu);
				}
			}
			if(pipelineFailed) {
				if constexpr(accelerator::supported<Real>) accelerator::reportBatchFallback();
				return false;
			}
			if(stageStats.enabled) {
				stageStats.corrCalls += valid * batchPhases.size();
				stageStats.batchCalls += valid * batchPhases.size();
				stageStats.corrSec += std::chrono::duration<double>((submitted - start) + (Clock::now() - wait)).count();
			}
			last = base;
			slot = 1 - slot;
		}
		finish(last, 1 - slot);
		return true;
	}

	//@brief       : refine the orientation of a single image
	//@param    pat: pointer to image to refine in row major order
	//@param    res: location to write result (and read initial phase + orientation)
	//@template Pix: pixel type of image (will be cast to Real)
	template <typename Real>
	template <typename Pix>
	void Indexer<Real>::refineImage(Pix* pat, Result<Real>& res) {
		//compute spectra of pattern
		const Real iq = computeHarmonics(pat);//do image processing, back project to sphere, and compute spherical harmonic transform

		//unconjugate result
		xtal::Quat<Real> q0;
		xtal::quat::conj(res.qu, q0.data());

		//uncorrect for rotated detector frame
		xtal::Quat<Real> npC;
		xtal::quat::conj(Indexer<Real>::quNp.data(), npC.data());
		xtal::quat::mul (npC.data(), q0.data(), q0.data());

		//convert to euler angles
		Real eu[3];
		xtal::qu2zyz(q0.data(), eu);//convert to euler angles

		//do refinement
		refine(res.phase, gln.data(), eu);
		xtal::zyz2qu(eu, res.qu);

		//re-correct for rotated detector frame
		xtal::quat::mul(Indexer<Real>::quNp.data(), res.qu, res.qu);

		//re-conjugate result
		for(size_t i = 1; i < 4; i++) res.qu[i] = -res.qu[i];
		res.iq = iq;
	}

	//@brief   : process an image, unproject to the sphere, and compute spherical harmonic coefficients
	//@param im: image to process
	//@return  : image quality
	template <typename Real>
	template <typename Pix>
	Real Indexer<Real>::computeHarmonics(Pix* im) {
		Real iq;
		const bool profile = stageStats.enabled;
		const auto t0 = profile ? Clock::now() : Clock::time_point{};
		prc->process(im, wrk.data());
		const auto t1 = profile ? Clock::now() : Clock::time_point{};
		sum2 = prj->unproject(wrk.data(), sph.data(), &iq);
		// A zero-contrast projection contains the window alone. Do not match
		// its shape against the crystal, including in a mixed GPU batch.
		if(sum2 == Real(0)) {
			std::fill(gln.begin(), gln.end(), std::complex<Real>{});
			return Real(0);
		}
		const auto t2 = profile ? Clock::now() : Clock::time_point{};
#if defined(EM_USE_F)
		if(shtF) {
			std::copy(sph.begin(), sph.end(), sphF.begin());
			shtF->analyze(sphF.data(), glnF.data(), mBw, mBw);
			std::copy(glnF.begin(), glnF.end(), gln.begin());
		} else
#endif
		{
			sht.analyze(sph.data(), gln.data(), mBw, mBw);
		}
		if(profile) {
			const auto t3 = Clock::now();
			stageStats.harmCalls++;
			stageStats.processSec += std::chrono::duration<double>(t1 - t0).count();
			stageStats.unprojSec  += std::chrono::duration<double>(t2 - t1).count();
			stageStats.shtSec     += std::chrono::duration<double>(t3 - t2).count();
		}
		return iq;
	}

	//@brief    : index the spherical function currently held in sph
	//@param p  : phase to correlate with
	//@param gln: spectra of image to index
	//@param ref: true/false to use newton's method refinement/triquadratic interpolation
	//@return   : correlation result (with ZYZ euler angle stored in qu[0,1,2])
	template <typename Real>
	Result<Real> Indexer<Real>::correlate(const size_t p, std::complex<Real> const * gln, const bool ref) {
		Result<Real> r;
		if(!stageStats.enabled) {
			r.corr  = xc[p]->correlate(Indexer<Real>::gln.data(), r.qu, ref);
		} else {
			const auto t0 = Clock::now();
			r.corr  = xc[p]->correlate(Indexer<Real>::gln.data(), r.qu, ref);
			const auto t1 = Clock::now();
			stageStats.corrCalls++;
			stageStats.corrSec += std::chrono::duration<double>(t1 - t0).count();
		}
		r.phase = (int)p;
		return r;
	}

	//@brief    : refine the spherical function currently held in sph
	//@param p  : phase to refine with
	//@param gln: spectra of image to refine
	//@param eu : initial ZYZ euler angle to refine from
	//@return   : refinement result (with ZYZ euler angle stored in qu[0,1,2])
	template <typename Real>
	Result<Real> Indexer<Real>::refine(const size_t p, std::complex<Real> const * gln, Real const * const eu) {
		Result<Real> r;
		std::copy(eu, eu+3, r.qu);
		if(!stageStats.enabled) {
			r.corr  = xc[p]->refinePeak(gln, r.qu);
		} else {
			const auto t0 = Clock::now();
			r.corr  = xc[p]->refinePeak(gln, r.qu);
			const auto t1 = Clock::now();
			stageStats.refineCalls++;
			stageStats.refineSec += std::chrono::duration<double>(t1 - t0).count();
		}
		r.phase = (int)p;
		return r;
	}

}

#endif//_SPHERE_INDEXER_H_
