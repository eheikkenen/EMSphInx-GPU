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

////////////////////////////////////////////////////////////////////////
//       test program for classes in include/sht/sht_xcorr.hpp        //
////////////////////////////////////////////////////////////////////////

#include <iostream>
#include "portability/runtime.hpp"

namespace emsphinx {

	namespace sphere {
		//@brief     : test spherical cross correlation
		//@param bw  : bandwidth to test
		//@param mir : should a z mirror plane be used
		//@param nFld: degree of rotational symmtry about z axis
		//@param qu  : optional location to write applied rotation
		//@param qr  : optional location to write registered rotation
		//@return    : angle between applied and registered rotation
		//@note      : only tests unnormalized cross correlation
		template <typename Real> Real testCorr(const size_t bw, const bool mir, const size_t nFld, Real* qu = NULL, Real* qr = NULL);

		//@brief     : test normalized spherical cross correlation
		//@param bw  : bandwidth to test
		//@param mir : should a z mirror plane be used
		//@param nFld: degree of rotational symmtry about z axis
		//@param qu  : optional location to write applied rotation
		//@param qr  : optional location to write registered rotation
		//@return    : angle between applied and registered rotation
		//@note      : tests normalized cross correlation, optionally on a padded grid
		template <typename Real> Real testNCorr(const size_t bw, const bool mir, const size_t nFld, Real* qu = NULL, Real* qr = NULL, size_t side = 0);

		//@brief   : run all spherical cross correlation test for a range of parameters
		//@param os: location to write errors
		//@return  : true / false if the tests pass/fail
		template <typename Real> bool runTests(std::ostream& os);
	}

}


int main() {
	int argc = 0;
	char** argv = nullptr;
	ex_init(argc, argv);
	try {
		bool pass = emsphinx::sphere::runTests<double>(std::cout);
		ex_finalize();
		return pass ? EXIT_SUCCESS : EXIT_FAILURE;
	} catch(std::exception& e) {
		std::cout << "caught: " << e.what() << '\n';
		ex_finalize();
		return EXIT_FAILURE;
	}
}

#include <random>
#include <limits>

#include "sht/wigner.hpp"
#include "sht/square_sht.hpp"
#include "sht/sht_xcorr.hpp"

#include "xtal/rotations.hpp"
#include "xtal/quaternion.hpp"
#include "idx/master.hpp"
#include "idx/indexer.hpp"

namespace emsphinx {

	namespace sphere {

#if defined(EMSPHINX_USE_CUFFT) && defined(EM_USE_D)
		// Feed the masked spherical grid directly to the indexer. Two copies
		// of the same master force a tie for every valid orientation.
		void checkBatchRanking(size_t bw, const NormalizedCorrelator<double>& phase,
		                       const std::vector<double>& grid) {
			struct Input : ImageProcessor<double> {
				size_t size;
				explicit Input(size_t n) : size(n) {}
				size_t numPix() const override { return size; }
				void process(const float* p, double* out) override { std::copy_n(p, size, out); }
				void process(const uint8_t*, double*) override { throw std::logic_error("expected floats"); }
				void process(const uint16_t*, double*) override { throw std::logic_error("expected floats"); }
				std::unique_ptr<ImageProcessor<double>> clone() const override { return std::make_unique<Input>(*this); }
			};
			struct Projection : BackProjector<double> {
				size_t size;
				explicit Projection(size_t n) : size(n) {}
				double unproject(double* p, double* out, double* iq) override {
					std::copy_n(p, size, out);
					*iq = std::inner_product(p, p + size, p, 0.0);
					return 1;
				}
				std::unique_ptr<BackProjector<double>> clone() const override { return std::make_unique<Projection>(*this); }
			};
			std::vector<std::unique_ptr<PhaseCorrelator<double>>> phases;
			phases.push_back(phase.clone());
			phases.push_back(phase.clone());
			Indexer<double> idx(bw, std::make_unique<Input>(grid.size()), std::make_unique<Projection>(grid.size()), phases);
			constexpr size_t count = 5, ranks = 3;
			std::vector<float> patterns;
			for(size_t i = 0; i < count; ++i) for(double v : grid) patterns.push_back(float(v * (i+1)));
			for(bool refine : {false, true}) {
				std::vector<Result<double>> batch(count * ranks, {0, 0, -1, {}});
				if(!idx.tryIndexBatch(patterns.data(), count, batch.data(), ranks, refine))
					throw std::runtime_error("Eligible multiphase batch failed");
				for(size_t i = 0; i < count; ++i) {
					Result<double> expected[ranks];
					idx.indexImage(patterns.data() + i * grid.size(), expected, ranks, refine);
					for(size_t j = 0; j < ranks; ++j) {
						const auto& r = batch[i*ranks + j];
						if(r.phase != (j == 2 ? -1 : int(j)) || r.phase != expected[j].phase ||
						   r.iq != expected[j].iq || !(std::abs(r.corr - expected[j].corr) < 1e-8) ||
						   !std::equal(r.qu, r.qu + 4, expected[j].qu, [](double a, double b) { return std::abs(a-b) < 1e-7; }))
							throw std::runtime_error("Incorrect batched match order or values");
					}
				}
			}
		}
#endif

		//@brief     : generate a random spherical function
		//@param gen : random generator
		//@param dim : side length of spherical grid
		//@param mir : should the function have a mirror plane at the equator
		//@param nFld: order of rotational symmetry about z axis
		//@return    : random spherical function with specified size and symmetry
		template <typename Real>
		emsphinx::MasterPattern<Real> randomSphere(std::mt19937_64& gen, const size_t dim, const bool mir, const size_t nFld) {
			//start with a random north hemisphere
			std::uniform_real_distribution<Real> dist(-1,1);//build a random distribution
			emsphinx::MasterPattern<Real> mp(dim);//create an empty master pattern
			mp.lyt = square::Layout::Legendre;
			for(Real& v : mp.nh) v = dist(gen);//fill

			//apply mirror symmetry if needed
			if(mir) {
				mp.sh = mp.nh;//z mirror
			} else {
				for(Real& v : mp.sh) v = dist(gen);//build random south hemisphere
				mp.matchEquator();//make sure equators are the same
			}

			//apply rotational symmetry if needed
			if(nFld > 1) mp.makeNFold(nFld);

			return mp;
		}

		//@brief     : generate a random rotation
		//@param gen : random generator
		//@return    : random rotation
		template <typename Real>
		xtal::Quat<Real> randomRotation(std::mt19937_64& gen) {
			std::uniform_real_distribution<Real> dist(-1,1);//build a random distribution
			return xtal::Quat<Real>(std::fabs(dist(gen)), dist(gen), dist(gen), dist(gen)).normalize();
		}

		//@brief     : generate the spectra of a random pattern on the sphere and rotate it
		//@param bw  : bandwidth of spectra to generate
		//@param mir : should the spectra correspond to a function with z mirror symmetry
		//@param nFld: order of rotational symmetry about z axis in reference pattern
		//@param flm : location to write spectra of original unrotated (reference) function
		//@param gln : location to write spectra of rotated function
		//@return    : rotation applied to gln as quaternion
		template <typename Real>
		xtal::Quat<Real> randomPair(const size_t bw, const bool mir, const size_t nFld, std::vector< std::complex<Real> >& flm, std::vector< std::complex<Real> >& gln) {
			//build a random generator
			const unsigned int seed = 0;//constant for deterministic behavior or time(NULL) for random
			std::mt19937_64 gen(seed);//64 bit mersenne twister

			//generate a random function with the desired symmetry
			const size_t dim = bw + (bw % 2 == 0 ? 3 : 2);
			emsphinx::MasterPattern<Real> mp = randomSphere<Real>(gen, dim, mir, nFld);

			//compute the SHT of the master pattern
			emsphinx::MasterSpectra<Real> spec(mp, (uint16_t)bw, false);
			flm = std::vector< std::complex<Real> >(spec.data(), spec.data() + bw * bw);

			//exactly enforce rotational symmetry (since the real space implementation is a bit kludgey for # ring pts % nFld != 0)
			if(nFld > 1) {
				for(size_t m = 0; m < bw; m++) {
					if(0 != m % nFld) {
						std::fill(flm.begin() + m * bw, flm.begin() + (m+1) * bw, std::complex<Real>(0));
					}
				}
			}

			//apply a random rotation
			Real eu[3];
			xtal::Quat<Real> qu = randomRotation<Real>(gen);
			xtal::qu2zyz(qu.data(), eu);//convert to zyz euler angles
			gln.resize(flm.size());
			wigner::rotateHarmonics(bw, flm.data(), gln.data(), eu);
			return qu;
		}

		//@brief     : test spherical cross correlation
		//@param bw  : bandwidth to test
		//@param mir : should a z mirror plane be used
		//@param nFld: degree of rotational symmetry about z axis
		//@param qu  : optional location to write applied rotation
		//@param qr  : optional location to write registered rotation
		//@return    : angle between applied and registered rotation
		template <typename Real> Real testCorr(const size_t bw, const bool mir, const size_t nFld, Real* qu, Real* qr) {
			//generate a pair of rotated harmonics
			std::vector< std::complex<Real> > flm, gln;
			xtal::Quat<Real> u = randomPair(bw, mir, nFld, flm, gln);

			//compute the rotation of the peak cross correlation
			Real eu[3], r[4];
			sphere::Correlator<Real> s2(bw);//spherical cross correlation calculator
			Real xc = s2.correlate(flm.data(), gln.data(), mir, nFld, eu, true);
			if(xc != s2.derivatives(flm.data(), gln.data(), eu, nullptr, nullptr, bw, mir, nFld, false))
				throw std::runtime_error("Refined score does not belong to the refined rotation");
			xtal::zyz2qu(eu, r);//convert to a quaternion

			//save rotations if needed
			//these are conjugated to convert from crystal->sample to sample->crystal so that symmetry operators are correct
			if(NULL != qu) xtal::quat::conj(u.data(), qu);
			if(NULL != qr) xtal::quat::conj(r       , qr);

			//compare registered with applied rotations
			const Real dot = std::inner_product(r, r + 4, u.data(), Real(0));
			return 180.0 * std::acos(std::min(dot, Real(1))) / emsphinx::Constants<Real>::pi;
		}

		//@brief     : test spherical cross correlation
		//@param bw  : bandwidth to test
		//@param mir : should a z mirror plane be used
		//@param nFld: degree of rotational symmetry about z axis
		//@param qu  : optional location to write applied rotation
		//@param qr  : optional location to write registered rotation
		//@return    : angle between applied and registered rotation
		template <typename Real> Real testNCorr(const size_t bw, const bool mir, const size_t nFld, Real* qu, Real* qr, size_t side) {
			//build a random generator
			const unsigned int seed = 0;//constant for deterministic behavior or time(NULL) for random
			std::mt19937_64 gen(seed);//64 bit mersenne twister

			//build a reasonable mask (something with minimal symmetry that has points in both hemispheres)
			const size_t dim = bw + (bw % 2 == 0 ? 3 : 2);
			std::vector<Real> mask(dim * dim * 2, 0), norms(dim * dim * 3);

			//get normal directions for each square legendre grid point and build mask limits
			square::legendre::normals(dim, norms.data());
			const Real tMin = (Real) -0.52359877559829887307710723054658L;// -30 degrees
			const Real tMax = (Real)  1.04719755119659774615421446109320L;//  60 degrees
			const Real zMax = (Real)  0.70710678118654752440084436210485L;// maximum negative z (45 degrees)

			//set mask points
			for(size_t j = 0; j < dim; j++) {
				for(size_t i = 0; i < dim; i++) {
					const size_t idx = j * dim + i;
					Real * n = norms.data() + 3 * idx;//get normal for this point (in NH)
					const Real theta = std::atan2(n[1], n[0]);//get angle
					if(theta >= tMin && theta <= tMax) {//inside of wedge
						mask[idx] = Real(1);//set north hemisphere for any lattitude
						if(n[2] < zMax) mask[idx+dim*dim] = Real(1);
					}
				}
			}

			//build a SHT calculator
			square::DiscreteSHT<Real> sht(dim, bw, square::Layout::Legendre);

			//generate a random function and do a round trip to remove frequencies above bandwidth
			std::vector< std::complex<Real> > flm(bw * bw), flm2(bw * bw), gln(bw * bw), mlm(bw * bw);
			emsphinx::MasterPattern<Real> mp = randomSphere<Real>(gen, dim, mir, nFld);
			sht.analyze(mp.nh.data(), mp.sh.data(), flm.data());
			sht.synthesize(flm.data(), mp.nh.data(), mp.sh.data());

			//now compute SHT of function squared
			for(Real& r : mp.nh) r *= r;
			for(Real& r : mp.sh) r *= r;
			sht.analyze(mp.nh.data(), mp.sh.data(), flm2.data());

			//next do the same for the mask
			sht.analyze(mask.data(), mlm.data());
			sht.synthesize(mlm.data(), mask.data());

			//now apply a random rotation to the original function
			Real eu[3];
			xtal::Quat<Real> u = randomRotation<Real>(gen);
			xtal::qu2zyz(u.data(), eu);//convert to zyz euler angles
			wigner::rotateHarmonics(bw, flm.data(), gln.data(), eu);

			//mask the rotated function
			std::vector<Real> work(dim * dim * 2);
			sht.synthesize(gln.data(), work.data());
			std::transform(work.cbegin(), work.cend(), mask.cbegin(), work.begin(), std::multiplies<Real>());
			sht.analyze(work.data(), gln.data());

			//build normalized spherical cross correlation calculator
			sphere::NormalizedCorrelator<Real> s2(bw, flm.data(), flm2.data(), mir, nFld, mlm.data(), side);

			//compute the rotation of the peak normalized cross correlation
			Real r[4];
			Real xc = s2.correlate(gln.data(), eu, true);
			sphere::Correlator<Real> direct(bw);//evaluate the returned rotation independently
			if(xc != direct.derivatives(s2.ncLut->flm.data(), gln.data(), eu, nullptr, nullptr, bw, mir, nFld, false) / s2.ncLut->denominator(direct, eu))
				throw std::runtime_error("Normalized refined score does not belong to the refined rotation");
			// Metal uses FFTW for scalar operations even when batch search is active.
			const bool cpu = runtimeOptions().computeBackend == ComputeBackend::CPU ||
			                 (accelerator::supportsScalar<Real> && runtimeOptions().fftBackend == FFTBackend::FFTW);
			if(cpu && (s2.batchWidth() != 0 || s2.submitBatch(gln.data(), 1)))
				throw std::runtime_error("CPU fallback accepted an accelerated batch");
#if defined(EMSPHINX_USE_CUFFT) && defined(EM_USE_D)
			// Scaling each spectrum by a power of two preserves its rotation
			// and distinguishes the scores of neighboring patterns in memory.
			if(bw == 53) {
				// Timing picks the group size, so only its validity can be checked.
				const int before = s2.batchWidth();
				s2.tuneBatchWidth(nFld % 2 == 0);
				const int tuned = s2.batchWidth();
				if(before ? tuned != 1 && tuned != 2 && tuned != 4 : tuned != 0)
					throw std::runtime_error("Invalid tuned group size");
				if(runtimeOptions().gpuPatterns > 0 && tuned != before)
					throw std::runtime_error("Tuning changed an explicit group size");
			}
			if(const int count = s2.batchWidth()) {
				if(bw == 53 && nFld == 6 && mir) checkBatchRanking(bw, s2, work);
				std::vector<std::complex<Real>> spectra(count * gln.size());
				for(int i = 0; i < count; ++i) {
					std::transform(gln.begin(), gln.end(), spectra.begin() + i * gln.size(),
					               [i](const auto& v) { return v * Real(1 << i); });
				}
				accelerator::Peak doubt{};
				std::vector<accelerator::Peak> rounded;
				for(bool single : {true, false}) {
					if(!s2.submitBatch(spectra.data(), count, single)) throw std::runtime_error("Batch submission failed");
					const auto* peaks = s2.waitBatch();
					if(!peaks) throw std::runtime_error("Batch readback failed");
					doubt = peaks[0];
					// Refinement hides small errors, so compare the correlations themselves.
					if(single) rounded.assign(peaks, peaks + count);
					else for(int i = 0; i < count; ++i) {
						const double limit = 5e-6 * peaks[i].maximum.value;
						if(!(std::abs(rounded[i].maximum.value - peaks[i].maximum.value) <= limit) ||
						   (rounded[i].candidates == 1 && (rounded[i].maximum.key != peaks[i].maximum.key ||
						    !std::equal(peaks[i].neighbors, peaks[i].neighbors + 27, rounded[i].neighbors,
						                [limit](double a, double b) { return std::abs(a - b) <= limit; }))))
							throw std::runtime_error("Single-precision search differs by more than rounding");
					}
					for(int i = 0; i < count; ++i) {
						Real angles[3];
						s2.batchPeak(peaks[i], spectra.data() + i * gln.size(), angles);
						const Real score = s2.refinePeak(spectra.data() + i * gln.size(), angles);
						if(!(std::abs(score / (1 << i) - xc) <= Real(1e-8) * (1 + std::abs(xc))) ||
						   !std::equal(angles, angles + 3, eu, [](Real a, Real b) { return std::abs(a - b) < Real(1e-8); }))
							throw std::runtime_error("Batch refinement disagrees with individual indexing");
					}
				}

				// Pretend that single precision picked the wrong one of two close points,
				// then that too many points were close. Both must restore the true peak.
				Real expected[3], angles[3];
				const int best = doubt.maximum.key;
				const Real peak = s2.interpolatePeak(best, doubt.neighbors, expected);
				doubt.maximum = {best ? best - 1 : best + 1, doubt.maximum.value};
				std::fill(doubt.neighbors, doubt.neighbors + 27, 0.0);
				doubt.keys[0] = doubt.maximum.key;
				doubt.keys[1] = best;
				for(int candidates : {2, accelerator::peakCandidates + 1}) {
					doubt.candidates = candidates;
					const Real settled = s2.batchPeak(doubt, gln.data(), angles);
					if(!(std::abs(settled - peak) <= Real(1e-10) * (1 + std::abs(peak))) ||
					   !std::equal(angles, angles + 3, expected, [](Real a, Real b) { return std::abs(a - b) < Real(1e-8); }))
						throw std::runtime_error("Close call was not settled in double precision");
				}

				// The grid repeats each rotation many times at beta = pi. Those copies
				// always tie, so they must not count as separate close calls.
				const Real pole[3] = {Real(0.3), emsphinx::Constants<Real>::pi, Real(0.1)};
				wigner::rotateHarmonics(bw, flm.data(), spectra.data(), pole);
				for(int i = 1; i < count; ++i) std::copy_n(spectra.begin(), gln.size(), spectra.begin() + i * gln.size());
				if(!s2.submitBatch(spectra.data(), count, true)) throw std::runtime_error("Polar batch submission failed");
				const auto* polar = s2.waitBatch();
				if(!polar || polar[0].candidates < 1 || polar[0].candidates > accelerator::peakCandidates)
					throw std::runtime_error("Repeated polar rotations were treated as close calls");

				// The double path reports one settled candidate even on a blank grid.
				std::fill(spectra.begin(), spectra.end(), std::complex<Real>(0));
				for(bool single : {true, false}) {
					const int blankCount = single && runtimeOptions().gpuSingle ? 0 : 1;
					if(!s2.submitBatch(spectra.data(), count, single)) throw std::runtime_error("Blank batch submission failed");
					const auto* blank = s2.waitBatch();
					if(!blank || blank[0].candidates != blankCount || blank[0].maximum.key != 0 || blank[0].maximum.value != 0 ||
					   s2.batchPeak(blank[0], spectra.data(), angles) != Real(0))
						throw std::runtime_error("Incorrect peak for a blank pattern");
				}
			}
#endif
			xtal::zyz2qu(eu, r);//convert to a quaternion

			//save rotations if needed
			//these are conjugated to convert from crystal->sample to sample->crystal so that symmetry operators are correct
			if(NULL != qu) xtal::quat::conj(u.data(), qu);
			if(NULL != qr) xtal::quat::conj(r       , qr);

			//compare registered with applied rotations
			const Real dot = std::inner_product(r, r + 4, u.data(), Real(0));
			// return 100;
			return 180.0 * std::acos(std::min(dot, Real(1))) / emsphinx::Constants<Real>::pi;
		}

		bool testPolarNeighborhood(std::ostream& os) {
			// Cross both beta boundaries, wrapping alpha and gamma at the same time.
			for(size_t side : {5, 6}) for(size_t k : {size_t(0), side / 2}) {
				const size_t center[] = {k, 0, side - 1};
				for(size_t z = 0; z < 3; ++z) {
					const bool glide = k == 0 ? z == 0 : z == 2;
					const size_t plane = glide ? (k == 0 ? 1 : side - k - 1) : k + z - 1;
					for(size_t y = 0; y < 3; ++y) for(size_t x = 0; x < 3; ++x) {
						const size_t n = ((glide ? side/2 : side) + y - 1) % side;
						const size_t m = ((glide ? side/2 : side) + x - 2) % side;
						if(detail::neighborhoodIndex(center, side, 1, z, y, x) != (plane * side + n) * side + m) {
							os << "Incorrect polar neighborhood on side " << side << '\n';
							return false;
						}
					}
				}
			}
			return true;
		}

		// A single-precision search lists the points it cannot rank. Exact copies
		// of a rotation must settle on the same one regardless of their order, the
		// platform and which of them the search picked. This needs no device.
		bool testSymmetricCopies(std::ostream& os) {
			struct Probe : NormalizedCorrelator<double> {
				using NormalizedCorrelator<double>::NormalizedCorrelator;
				using Correlator<double>::getXC;
			};
			constexpr size_t bw = 16, side = 32, fold = 4;
			std::mt19937_64 gen(11);
			std::uniform_real_distribution<double> dist(-1, 1);
			std::vector<std::complex<double>> flm(bw * bw), flm2(bw * bw), mlm(bw * bw), gln(bw * bw);
			for(size_t m = 0; m < bw; m += fold) for(size_t j = m; j < bw; ++j)
				if((m + j) % 2 == 0) flm[m * bw + j] = dist(gen);//two fold axes normal to z
			flm2[0] = mlm[0] = std::sqrt(4 * emsphinx::Constants<double>::pi);
			flm2[2] = mlm[2] = 0.15;
			Probe phase(bw, flm.data(), flm2.data(), true, fold, mlm.data(), side);
			for(int trial = 0; trial < 8; ++trial) {
				for(size_t m = 0; m < bw; ++m) for(size_t j = m; j < bw; ++j)
					gln[m * bw + j] = std::complex<double>(dist(gen), m ? dist(gen) : 0);
				double reference[3], angles[3], expected[3];
				phase.correlate(gln.data(), reference, false);
				const auto& grid = phase.getXC();
				const auto& scale = phase.ncLut->rDen;
				double best = 0;
				for(size_t i = 0; i < grid.size(); ++i) best = std::max(best, grid[i] * scale[i]);
				std::vector<int> copies;
				for(size_t i = 0; i < grid.size(); ++i)
					if(i % side < side / fold && grid[i] * scale[i] > best * (1 - 1e-12)) copies.push_back(int(i));
				if(copies.size() != 2) {
					os << "Expected two copies of the best rotation, found " << copies.size() << '\n';
					return false;
				}
				size_t center[3];
				detail::extractInds(copies[0], side, center);
				accelerator::Peak peak{};
				for(size_t i = 0; i < 27; ++i) {
					const size_t j = detail::neighborhoodIndex(center, side, 1, i / 9, i / 3 % 3, i % 3);
					peak.neighbors[i] = grid[j] * scale[j];
				}
				peak.candidates = 2;
				phase.interpolatePeak(copies[0], peak.neighbors, expected);
				for(int order = 0; order < 4; ++order) {
					peak.maximum = {copies[order / 2], best};
					peak.keys[0] = copies[order % 2];
					peak.keys[1] = copies[1 - order % 2];
					// Only the samples around the reported peak are available.
					auto input = peak;
					if(order / 2) std::fill_n(input.neighbors, 27, 0.0);
					phase.batchPeak(input, gln.data(), angles);
					if(!std::equal(angles, angles + 3, expected, [](double a, double b) { return std::abs(a - b) < 1e-9; })) {
						os << "Tied rotations did not settle on the first copy\n";
						return false;
					}
				}
			}
			return true;
		}

		// Mixed fourth-degree terms in the interpolation must retain their
		// squared factor. Reflecting any axis must leave the peak score intact.
		template <typename Real>
		bool testInterpolatedScore(std::ostream& os) {
			auto polynomial = [](Real x, Real y, Real z) {
				return Real(3) - x*x - y*y - z*z + Real(0.4)*x - Real(0.5)*y + Real(0.6)*z
				       + x*y*z * (Real(0.1)*x - Real(0.2)*y + Real(0.3)*z);
			};
			Real reference = 0;
			for(int sign : {1, -1}) {
				Real samples[3][3][3], peak[3];
				for(int i = 0; i < 3; ++i) for(int j = 0; j < 3; ++j) for(int k = 0; k < 3; ++k)
					samples[i][j][k] = polynomial(sign * (i-1), j-1, k-1);
				const Real score = detail::interpolateMaxima(samples, peak);
				if(sign == 1) reference = score;
				const Real expected = polynomial(sign * peak[0], peak[1], peak[2]);
				if(!(score > Real(3) && std::abs(score - expected) < Real(1e-12) && std::abs(score - reference) < Real(1e-12))) {
					os << "Incorrect interpolated peak value\n";
					return false;
				}
			}
			return true;
		}

		template <typename Real>
		bool testGridSelection(std::ostream& os) {
			if(correlationSide(113) != 225 || correlationSide(113, 240) != 240) return false;
			for(size_t side : {224u, 65536u}) {
				try {
					(void)correlationSide(113, side);
					os << "Invalid grid size accepted: " << side << '\n';
					return false;
				} catch(const std::invalid_argument&) {}
			}

			// Reuse the same input pointer with different requested rotational
			// symmetries. A packed master must also be keyed by its order stride.
			constexpr size_t bw = 16;
			std::vector<std::complex<Real>> f, g;
			randomPair(bw, false, 1, f, g);
			struct Worker : Correlator<Real> {
				using Correlator<Real>::Correlator;
				void dirtySpectrum() {
					// Simulate a destructive inverse plan, including padded columns.
					std::fill(this->fxc.begin(), this->fxc.end(), std::complex<Real>(1, 2));
				}
			};
			Worker original(bw, 36);
			Worker worker(original);
			Real eu[3];
			worker.correlate(f.data(), g.data(), false, 6, eu, false);
			worker.dirtySpectrum();
			worker.correlate(f.data(), g.data(), false, 1, eu, false);
			original.correlate(f.data(), g.data(), false, 1, eu, false);
			if(worker.getCubeSize() != 36 || worker.getXC().size() != 36*36*19 ||
			   worker.getXC() != original.getXC()) {
				os << "Incorrect padded result after changing the order stride\n";
				return false;
			}
			return true;
		}

		// Check the beta recurrence independently of the Newton solver. The
		// derivative of each gradient component gives one Hessian column.
		template <typename Real>
		bool testCorrelationDerivatives(std::ostream& os) {
			constexpr size_t bw = 15;
			Correlator<Real> cor(bw);
			const Real h = Real(1e-6);
			for(size_t fold : {1u, 2u, 3u, 4u, 6u}) for(bool mirror : {true, false}) {
				std::vector<std::complex<Real>> f, g;
				randomPair(bw, mirror, fold, f, g);
				for(Real beta : {Real(-2.4), Real(-0.8), Real(0.02), Real(1.1), Real(3.12)}) {
					Real eu[3] = {Real(0.21), beta, Real(-0.36)};
					Real jac[3], hes[9], minus[3], plus[3], tmp[9];
					const Real score = cor.derivatives(f.data(), g.data(), eu, jac, hes, bw, mirror, fold);
					const auto pair = cor.windowSums(f.data(), g.data(), g.data(), eu, mirror, fold);
					const Real a = cor.derivatives(f.data(), g.data(), eu, nullptr, nullptr, bw, mirror, fold, false);
					const Real b = cor.derivatives(g.data(), g.data(), eu, nullptr, nullptr, bw, mirror, fold, false);
					auto close = [](Real x, Real y) { return std::abs(x-y) <= Real(1e-6) * (1 + std::abs(x)); };
					if(!close(score, a) || !close(pair[0], a) || !close(pair[1], b)) {
						os << "Paired score mismatch for fold " << fold << '\n';
						return false;
					}
					for(int axis = 0; axis < 3; ++axis) {
						const Real center = eu[axis];
						eu[axis] = center - h;
						const Real low = cor.derivatives(f.data(), g.data(), eu, minus, tmp, bw, mirror, fold);
						eu[axis] = center + h;
						const Real high = cor.derivatives(f.data(), g.data(), eu, plus, tmp, bw, mirror, fold);
						eu[axis] = center;
						bool ok = close(jac[axis], (high - low) / (2*h));
						for(int k = 0; k < 3; ++k) ok &= close(hes[3*k+axis], (plus[k] - minus[k]) / (2*h));
						if(!ok) {
							os << "Derivative mismatch for axis " << axis << ", beta " << beta << ", fold " << fold << ", mirror " << mirror << '\n';
							return false;
						}
					}
				}
			}
			return true;
		}

		// Newton's method converges to any stationary point. Refinement should only
		// climb, in steps of at most one grid cell in each direction.
		template <typename Real>
		bool testRefinementSteps(std::ostream& os) {
			// Steps lead uphill from any kind of point.
			const Real curvature[4][3] = {{-300, -200, -100}, {300, 200, 100}, {-300, 200, -100}, {-300, -200, 100}};
			for(const auto& d : curvature) {
				const Real hes[9] = {d[0], 0, 0, 0, d[1], 0, 0, 0, d[2]}, jac[3] = {3, -2, 1};
				Real step[3];
				const Real limit = Real(0.03);
				const auto kind = detail::newtonStep(hes, jac, limit, step);
				if(kind == detail::StepKind::Failed) {
					os << "No refinement step for curvature " << d[0] << ' ' << d[1] << ' ' << d[2] << '\n';
					return false;
				}
				const Real climb = std::inner_product(step, step + 3, jac, Real(0));
				const Real angle = std::sqrt(std::inner_product(step, step + 3, step, Real(0)));
				if(!(climb > 0) || !(angle <= limit)) {
					os << "Refinement step for curvature " << d[0] << ' ' << d[1] << ' ' << d[2] << " climbs " << climb << " over " << angle << " radians\n";
					return false;
				}
			}

			// The same tiny gradient is evidence of convergence only at a maximum.
			// A positive curvature direction forces damping even when the step is short.
			for(const Real curvature : {Real(-1), Real(1)}) {
				const Real hes[9] = {-1, 0, 0, 0, -1, 0, 0, 0, curvature};
				const Real jac[3] = {0, 0, Real(1e-6)};
				Real step[3];
				const auto kind = detail::newtonStep(hes, jac, Real(0.03), step);
				const auto expected = curvature < 0 ? detail::StepKind::Newton : detail::StepKind::Damped;
				if(kind != expected || !(step[2] > 0 && step[2] < Real(1e-4))) {
					os << "Short refinement step misclassified for curvature " << curvature << '\n';
					return false;
				}
			}

			const size_t bw = 53;
			std::vector<std::complex<Real>> flm, gln;
			const xtal::Quat<Real> applied = randomPair<Real>(bw, false, 1, flm, gln);
			sphere::Correlator<Real> s2(bw);
			const Real pi = emsphinx::Constants<Real>::pi;
			const Real tol = std::sqrt(std::numeric_limits<Real>::epsilon());
			auto score = [&](const Real* eu) {
				return s2.derivatives(flm.data(), gln.data(), eu, nullptr, nullptr, bw, false, 1, false);
			};

			// Nearly cancelling zonal terms make the small loss from moving off an
			// exact polar maximum larger than the relative rounding allowance.
			{
				std::vector<std::complex<Real>> f(bw * bw), g(bw * bw);
				f[1] = f[bw - 1] = g[bw - 1] = Real(1);
				g[1] = Real(1e-5) - Real(1);
				Real eu[3] = {};
				const Real before = s2.derivatives(f.data(), g.data(), eu, nullptr, nullptr, bw, false, 1, false);
				const Real after = s2.refinePeak(f.data(), g.data(), false, 1, eu);
				if(!(after >= before - tol * std::fabs(before))) {
					os << "Refinement lowered the correlation at an exact pole\n";
					return false;
				}
			}

			// Derivatives with respect to a small rotation, checked against differences.
			auto close = [](Real a, Real b, Real scale, Real rel) {return std::fabs(a - b) <= scale * rel;};
			for(const Real beta : {Real(1.1), Real(-0.4), Real(2.9), Real(-3.1), Real(0.02)}) {
				const Real eu[3] = {Real(0.7), beta, Real(-1.9)}, h = Real(1e-4);
				Real jac[3], hes[9];
				s2.derivatives(flm.data(), gln.data(), eu, jac, hes, bw, false, 1);
				detail::rotationDerivatives(beta, jac, hes);
				auto shifted = [&](int i, Real a, int j, Real b) {
					Real rot[3] = {0, 0, 0}, moved[3] = {eu[0], eu[1], eu[2]};
					rot[i] += a;
					rot[j] += b;
					detail::rotateEuler(rot, moved);
					return score(moved);
				};
				const Real center = score(eu);
				const Real scale = std::max({std::fabs(hes[0]), std::fabs(hes[4]), std::fabs(hes[8])});
				for(int i = 0; i < 3; ++i) for(int j = i; j < 3; ++j) {
					const Real slope = (shifted(i, h, i, 0) - shifted(i, -h, i, 0)) / (h * 2);
					const Real bend = i == j ? (shifted(i, h, i, 0) + shifted(i, -h, i, 0) - center * 2) / (h * h)
					                         : (shifted(i, h, j, h) + shifted(i, -h, j, -h) - shifted(i, h, j, -h) - shifted(i, -h, j, h)) / (h * h * 4);
					if(!close(jac[i], slope, scale, Real(1e-5)) || !close(hes[i * 3 + j], bend, scale, Real(1e-4)) || hes[i * 3 + j] != hes[j * 3 + i]) {
						os << "Rotation derivatives " << i << ' ' << j << " at beta " << beta << " are " << jac[i] << ' ' << hes[i * 3 + j]
						   << " instead of " << slope << ' ' << bend << '\n';
						return false;
					}
				}
			}

			// Random starts land near maxima, minima and saddles alike. Include the
			// degeneracies, where alpha and gamma turn about the same axis.
			std::mt19937_64 gen(0);
			std::uniform_real_distribution<Real> dist(0, 1);
			size_t moved = 0;
			for(int i = 0; i < 4000; ++i) {
				const Real tiny = dist(gen) * Real(0.05);
				const Real betas[4] = {dist(gen) * pi, i % 8 < 4 ? Real(0) : pi, tiny, pi - tiny};
				const Real start[3] = {dist(gen) * pi * 2, betas[i % 4], dist(gen) * pi * 2};
				Real eu[3] = {start[0], start[1], start[2]};
				const Real before = score(start);
				const Real after = s2.refinePeak(flm.data(), gln.data(), false, 1, eu);
				if(!(after >= before - tol * std::fabs(before)) || after != score(eu)) {
					os << "Refinement lowered the correlation from " << before << " to " << after << " starting at beta " << start[1] << '\n';
					return false;
				}
				if(std::equal(eu, eu + 3, start)) continue;
				++moved;
				const Real away = Real(0.003);
				for(int j = 0; j < 6; ++j) {
					Real rot[3] = {0, 0, 0}, nearby[3] = {eu[0], eu[1], eu[2]};
					rot[j / 2] = j % 2 ? away : -away;
					detail::rotateEuler(rot, nearby);
					if(!(score(nearby) < after)) {
						os << "Refinement stopped at a point that is not a maximum starting at beta " << start[1] << '\n';
						return false;
					}
				}
			}
			if(moved < 3200) {//starts between maxima need shorter steps, not to be given up
				os << "Refinement only moved " << moved << " of 4000 random starts\n";
				return false;
			}

			// Only alpha + gamma matters at beta = 0, and alpha - gamma at beta = pi.
			// Every way to write one rotation has to lead to the same result.
			for(const Real beta : {Real(0), pi, -pi, Real(1e-7), pi - Real(1e-5)}) {
				const Real turn = std::cos(beta) > 0 ? -1 : 1;
				Real reference[4], best = 0;
				for(int i = 0; i < 12; ++i) {
					Real eu[3] = {Real(0.3) + i * Real(0.5), beta, Real(1.2) + turn * i * Real(0.5)}, qu[4];
					const Real s = s2.refinePeak(flm.data(), gln.data(), false, 1, eu);
					xtal::zyz2qu(eu, qu);
					if(!i) {
						std::copy(qu, qu + 4, reference);
						best = s;
					}
					const Real dot = std::fabs(std::inner_product(qu, qu + 4, reference, Real(0)));
					const Real angle = std::acos(std::min(dot, Real(1))) * 360 / pi;
					if(angle > Real(0.001) || std::fabs(s - best) > std::fabs(best) * Real(1e-6)) {
						os << "Copy " << i << " of a rotation at beta " << beta << " refined " << angle << " degrees away with score " << s << " instead of " << best << '\n';
						return false;
					}
				}
			}

			// Low degrees give a broad peak, so a Newton step from nearby covers most
			// of the distance to it. A loose tolerance stops after the first step.
			for(size_t m = 0; m < bw; ++m)
				for(size_t l = 4; l < bw; ++l) flm[m * bw + l] = gln[m * bw + l] = 0;
			Real peak[3];
			xtal::qu2zyz(applied.data(), peak);
			const Real cell = pi * 2 / s2.getCubeSize();
			for(const Real cells : {Real(0.5), Real(1.5), Real(3), Real(5)}) {
				const Real start[3] = {peak[0] + cell * cells, peak[1], peak[2]};
				Real eu[3] = {start[0], start[1], start[2]};
				s2.refinePeak(flm.data(), gln.data(), false, 1, eu, Real(1000));
				xtal::Quat<Real> from, to;
				xtal::zyz2qu(start, from.data());
				xtal::zyz2qu(eu, to.data());
				const Real dot = std::fabs(std::inner_product(from.data(), from.data() + 4, to.data(), Real(0)));
				const Real first = std::acos(std::min(dot, Real(1))) * 2 / cell;
				if(!(first > Real(0.1)) || first > std::sqrt(Real(3)) * Real(1.001)) {
					os << "First refinement step from " << cells << " grid cells away spans " << first << " cells\n";
					return false;
				}

				std::copy(start, start + 3, eu);
				s2.refinePeak(flm.data(), gln.data(), false, 1, eu);
				Real error = 0;
				for(int j = 0; j < 3; ++j) error = std::max(error, std::fabs(eu[j] - peak[j]));
				if(error > cell * Real(0.01)) {
					os << "Refinement from " << cells << " grid cells away is off by " << error / cell << " cells\n";
					return false;
				}
			}
			return true;
		}

		// The default refinement kernel runs the Wigner recursion alongside the
		// sums. Compare it with the original table kernel, including rotations
		// near the beta = 0 and pi degeneracies and both chain types.
		template <typename Real>
		bool testRefinementKernels(std::ostream& os) {
			const Real pi = emsphinx::Constants<Real>::pi;
			const Real tol = std::numeric_limits<Real>::epsilon() * Real(1e5);
			for(size_t bw : {9u, 16u, 41u}) {
				Correlator<Real> table(bw), lanes(bw);
				table.setTableRefine(true);
				lanes.setTableRefine(false);
				for(size_t fold : {1u, 2u, 3u, 4u, 6u}) for(bool mirror : {true, false}) {
					std::vector<std::complex<Real>> f, g, f2;
					randomPair(bw, mirror, fold, f, g);
					f2.resize(f.size());
					std::transform(f.begin(), f.end(), f2.begin(), [](const std::complex<Real>& v) {return v * v * Real(0.5);});
					for(Real beta : {-pi, Real(-2.4), Real(-0.8), Real(-1e-3), Real(0.02), pi / 2, Real(1.1), Real(3.12), pi - Real(1e-3)}) {
						const Real eu[3] = {Real(0.21), beta, Real(-0.36)};
						Real ja[3], ha[9], jb[3], hb[9];
						const Real sa = table.derivatives(f.data(), g.data(), eu, ja, ha, bw, mirror, fold);
						const Real sb = lanes.derivatives(f.data(), g.data(), eu, jb, hb, bw, mirror, fold);
						const auto wa = table.windowSums(f.data(), f2.data(), g.data(), eu, mirror, fold);
						const auto wb = lanes.windowSums(f.data(), f2.data(), g.data(), eu, mirror, fold);
						const Real va = table.derivatives(f.data(), g.data(), eu, nullptr, nullptr, bw, mirror, fold, false);
						const Real vb = lanes.derivatives(f.data(), g.data(), eu, nullptr, nullptr, bw, mirror, fold, false);
						// Each group shares a scale so near-zero entries are judged against their neighbors.
						// Beta derivatives carry factors of csc(beta) and csc(beta)^2, which amplify rounding
						// differences near the degeneracies at 0 and pi.
						const Real sinB = std::abs(std::sin(beta));
						const Real cond = Real(1) + Real(1) / (sinB * sinB);
						auto close = [](const Real* a, const Real* b, size_t n, Real tol) {
							Real scale = 1, diff = 0;
							for(size_t i = 0; i < n; ++i) {
								if(!std::isfinite(a[i]) || !std::isfinite(b[i])) {
									if(a[i] == b[i] || (std::isnan(a[i]) && std::isnan(b[i]))) continue;
									return false;
								}
								scale = std::max(scale, std::abs(a[i]));
								diff = std::max(diff, std::abs(a[i] - b[i]));
							}
							return diff <= tol * scale;
						};
						if(!close(&sa, &sb, 1, tol) || !close(ja, jb, 3, tol * cond) || !close(ha, hb, 9, tol * cond) ||
						   !close(wa.data(), wb.data(), 2, tol) || !close(&va, &vb, 1, tol)) {
							os << "Refinement kernels differ for bw " << bw << ", fold " << fold << ", mirror " << mirror << ", beta " << beta << '\n';
							os.precision(17);
							os << "score " << sa << ' ' << sb << "\njac";
							for(int i = 0; i < 3; ++i) os << ' ' << ja[i] << '/' << jb[i];
							os << "\nhes";
							for(int i = 0; i < 9; ++i) os << ' ' << ha[i] << '/' << hb[i];
							os << "\nwindow " << wa[0] << '/' << wb[0] << ' ' << wa[1] << '/' << wb[1] << "\nvalue " << va << '/' << vb << '\n';
							return false;
						}
					}
				}
			}
			return true;
		}

		//@brief   : run all spherical cross correlation test for a range of parameters
		//@param os: location to write errors
		//@return  : true / false if the tests pass/fail
		template <typename Real> bool runTests(std::ostream& os) {
			if(!testPolarNeighborhood(os) || !testSymmetricCopies(os) || !testInterpolatedScore<Real>(os) ||
			   !testGridSelection<Real>(os) || !testCorrelationDerivatives<Real>(os) ||
			   !testRefinementKernels<Real>(os) || !testRefinementSteps<Real>(os)) return false;
			//build tolerance and sizes
			Real eps = std::cbrt(std::numeric_limits<float>::epsilon());//this is ~6e-6 degrees for double and 0.005 degrees for float
			const std::vector<size_t> sizes = {
				53, 68, 88, 113, 123, 158,            //some fast sizes
				54, 55, 56, 57 , 58 , 59 , 60, 62, 64,//some sizes that need to be 0 padded for speed
			};

			//now loop over sizes doing testing
			xtal::Quat<Real> qu, qr;
			os << "testing symmetry free cross correlation" << std::endl;
			for(const size_t& i : sizes) {
				os << '\t' << i << '\n';
				const Real delta = testCorr<Real>(i, false, 1, qu.data(), qr.data());
				if(delta > eps) {
					os << "registered rotation is " << delta << " degrees away from applied\n";
					os << "\tbandwidth : " << i << '\n';
					os << "\tapplied   : " << qu << '\n';
					os << "\tregistered: " << qr << '\n';
					return false;
				}
			}

			//now loop over sizes doing normalized testing
			Real epsN = eps * 10;//allow additional error introduced by the masking
			os << "testing symmetry free normalized cross correlation" << std::endl;
			for(const size_t& i : sizes) {
				os << '\t' << i << '\n';
				const Real delta = testNCorr<Real>(i, false, 1, qu.data(), qr.data());
				if(delta > epsN) {
					os << "registered rotation is " << delta << " degrees away from applied\n";
					os << "\tbandwidth : " << i << '\n';
					os << "\tapplied   : " << qu << '\n';
					os << "\tregistered: " << qr << '\n';
					os << epsN << '\n';
					return false;
				}
			}

			// The 73 nonnegative frequencies exceed both the bandwidth and the
			// 64-column input pitch. This also tests a warp entirely in padding.
			if(!(testNCorr<Real>(53, false, 1, qu.data(), qr.data(), 144) <= epsN)) {
				os << "Normalized correlation failed on the padded 144 grid\n";
				return false;
			}

			//build combination of expected z mirror and nFold from basic crystallographic point groups
			std::vector<xtal::PointGroup> pgs = {
				//                          mir nFld
				xtal::PointGroup("112"  ),// F   2
				xtal::PointGroup("11m"  ),// T   1
				xtal::PointGroup("112/m"),// T   2
				xtal::PointGroup("3"    ),// F   3
				xtal::PointGroup("4"    ),// F   4
				xtal::PointGroup("4/m"  ),// T   4
				xtal::PointGroup("6"    ),// F   6
				xtal::PointGroup("6/m"  ),// T   6
			};

			//loosen tolerance some to accommodate symmetry
			eps = std::sqrt(eps) * 5;//this is ~0.012 and 0.35 degrees for double and float respectively

			//test each for a range of bandwidths
			for(const xtal::PointGroup& pg : pgs) {//loop over point groups
				os << "testing cross correlation for point group " << pg.name() << std::endl;
				for(size_t i = 53; i < 64; i++) {//smaller sample of faster sizes since there are a lot of tests in this loop
					Real delta = testCorr<Real>(i, pg.zMirror(), pg.zRot(), qu.data(), qr.data());//no symmetry accounted for
					if(delta > eps) {//make sure we don't have a symmetry operator
						xtal::Quat<Real> qw;
						pg.disoQu(qu.data(), qr.data(), qw.data());
						const Real deltaSym = 180.0 * std::acos(std::min(qw.w, Real(1))) / emsphinx::Constants<Real>::pi;
						delta = std::min(delta, deltaSym);
					}

					if(delta > eps) {
						os << "Registered rotation is " << delta << " degrees away from applied\n";
						os << "\tbandwidth  : " << i << '\n';
						os << "\tapplied    : " << qu << '\n';
						os << "\tregistered : " << qr << '\n';
						os << "\tpoint group: " << pg.name() << '\n';
						return false;
					}
				}
			}

			//normalized test each for a range of bandwidths
			for(const xtal::PointGroup& pg : pgs) {//loop over point groups
				os << "testing normalized cross correlation for point group " << pg.name() << std::endl;
				for(size_t i = 53; i < 66; i++) {//smaller sample of faster sizes, on both sides of a multiple of 32
					Real delta = testNCorr<Real>(i, pg.zMirror(), pg.zRot(), qu.data(), qr.data());//no symmetry accounted for
					if(delta > eps) {//make sure we don't have a symmetry operator
						xtal::Quat<Real> qw;
						pg.disoQu(qu.data(), qr.data(), qw.data());
						const Real deltaSym = 180.0 * std::acos(std::min(qw.w, Real(1))) / emsphinx::Constants<Real>::pi;
						delta = std::min(delta, deltaSym);
					}

					if(delta > eps) {
						os << "Registered rotation is " << delta << " degrees away from applied\n";
						os << "\tbandwidth  : " << i << '\n';
						os << "\tapplied    : " << qu << '\n';
						os << "\tregistered : " << qr << '\n';
						os << "\tpoint group: " << pg.name() << '\n';
						return false;
					}
				}
			}

			//if we made it this far everything passed
			return true;
		}
	}

}
