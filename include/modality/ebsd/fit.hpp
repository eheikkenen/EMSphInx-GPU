#pragma once

// Fit the pattern center of a scan to a sample of its own patterns.
//
// The best pattern center gives the highest mean correlation between the
// patterns and the master pattern, after refining every orientation. The
// score must not depend on the detector position in any other way:
//  - It is normalized by the variance of both signals inside the detector
//    window. Indexing scores leave out the pattern, so they grow with the
//    solid angle and favor a short detector distance.
//  - All positions that are compared use the same rescaled pattern size.
// Interpolation between pixels still ripples the score over small steps. A
// quadratic through scattered positions averages this out.

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <functional>
#include <numeric>
#include <optional>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

#include "modality/ebsd/idx.hpp"
#include "util/linalg.hpp"

namespace emsphinx::ebsd {

struct FitOptions {
	size_t patterns = 512;//number of patterns to fit, spread evenly over the selected part of the scan
	bool wide = true;//look for a better start first, within about 15% of the detector distance
	std::function<void(double)> progress;//called with the completed fraction, never from a pool worker
	const std::atomic<bool>* stop = nullptr;//set to cancel, which throws SetupCancelled
};

struct PatternCenterFit {
	std::array<double, 3> center;//in the convention of the namelist
	std::array<double, 3> error;//estimated standard error of each value
	std::optional<double> startScore;//unavailable if no fitted pattern matched at the start
	double score;//mean normalized correlation on the paired patterns, or all fitted patterns if none pair
	size_t patterns;//number of patterns that were fit
	size_t compared;//number of patterns common to both scores
	int bandwidth;
};

// A lower mean score can mean that the patterns belong to another phase, and that the fit is wrong.
inline constexpr double poorFit = 0.4;
inline constexpr int minFitBandwidth = 113;

namespace detail {

inline double meanFitScore(const std::vector<double>& scores) {
	return std::accumulate(scores.begin(), scores.end(), 0.0) / scores.size();
}

// The fit remains usable even when there is no before/after comparison.
inline void summarizeFitScores(PatternCenterFit& result, const std::vector<double>& all,
                               const std::vector<double>& paired, const std::vector<double>& start) {
	if(all.empty() || paired.size() != start.size() || paired.size() > all.size())
		throw std::logic_error("inconsistent pattern center score counts");
	result.patterns = all.size();
	result.compared = paired.size();
	result.score = meanFitScore(paired.empty() ? all : paired);
	result.startScore.reset();
	if(!start.empty()) result.startScore = meanFitScore(start);
}

class PatternCenterFitter {
	using Real = double;
	using Point = std::array<Real, 3>;//pattern center relative to the middle of the detector and distance, in detector widths
	using Correlator = sphere::NormalizedCorrelator<Real>;
	struct Match {
		int phase = -1;
		Real score = 0;
		Real eu[3] = {0, 0, 0};
	};

	static constexpr size_t minPatterns = 32;
	static constexpr size_t survey = 48;//patterns used to look for a better start

	const FitOptions& options;
	Real reported = 0;
	const std::string vendor;
	IndexingData<Real> scan;
	const size_t bw, dim;
	ThreadPool pool;

	std::vector<char> raw;
	std::vector<Match> matches;
	std::vector<size_t> used;//patterns that contribute to the fit
	size_t width = 0, height = 0;//size of the rescaled patterns
	std::vector<std::vector<Real>> images;//processed and rescaled patterns

	static Namelist settings(Namelist nml) {
		nml.bw = std::max(nml.bw, minFitBandwidth);
		nml.normed = nml.refine = true;
		nml.batchSize = 0;
		return nml;
	}

	static RunOptions setup(const FitOptions& options) {
		RunOptions run;
		run.stop = options.stop;
		return run;
	}

	void checkStop() const { if(options.stop && options.stop->load()) throw SetupCancelled{}; }
	void report(Real fraction) {
		reported = std::max(reported, fraction); // An extra round must not move progress back.
		if(options.progress) options.progress(reported);
	}

	template<class Work> void parallel(size_t count, Work work) {
		std::atomic<size_t> next{0};
		for(size_t i = 0; i < pool.size(); ++i) {
			pool.schedule([&](size_t id) {
				try {
					for(size_t k; (k = next++) < count;) {
						checkStop();
						work(id, k);
					}
				} catch(...) {
					next = count; // Leave the remaining work.
					throw;
				}
			});
		}
		pool.waitAll();
	}

	template<class Work> void withPixels(Work work) {
		switch(scan.pat->pixelType()) {
			case PatternFile::Bits::U8:  return work(reinterpret_cast<uint8_t*>(raw.data()));
			case PatternFile::Bits::U16: return work(reinterpret_cast<uint16_t*>(raw.data()));
			case PatternFile::Bits::F32: return work(reinterpret_cast<float*>(raw.data()));
			default: throw std::runtime_error("unsupported pattern pixel type");
		}
	}

	Geometry<Real> geometry(const Point& p) const {
		auto g = scan.geom;
		g.cX = p[0] * g.w;
		g.cY = p[1] * g.w;
		g.sDst = p[2] * g.w * g.pX;
		return g;
	}

	// Read patterns from the whole selection. The first ones are spread evenly too.
	void readPatterns() {
		std::vector<size_t> pixels;
		for(size_t i = 0; i < scan.idxMask.size(); ++i) if(scan.idxMask[i]) pixels.push_back(i);
		const size_t bytes = scan.pat->imBytes();
		const size_t count = std::min({options.patterns, pixels.size(), std::max(minPatterns, size_t(2000000000) / bytes)});
		raw.resize(count * bytes);
		matches.resize(count);
		images.resize(count);
		const size_t stride = std::max<size_t>(1, count / survey);
		size_t k = 0;
		for(size_t first = 0; first < stride; ++first) {
			for(size_t i = first; i < count; i += stride, ++k) {
				checkStop();
				scan.pat->read(raw.data() + k * bytes, pixels[(2 * i + 1) * pixels.size() / (2 * count)]);
			}
		}
	}

	// Scale from the camera to the rescaled patterns, the same as for indexing.
	Real imageScale(const Point& p) const { return geometry(p).scaleFactor(dim) * std::sqrt(Real(2)); }

	// Find the orientations of the first patterns with a complete search.
	// The search grid keeps the normalization of the starting position.
	Real search(const Point& p, size_t count, Real scale) {
		const auto g = geometry(p);
		const auto north = g.northPoleQuat();
		const BackProjector<Real> projector(g, dim, scale / g.scaleFactor(dim), north.data());
		const size_t group = 16, ranks = scan.om.size(), pixels = scan.pat->numPix();
		withPixels([&](auto* patterns) {
			for(auto& worker : scan.indexers) worker->prj = projector.clone();
			parallel((count + group - 1) / group, [&](size_t id, size_t chunk) {
				auto& worker = *scan.indexers[id];
				const size_t first = chunk * group, size = std::min(group, count - first);
				const Result<Real> empty{0, 0, -1, {}};
				std::vector<Result<Real>> results(size * ranks, empty);
				bool done = false;
				try {
					done = worker.tryIndexBatch(patterns + first * pixels, size, results.data(), ranks, true);
				} catch(const std::exception&) {
					// Retry individually to isolate a bad pattern.
				}
				for(size_t i = 0; i < size; ++i) {
					auto* row = results.data() + i * ranks;
					if(!done) {
						try {
							worker.indexImage(patterns + (first + i) * pixels, row, ranks, true);
						} catch(const std::exception&) {
							*row = empty;
						}
					}
					Match& match = matches[first + i];
					match = Match{};
					if(row->phase < 0 || !(row->corr > 0)) continue;
					match.phase = row->phase;
					match.score = row->corr;
					Real q[4], detector[4]; // Undo the change to the sample frame.
					xtal::quat::conj(row->qu, q);
					xtal::quat::conj(worker.quNp.data(), detector);
					xtal::quat::mul(detector, q, q);
					xtal::qu2zyz(q, match.eu);
				}
			});
		});
		return std::accumulate(matches.begin(), matches.begin() + count, Real(0),
		                       [](Real sum, const Match& m) { return sum + m.score; }) / count;
	}

	// Leave out the weakest quarter, which holds most of the misindexed patterns.
	void select() {
		used.clear();
		for(size_t i = 0; i < matches.size(); ++i) if(matches[i].phase >= 0) used.push_back(i);
		std::stable_sort(used.begin(), used.end(), [&](size_t a, size_t b) { return matches[a].score > matches[b].score; });
		used.resize(used.size() - used.size() / 4);
		if(used.size() < minPatterns)
			throw std::runtime_error("the pattern center fit needs at least " + std::to_string(minPatterns) + " patterns that can be indexed");
		std::sort(used.begin(), used.end());
	}

	// Process the patterns once for the size they are given when indexing at this position.
	// Keep a similar size unless it must be exact, because each new size needs new transforms.
	void prepare(const Point& p, bool exact) {
		const auto& g = scan.geom;
		const Real scale = imageScale(p);
		const bool keep = !exact && width && std::abs(scale * g.w / width - 1) < 0.03;
		const image::Rescaler<Real> scaler(g.w, g.h, keep ? Real(width) / g.w : scale, fft::flag::Plan::Patient);
		if(scaler.wOut != width || scaler.hOut != height) {
			width = scaler.wOut;
			height = scaler.hOut;
			for(auto& image : images) image.clear();
		}
		withPixels([&](auto* patterns) {
			parallel(used.size(), [&](size_t id, size_t k) {
				auto& image = images[used[k]];
				if(!image.empty()) return;
				const size_t pixels = scan.pat->numPix();
				std::vector<Real> full(std::max(pixels, width * height));
				auto work = scaler.allocateWork();
				scan.indexers[id]->prc->process(patterns + used[k] * pixels, full.data());
				scaler.scale(full.data(), full.data(), work.data(), true);
				image.assign(full.begin(), full.begin() + width * height);
			});
		});
	}

	// Refine the orientations at a position and score each used pattern.
	std::vector<Real> evaluate(const Point& p, bool keep) {
		const auto g = geometry(p).rescale(width, height);
		const auto north = g.northPoleQuat();
		const BackProjector<Real> projector(g, dim, 1 / g.scaleFactor(dim), north.data());
		std::vector<BackProjector<Real>> projectors(pool.size(), projector);

		std::vector<Real> sphere(dim * dim * 2, 0);
		std::vector<std::complex<Real>> window(bw * bw);
		projectors.front().mask(sphere.data());
		scan.indexers.front()->sht.analyze(sphere.data(), window.data(), bw, bw);

		std::vector<Real> scores(used.size());
		parallel(used.size(), [&](size_t id, size_t k) {
			auto& worker = *scan.indexers[id];
			auto image = images[used[k]];
			std::fill(worker.sph.begin(), worker.sph.end(), Real(0));
			projectors[id].unproject(image.data(), worker.sph.data());
			worker.sht.analyze(worker.sph.data(), worker.gln.data(), bw, bw);

			Match match = matches[used[k]];
			auto& correlator = dynamic_cast<Correlator&>(*worker.xc[match.phase]);
			const Real score = correlator.refinePeak(worker.gln.data(), match.eu, window.data());
			// Only detail within the bandwidth takes part in the correlation.
			worker.sht.synthesize(worker.gln.data(), worker.sph.data(), bw, bw);
			scores[k] = score / projectors[id].windowNorm(worker.sph.data());
			if(keep) matches[used[k]] = match;
		});
		return scores;
	}

	//@brief    : find the maximum of a quadratic function by least squares
	//@param x  : positions
	//@param y  : value at each position
	//@param top: location to write the position of the maximum
	//@return   : true/false if the function has/doesn't have a maximum
	static bool maximum(const std::vector<Point>& x, const std::vector<Real>& y, Point& top) {
		constexpr size_t n = 10;
		std::array<Real, n * n> a{};
		std::array<Real, n> b{}, c{};
		for(size_t i = 0; i < x.size(); ++i) {
			const auto [u, v, w] = x[i];
			const Real terms[n] = {1, u, v, w, u * u, v * v, w * w, u * v, u * w, v * w};
			for(size_t j = 0; j < n; ++j) {
				for(size_t k = 0; k < n; ++k) a[j * n + k] += terms[j] * terms[k];
				b[j] += terms[j] * y[i];
			}
		}
		solve::lu(a.data(), c.data(), b.data(), n);
		Real h[9] = {2 * c[4], c[7], c[8], c[7], 2 * c[5], c[9], c[8], c[9], 2 * c[6]};
		const Real minor = h[0] * h[4] - h[1] * h[3];
		const Real det = h[2] * (h[3] * h[7] - h[4] * h[6]) - h[5] * (h[0] * h[7] - h[1] * h[6]) + h[8] * minor;
		if(!(h[0] < 0 && minor > 0 && det < 0)) return false;
		const Real slope[3] = {-c[1], -c[2], -c[3]};
		solve::lu(h, top.data(), slope, 3);
		return true;
	}

	// Points that fill a cube from -1 to 1 evenly
	static Point scatter(size_t i) {
		auto radical = [i](size_t base) {
			Real digit = 1, sum = 0;
			for(size_t k = i; k; k /= base) sum += (digit /= base) * (k % base);
			return 2 * sum - 1;
		};
		return {radical(2), radical(3), radical(5)};
	}

	static Point offset(const Point& p, const Point& unit, const Point& scale) {
		return {p[0] + unit[0] * scale[0], p[1] + unit[1] * scale[1], p[2] + unit[2] * scale[2]};
	}

	// Refit random halves of the patterns at random halves of the positions.
	// The spread between halves equals the standard error of the whole.
	static Point standardError(const std::vector<Point>& x, const std::vector<std::vector<Real>>& scores) {
		std::mt19937 random(7);
		auto half = [&random](size_t size) {
			std::vector<size_t> order(size);
			std::iota(order.begin(), order.end(), size_t(0));
			for(size_t i = 0; i < size / 2; ++i) std::swap(order[i], order[i + random() % (size - i)]);
			order.resize(size / 2);
			return order;
		};
		Point sum{}, squares{};
		size_t fits = 0;
		for(int k = 0; k < 100; ++k) {
			const auto patterns = half(scores.front().size());
			std::vector<Point> places;
			std::vector<Real> values;
			for(size_t i : half(x.size())) {
				places.push_back(x[i]);
				values.push_back(0);
				for(size_t j : patterns) values.back() += scores[i][j] / patterns.size();
			}
			Point top;
			if(!maximum(places, values, top)) continue;
			++fits;
			for(size_t a = 0; a < 3; ++a) {
				sum[a] += top[a];
				squares[a] += top[a] * top[a];
			}
		}
		if(fits < 90) return {1, 1, 1};
		for(size_t a = 0; a < 3; ++a) squares[a] = std::sqrt(std::max(Real(0), squares[a] / fits - sum[a] * sum[a] / (fits * fits)));
		return squares;
	}

	public:
		PatternCenterFitter(const Namelist& nml, const FitOptions& options)
			: options(options), vendor(nml.ven), scan(settings(nml), nullptr, nullptr, setup(options), false),
			  bw(std::max(nml.bw, minFitBandwidth)), dim(bw + (bw % 2 == 0 ? 3 : 2)), pool(scan.threadCount) {}

		PatternCenterFit fit() {
			report(0);
			readPatterns();
			const auto& g = scan.geom;
			const Point start = {g.cX / g.w, g.cY / g.w, g.sDst / (g.w * g.pX)};
			Point center = start;

			// Look for a better start in a wide region around the given one.
			const Point wide = {0.15 * start[2], 0.15 * start[2], 0.18 * start[2]};
			const size_t sample = std::min(survey, matches.size()), places = options.wide ? 150 : 0;
			const Real scale = imageScale(start); // Different sizes would each need new transforms.
			Real best = places ? search(start, sample, scale) : 0;
			for(size_t i = 1; i <= places; ++i) {
				const Point p = offset(start, scatter(i), wide);
				const Real score = search(p, sample, scale);
				if(score > best) {
					best = score;
					center = p;
				}
				report(0.2 * i / places);
			}

			search(start, matches.size(), scale);
			const auto initial = matches;
			if(center != start) search(center, matches.size(), scale);
			select();

			// Climb with quick fits, then repeat the last one with more positions.
			const Real size = 0.015 * center[2] * std::sqrt(Real(113) / bw);
			Point box = {1.5 * size, 1.5 * size, size};
			Point error{};
			size_t next = 1;
			bool last = false, done = false;
			for(int round = 0; !done; ++round) {
				if(round == 15) throw std::runtime_error(
					"the pattern center fit didn't converge. Check the starting pattern center, the sample and camera tilt, and the master pattern");
				if(last) { // Index the patterns again now that the position is known.
					search(center, matches.size(), imageScale(center));
					select();
				}
				prepare(center, last);
				evaluate(center, true);
				std::vector<Point> units(last ? 80 : 30);
				std::vector<std::vector<Real>> scores;
				std::vector<Real> means;
				const Real from = last ? 0.5 : 0.5 - 0.3 / (1 << round), to = last ? 0.99 : 0.5 - 0.15 / (1 << round);
				for(size_t i = 0; i < units.size(); ++i) {
					units[i] = scatter(next++);
					scores.push_back(evaluate(offset(center, units[i], box), false));
					means.push_back(meanFitScore(scores.back()));
					report(from + (to - from) * (i + 1) / units.size());
				}

				Point step;
				const bool peak = maximum(units, means, step);
				if(!peak) step = units[std::max_element(means.begin(), means.end()) - means.begin()];
				Real length = 0;
				for(Real& v : step) {
					v = std::clamp(v, Real(-1), Real(1));
					length = std::max(length, std::abs(v));
				}
				if(last && peak && length < 0.5) {
					error = standardError(units, scores);
					done = *std::max_element(error.begin(), error.end()) < 0.5;
				}
				center = offset(center, step, box);
				// The score changes slowly with x and y, above all far from the detector.
				if(!peak && round > 0) for(int a : {0, 1}) box[a] = std::min(1.4 * box[a], wide[a]);
				if(!(center[2] > 0)) throw std::runtime_error("the pattern center fit didn't find a valid detector distance");
				last = peak && length < 0.35;
			}

			PatternCenterFit result;
			prepare(center, true);
			const auto scores = evaluate(center, true);
			// Compare both positions on the same patterns, the ones that also have a match at the start.
			matches = initial;
			std::vector<size_t> matched;
			std::vector<Real> paired, startScores;
			for(size_t k = 0; k < used.size(); ++k) {
				if(matches[used[k]].phase < 0) continue;
				matched.push_back(used[k]);
				paired.push_back(scores[k]);
			}
			if(!matched.empty()) {
				used.swap(matched);
				prepare(start, true);
				startScores = evaluate(start, true);
			}
			summarizeFitScores(result, scores, paired, startScores);
			result.bandwidth = int(bw);
			result.center = geometry(center).getPatternCenter(vendor);
			const auto moved = geometry(offset(center, error, box)).getPatternCenter(vendor);
			for(size_t i = 0; i < 3; ++i) result.error[i] = std::abs(moved[i] - result.center[i]);
			report(1);
			return result;
		}
};

} // namespace detail

//@brief        : fit the pattern center of a scan to its own patterns
//@param nml    : settings of the scan, with the pattern center to start from
//@param options: number of patterns, progress and cancellation
//@return       : pattern center in the convention of the namelist (nml.ven)
//@note         : only the inputs, detector and indexing settings are used. Use scanDims = {number of patterns, 1}
//                for a file without scan dimensions. Bandwidths below 113 are raised to 113.
//@note         : throws an exception if there is no clear maximum
inline PatternCenterFit fitPatternCenter(const Namelist& nml, const FitOptions& options = {}) {
	return detail::PatternCenterFitter(nml, options).fit();
}

} // namespace emsphinx::ebsd
