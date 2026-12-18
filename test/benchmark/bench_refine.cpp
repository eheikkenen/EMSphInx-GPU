// Time the CPU kernels used by Newton refinement at a realistic bandwidth.
// Usage: BenchRefine [bandwidth=113] [fold=6] [mirror=1] [calls=400]
// Runs the original table kernel and the default kernel on identical inputs,
// prints microseconds per call and the largest relative difference.

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>

#include "sht/sht_xcorr.hpp"

using namespace emsphinx;

namespace {
	using Clock = std::chrono::steady_clock;

	// Random real-function spectra. Only orders that are multiples of
	// the fold are nonzero in the master, and a mirror keeps even l+m.
	void randomSpectra(size_t bw, bool mirror, size_t fold, std::mt19937_64& gen,
	                   std::vector<std::complex<double>>& f, std::vector<std::complex<double>>& g) {
		std::normal_distribution<double> dist;
		f.assign(bw * bw, 0);
		g.assign(bw * bw, 0);
		for(size_t m = 0; m < bw; ++m) {
			for(size_t l = m; l < bw; ++l) {
				const double decay = 1.0 / (1.0 + l);
				g[m * bw + l] = {dist(gen) * decay, m ? dist(gen) * decay : 0};
				if(m % fold || (mirror && (l + m) % 2)) continue;
				f[m * bw + l] = {dist(gen) * decay, m ? dist(gen) * decay : 0};
			}
		}
	}

	struct Outputs {
		std::vector<std::array<double, 13>> der;//score, jacobian, hessian
		std::vector<std::array<double, 2>> win;
		std::vector<double> score;
		double derUs = 0, winUs = 0, scoreUs = 0;
	};

	Outputs run(sphere::Correlator<double>& cor, bool table, size_t bw, size_t fold, bool mirror, size_t calls,
	            const std::vector<std::complex<double>>& f, const std::vector<std::complex<double>>& f2,
	            const std::vector<std::complex<double>>& g, const std::vector<double>& eus) {
		cor.setTableRefine(table);
		Outputs out;
		out.der.resize(calls);
		out.win.resize(calls);
		out.score.resize(calls);
		auto start = Clock::now();
		for(size_t i = 0; i < calls; ++i) {
			double jac[3], hes[9];
			auto& r = out.der[i];
			r[0] = cor.derivatives(f.data(), g.data(), eus.data() + 3 * i, jac, hes, bw, mirror, fold);
			std::copy(jac, jac + 3, r.begin() + 1);
			std::copy(hes, hes + 9, r.begin() + 4);
		}
		out.derUs = std::chrono::duration<double, std::micro>(Clock::now() - start).count() / calls;
		start = Clock::now();
		for(size_t i = 0; i < calls; ++i) out.win[i] = cor.windowSums(f.data(), f2.data(), g.data(), eus.data() + 3 * i, mirror, fold);
		out.winUs = std::chrono::duration<double, std::micro>(Clock::now() - start).count() / calls;
		start = Clock::now();
		for(size_t i = 0; i < calls; ++i) out.score[i] = cor.derivatives(f.data(), g.data(), eus.data() + 3 * i, nullptr, nullptr, bw, mirror, fold, false);
		out.scoreUs = std::chrono::duration<double, std::micro>(Clock::now() - start).count() / calls;
		return out;
	}
}

int main(int argc, char** argv) {
	const size_t bw    = argc > 1 ? std::strtoul(argv[1], nullptr, 10) : 113;
	const size_t fold  = argc > 2 ? std::strtoul(argv[2], nullptr, 10) : 6;
	const bool  mirror = argc > 3 ? std::atoi(argv[3]) != 0 : true;
	const size_t calls = argc > 4 ? std::strtoul(argv[4], nullptr, 10) : 400;

	if(!bw || !fold || !calls) {
		std::fprintf(stderr, "Bandwidth, fold and calls must be positive.\n");
		return 2;
	}
	std::mt19937_64 gen(1234);
	std::vector<std::complex<double>> f, f2, g;
	randomSpectra(bw, mirror, fold, gen, f, g);
	randomSpectra(bw, mirror, fold, gen, f2, g);
	std::uniform_real_distribution<double> angle(-3.1, 3.1);
	std::vector<double> eus(calls * 3);
	for(double& e : eus) e = angle(gen);

	sphere::Correlator<double> cor(bw);
	std::printf("CPU kernel %s\n", sphere::detail::refineName());
	const Outputs ref = run(cor, true , bw, fold, mirror, calls, f, f2, g, eus);
	const Outputs opt = run(cor, false, bw, fold, mirror, calls, f, f2, g, eus);

	// Differences relative to the size of each quantity over all calls.
	auto relMax = [&](auto get, size_t count) {
		double scale = 0, diff = 0;
		for(size_t i = 0; i < calls; ++i) for(size_t k = 0; k < count; ++k) scale = std::max(scale, std::fabs(get(ref, i, k)));
		for(size_t i = 0; i < calls; ++i) for(size_t k = 0; k < count; ++k) diff = std::max(diff, std::fabs(get(ref, i, k) - get(opt, i, k)));
		return scale > 0 ? diff / scale : diff;
	};
	double derDiff = 0;
	for(size_t k = 0; k < 13; ++k) derDiff = std::max(derDiff, relMax([k](const Outputs& o, size_t i, size_t) {return o.der[i][k];}, 1));
	const double winDiff = relMax([](const Outputs& o, size_t i, size_t k) {return o.win[i][k];}, 2);
	const double scoreDiff = relMax([](const Outputs& o, size_t i, size_t) {return o.score[i];}, 1);

	std::printf("bw %zu fold %zu mirror %d calls %zu\n", bw, fold, int(mirror), calls);
	std::printf("%-12s %10s %10s %8s %12s\n", "kernel", "table us", "lanes us", "speedup", "max rel diff");
	std::printf("%-12s %10.2f %10.2f %8.2f %12.3e\n", "derivatives", ref.derUs, opt.derUs, ref.derUs / opt.derUs, derDiff);
	std::printf("%-12s %10.2f %10.2f %8.2f %12.3e\n", "windowSums", ref.winUs, opt.winUs, ref.winUs / opt.winUs, winDiff);
	std::printf("%-12s %10.2f %10.2f %8.2f %12.3e\n", "score", ref.scoreUs, opt.scoreUs, ref.scoreUs / opt.scoreUs, scoreDiff);
	return derDiff < 1e-10 && winDiff < 1e-10 && scoreDiff < 1e-10 ? 0 : 1;
}
