// Fit the pattern center of simulated patterns, starting from a wrong one.
#include "portability/runtime.hpp"
#include "modality/ebsd/fit.hpp"

#include <complex>
#include <fstream>
#include <iostream>
#include <random>

using emsphinx::MasterSpectra;
using emsphinx::ebsd::FitOptions;
using emsphinx::ebsd::Geometry;
using emsphinx::ebsd::Namelist;
using emsphinx::ebsd::SetupCancelled;
using emsphinx::ebsd::fitPatternCenter;

namespace {

void require(bool condition, const std::string& message) {
	if(!condition) throw std::runtime_error(message);
}

constexpr size_t width = 77, height = 71, columns = 12, rows = 10;
constexpr double truth[3] = {0.47, 0.60, 0.62};//EDAX convention

void testFitScores() {
	using emsphinx::ebsd::detail::summarizeFitScores;
	emsphinx::ebsd::PatternCenterFit fit{};
	const std::vector<double> fitted{0.25, 0.75, 0.5};
	summarizeFitScores(fit, fitted, {0.75, 0.5}, {0, 0.25});
	require(fit.patterns == 3 && fit.compared == 2, "lost the fit or comparison count");
	require(fit.startScore == 0.125 && fit.score == 0.625, "compared different sets of patterns");
	summarizeFitScores(fit, fitted, {0.25}, {0});
	require(fit.startScore == 0, "discarded a measured zero");
	summarizeFitScores(fit, fitted, {}, {});
	require(fit.patterns == 3 && fit.compared == 0 && !fit.startScore && fit.score == 0.5,
	        "reported an invented start score or lost the fitted score");
}

Geometry<double> detector(const Namelist& nml, double sampleTilt) {
	Geometry<double> g;
	g.sampleTilt(sampleTilt);
	g.cameraTilt(nml.thetac);
	g.cameraSize(width, height, nml.delta);
	return g;
}

// Every vendor must give the same detector position, and give its own values back.
void testConventions(const Namelist& nml) {
	auto expected = detector(nml, 70);
	expected.setPatternCenter("EDAX", truth);
	for(const char* vendor : {"EMsoft", "EDAX", "tsl", "Oxford", "Bruker"}) {
		const auto values = expected.getPatternCenter(vendor);
		auto g = detector(nml, 70);
		g.setPatternCenter(vendor, values.data());
		require(std::abs(g.cX - expected.cX) < 1e-9 && std::abs(g.cY - expected.cY) < 1e-9 &&
		        std::abs(g.sDst / expected.sDst - 1) < 1e-12, std::string("wrong pattern center for ") + vendor);
	}
	for(int i = 0; i < 3; ++i) require(std::abs(expected.getPatternCenter("EDAX")[i] - truth[i]) < 1e-12, "EDAX values changed");
	bool failed = false;
	try { expected.getPatternCenter("unknown"); } catch(const std::runtime_error&) { failed = true; }
	require(failed, "accepted an unknown vendor");
}

// Master pattern on a grid of polar and azimuthal angles, summed directly from its harmonics
struct Sphere {
	static constexpr size_t rows = 721, columns = 1440;
	std::vector<double> values;

	explicit Sphere(const MasterSpectra<double>& master, size_t bw) : values(rows * columns, 0) {
		const double pi = std::acos(-1.0);
		std::vector<std::complex<double>> turn(columns);
		for(size_t j = 0; j < columns; ++j) turn[j] = std::polar(1.0, 2 * pi * j / columns);
		double squares = 0;
		for(size_t i = 0; i < rows; ++i) {
			const double x = std::cos(pi * i / (rows - 1)), sine = std::sin(pi * i / (rows - 1));
			double first = std::sqrt(1 / (4 * pi));//normalized associated Legendre function with l = m
			for(size_t m = 0; m < bw; ++m) {
				if(m) first *= -std::sqrt((2 * m + 1.0) / (2 * m)) * sine;
				if(m % 4) continue;//cubic symmetry
				std::complex<double> sum = 0;
				double before = 0, now = first;
				for(size_t l = m; l < bw; ++l) {
					if(l > m) {
						const double a = std::sqrt((4.0 * l * l - 1) / (double(l * l) - double(m * m)));
						const double b = l > m + 1 ? std::sqrt(((l - 1.0) * (l - 1.0) - double(m * m)) / (4 * (l - 1.0) * (l - 1.0) - 1)) : 0;
						before = std::exchange(now, a * (x * now - b * before));
					}
					if(l) sum += master.data()[bw * m + l] * now;
				}
				for(size_t j = 0; j < columns; ++j) values[i * columns + j] += (m ? 2 : 1) * (sum * turn[m * j % columns]).real();
			}
			for(size_t j = 0; j < columns; ++j) squares += sine * values[i * columns + j] * values[i * columns + j];
		}
		const double deviation = std::sqrt(squares * pi / 2 / (rows - 1) / columns);
		for(double& v : values) v /= deviation;
	}

	double operator()(const double* n) const {
		const double pi = std::acos(-1.0);
		const double y = std::acos(std::clamp(n[2], -1.0, 1.0)) / pi * (rows - 1);
		const double x = (std::atan2(n[1], n[0]) / (2 * pi) + 1) * columns;
		const size_t i = std::min<size_t>(size_t(y), rows - 2), j = size_t(x);
		auto at = [&](size_t row, size_t column) { return values[row * columns + column % columns]; };
		const double fy = y - i, fx = x - j;
		return (1 - fy) * ((1 - fx) * at(i, j) + fx * at(i, j + 1)) + fy * ((1 - fx) * at(i + 1, j) + fx * at(i + 1, j + 1));
	}
};

// Draw nickel patterns with random orientations. The last rows hold blank
// patterns, and other junk that the region of interest leaves out.
void simulate(const std::string& file, const Namelist& nml) {
	MasterSpectra<double> master(file);
	const size_t bw = 150;
	master.resize(bw);
	const Sphere sphere(master, bw);
	auto g = detector(nml, master.getSig());
	g.setPatternCenter("EDAX", truth);

	std::mt19937_64 random(3);
	std::normal_distribution<double> normal;
	std::vector<uint16_t> pixels;
	for(size_t k = 0; k < columns * rows; ++k) {
		double q[4], norm = 0;
		for(double& v : q) norm += (v = normal(random)) * v;
		for(double& v : q) v /= std::sqrt(norm);
		for(size_t j = 0; j < height; ++j) {
			for(size_t i = 0; i < width; ++i) {
				double n[3];
				g.sampleDir((i + 0.5) / width - 0.5, 0.5 - (j + 0.5) / height, n);//the first row is at the top
				xtal::quat::rotateVector(q, n, n);
				double v = sphere(n);
				if(k % 20 == 19) v = 0;
				else if(k >= columns * (rows - 1)) v = 4 * normal(random);
				else v += normal(random);
				pixels.push_back(static_cast<uint16_t>(std::clamp(30000 + 2500 * v, 0.0, 65535.0)));
			}
		}
	}
	const int32_t header[] = {1, int32_t(width), int32_t(height), 16};
	std::ofstream out(nml.patFile, std::ios::binary);
	out.write(reinterpret_cast<const char*>(header), sizeof(header));
	out.write(reinterpret_cast<const char*>(pixels.data()), pixels.size() * sizeof(uint16_t));
	require(bool(out), "cannot write the patterns");
}

void testFit(Namelist nml, bool gpu) {
	// The complete search of a wide region takes long on the CPU, so start closer there.
	const double shift = gpu ? 0.05 : 0.012;
	const double start[3] = {truth[0] + shift, truth[1] - shift, truth[2] + shift};
	auto g = detector(nml, 70);
	g.setPatternCenter("EDAX", start);
	const auto given = g.getPatternCenter(nml.ven);
	std::copy(given.begin(), given.end(), nml.pctr);

	FitOptions options;
	options.wide = gpu;
	double last = -1;
	bool backwards = false;
	options.progress = [&](double fraction) {
		backwards |= fraction < last;
		last = fraction;
	};
	const auto fit = fitPatternCenter(nml, options);
	require(!backwards && last == 1, "wrong progress");
	require(fit.bandwidth == 113, "a low bandwidth was not raised");
	// The fit leaves out a quarter of the patterns inside the region of interest.
	require(fit.patterns >= 70 && fit.patterns <= columns * (rows - 1) * 3 / 4, "wrong number of patterns");
	require(fit.startScore && fit.compared > 0 && fit.compared <= fit.patterns, "missing paired comparison");
	require(fit.score > *fit.startScore && fit.score < 1, "the fit didn't raise the score");

	g.setPatternCenter(nml.ven, fit.center.data());
	const auto found = g.getPatternCenter("EDAX");
	std::cout << nml.ven << ": " << found[0] << ' ' << found[1] << ' ' << found[2] << " +- " << fit.error[0] << ' ' << fit.error[1]
	          << ' ' << fit.error[2] << ", score " << *fit.startScore << " -> " << fit.score << '\n';
	require(std::abs(found[0] - truth[0]) < 0.004 && std::abs(found[1] - truth[1]) < 0.004, "wrong pattern center");
	require(std::abs(found[2] / truth[2] - 1) < 0.0015, "wrong detector distance");
	for(double e : fit.error) require(e > 0, "missing standard error");
}

// Rounding leaves some contrast in a solid image of this size, which must not end up in the detector window.
void testIndexing(Namelist nml) {
	auto g = detector(nml, 70);
	g.setPatternCenter("EDAX", truth);
	const auto center = g.getPatternCenter(nml.ven);
	std::copy(center.begin(), center.end(), nml.pctr);
	nml.bw = 113;
	nml.dataFile = "scan.h5";
	emsphinx::ebsd::IndexingData<double> scan(nml);
	scan.run();
	size_t matched = 0;
	for(size_t i = 0; i < columns * (rows - 1); ++i) matched += scan.om.front().metric[i] > 0.5;
	require(matched >= columns * (rows - 1) * 9 / 10, "only " + std::to_string(matched) + " patterns were indexed well");
}

void testFailures(const Namelist& nml) {
	const std::atomic<bool> stop{true};
	FitOptions options;
	options.stop = &stop;
	bool cancelled = false;
	try { fitPatternCenter(nml, options); } catch(const SetupCancelled&) { cancelled = true; }
	require(cancelled, "ignored a request to stop");

	options = FitOptions{};
	options.patterns = 20;
	options.wide = false;
	bool failed = false;
	try { fitPatternCenter(nml, options); } catch(const std::runtime_error&) { failed = true; }
	require(failed, "fitted too few patterns");
}

} // namespace

int main(int argc, char* argv[]) {
	try {
		emsphinx::Runtime runtime(argc, argv);
		if(argc != 3) throw std::runtime_error("usage: TestPatternCenterFit master.sht 0|1");
		const bool gpu = std::string(argv[2]) == "1";
		Namelist nml;
		nml.defaults();
		nml.patFile = "patterns.up2";
		nml.patName = "";
		nml.masterFiles = {argv[1]};
		nml.patDims[0] = width;
		nml.patDims[1] = height;
		nml.nRegions = 0;
		nml.delta = 400;
		nml.ven = gpu ? "Bruker" : "Oxford";
		nml.scanDims[0] = columns;
		nml.scanDims[1] = rows;
		nml.roi.from_string("0, 0, " + std::to_string(columns) + ", " + std::to_string(rows - 1));
		nml.dataFile = "";//a fit has no output
		nml.vendorFile = nml.ipfName = nml.qualName = "";
		testFitScores();
		testConventions(nml);
		simulate(argv[1], nml);
		testIndexing(nml);
		testFit(nml, gpu);
		testFailures(nml);
	} catch(const std::exception& error) {
		std::cerr << error.what() << '\n';
		return 1;
	}
}
