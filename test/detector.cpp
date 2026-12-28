// Check where the detector's pixels are, and that the norm of a projected pattern follows the geometry.
#include "portability/runtime.hpp"
#include "modality/ebsd/detector.hpp"

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace {

using Geometry = emsphinx::ebsd::Geometry<double>;

void require(bool condition, const char* message) {
	if(!condition) throw std::runtime_error(message);
}

// A direction through the center of a pixel must read exactly that pixel, as in EMsoft.
void testPixelCenters() {
	const int w = 9, h = 7;
	Geometry geometry;
	geometry.sampleTilt(70);
	geometry.cameraTilt(10);
	geometry.cameraSize(w, h, 50);
	geometry.patternCenterTSL(0.45, 0.55, 0.6);
	geometry.maskPattern(false);
	double n[3];
	image::BiPix<double> pixel;
	for(const bool flip : {false, true}) {
		for(int j = 0; j < h; ++j) {
			for(int i = 0; i < w; ++i) {
				// Stay a bit inside the outer pixels, so that rounding can't put them off the image.
				const double x = std::min(std::max(double(i), 1e-9), w - 1 - 1e-9), y = std::min(std::max(double(j), 1e-9), h - 1 - 1e-9);
				geometry.sampleDir((x + 0.5) / w - 0.5, (y + 0.5) / h - 0.5, n);
				require(geometry.interpolatePixel(n, &pixel, flip), "a pixel center is off the image");
				double weight = 0;
				for(int k = 0; k < 4; ++k) if(pixel.inds[k] == size_t((flip ? h - 1 - j : j) * w + i)) weight += pixel.wgts[k];
				require(std::abs(weight - 1) < 1e-6, "the center of a pixel reads other pixels");
			}
		}
	}

	// Nothing can be interpolated between the edge of the detector and the first pixel centers.
	for(const double edge : {0.1, 0.4, 0.6}) {
		for(const bool right : {false, true}) {
			geometry.sampleDir((right ? w - edge : edge) / w - 0.5, 0, n);
			require(geometry.interpolatePixel(n), "a direction is off the detector");
			require(geometry.interpolatePixel(n, &pixel) == (edge > 0.5), "wrong border");
			geometry.sampleDir(0, (right ? h - edge : edge) / h - 0.5, n);
			require(geometry.interpolatePixel(n, &pixel) == (edge > 0.5), "wrong border");
		}
	}
	geometry.maskPattern(true);
	for(const double edge : {-0.1, 0.4, 0.6}) {
		const double offset = (h / 2.0 - edge) / std::sqrt(2.0);
		geometry.sampleDir(offset / w, -offset / h, n);
		require(geometry.interpolatePixel(n) == (edge > 0), "wrong circular mask");
		require(geometry.interpolatePixel(n, &pixel) == (edge > 0.5), "wrong border of the circular mask");
	}
}

} // namespace

int main(int argc, char* argv[]) {
	try {
		emsphinx::Runtime runtime(argc, argv);
		testPixelCenters();
		const size_t size = 60, dim = 65;
		const double pi = std::acos(-1.0);
		// Use several distances in one process. The norm of the first must not be kept for the others.
		for(const double distance : {0.5, 0.65, 0.9}) {
			Geometry geometry;
			geometry.sampleTilt(70);
			geometry.cameraTilt(10);
			geometry.cameraSize(size, size, 50);
			geometry.patternCenterTSL(0.5, 0.6, distance);
			geometry.maskPattern(false);
			const auto north = geometry.northPoleQuat();
			emsphinx::ebsd::BackProjector<double> projector(geometry, dim, std::sqrt(2.0), north.data());

			std::vector<double> pattern(size * size), sphere(dim * dim * 2, 0);
			for(size_t i = 0; i < pattern.size(); ++i) pattern[i] = std::sin(0.3 * (i % size)) + std::cos(0.2 * (i / size));
			const double norm = projector.unproject(pattern.data(), sphere.data());

			// The pattern has a standard deviation of 1, so its squared norm is the solid
			// angle within the outer pixel centers of the rescaled pattern.
			const double width = std::round(size * geometry.scaleFactor(dim) * std::sqrt(2.0)), inside = (width - 1) / width;
			Geometry inner = geometry;
			inner.cameraSize(size, size, 50 * inside);
			inner.patternCenter(geometry.cX / inside, geometry.cY / inside, geometry.sDst);
			const double expected = std::sqrt(inner.solidAngle(501) * 4 * pi);
			if(std::abs(norm / expected - 1) > 0.02) {
				std::cerr << "wrong pattern norm at distance " << distance << ": " << norm << " instead of " << expected << '\n';
				return 1;
			}
		}
	} catch(const std::exception& error) {
		std::cerr << error.what() << '\n';
		return 1;
	}
}
