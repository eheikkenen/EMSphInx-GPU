// Check where the detector's pixels are, and that the norm of a projected pattern follows the geometry.
#include "portability/runtime.hpp"
#include "modality/ebsd/detector.hpp"
#include "util/gaussian.hpp"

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
void testPixelCenters(int w, int h) {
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
				geometry.sampleDir((i + 0.5) / w - 0.5, (j + 0.5) / h - 0.5, n);
				require(geometry.interpolatePixel(n, &pixel, flip), "a pixel center is off the image");
				double weight = 0;
				for(int k = 0; k < 4; ++k) if(pixel.inds[k] == size_t((flip ? h - 1 - j : j) * w + i)) weight += pixel.wgts[k];
				require(std::abs(weight - 1) < 1e-12, "the center of a pixel reads other pixels");
			}
		}
	}

	// Nothing can be interpolated between the edge of the detector and the first pixel centers.
	for(const double edge : {0.1, 0.4, 0.499999, 0.5, 0.6}) {
		for(const bool right : {false, true}) {
			geometry.sampleDir((right ? w - edge : edge) / w - 0.5, 0, n);
			require(geometry.interpolatePixel(n), "a direction is off the detector");
			require(geometry.interpolatePixel(n, &pixel) == (edge >= 0.5), "wrong border");
			geometry.sampleDir(0, (right ? h - edge : edge) / h - 0.5, n);
			require(geometry.interpolatePixel(n, &pixel) == (edge >= 0.5), "wrong border");
		}
	}
	geometry.maskPattern(true);
	for(const double edge : {-0.1, 0.4, 0.5, 0.6}) {
		const double offset = (h / 2.0 - edge) / std::sqrt(2.0);
		geometry.sampleDir(offset / w, -offset / h, n);
		require(geometry.interpolatePixel(n) == (edge > 0), "wrong circular mask");
		require(geometry.interpolatePixel(n, &pixel) == (edge >= 0.5), "wrong border of the circular mask");
	}
}

// A circle can cut a bilinear interpolation cell. Excluded pixels must never
// contribute, even when the input outside the mask is nonfinite.
void testMask(int w, int h, int radius) {
	Geometry geometry;
	geometry.sampleTilt(70);
	geometry.cameraTilt(10);
	geometry.cameraSize(w, h, 50);
	geometry.patternCenterTSL(0.45, 0.55, 0.6);
	geometry.maskPattern(true, radius);
	using Background = gaussian::BckgSub2D<double>;
	const auto mask = radius ? Background::CircMask(w, h, radius) : Background::CircMask(w, h);
	const double r = radius ? radius : std::min(w, h) / 2.0;
	std::vector<double> image(w * h, std::numeric_limits<double>::quiet_NaN());
	for(int j = 0; j < h; ++j) for(int i = 0; i < w; ++i) {
		const bool inside = std::hypot(i + 0.5 - w / 2.0, j + 0.5 - h / 2.0) <= r;
		require(inside == bool(mask.msk->at(j * w + i)), "preprocessing mask disagrees with pixel centers");
		if(inside) image[j * w + i] = 1;
	}
	for(int k = 0; k < 360; ++k) {
		const double angle = k * std::acos(-1.0) / 180;
		double n[3];
		geometry.sampleDir((r - 0.6) * std::cos(angle) / w, (r - 0.6) * std::sin(angle) / h, n);
		for(bool flip : {false, true}) {
			image::BiPix<double> pixel;
			require(geometry.interpolatePixel(n, &pixel, flip), "lost a usable point at the circular mask");
			require(std::abs(pixel.interpolate(image.data()) - 1) < 1e-12, "read outside the mask or changed brightness");
		}
	}
}

} // namespace

int main(int argc, char* argv[]) {
	try {
		emsphinx::Runtime runtime(argc, argv);
		for(const int w : {9, 77, 160}) {
			const int h = w == 9 ? 7 : w == 77 ? 71 : 120;
			testPixelCenters(w, h);
			testMask(w, h, 0);
		}
		testMask(64, 48, 17);
		Geometry rectangle;
		rectangle.cameraSize(640, 480, 50);
		const auto half = rectangle.rescale(2.0);
		require(half.w == 320 && half.h == 240 && half.pX == 100 && half.pY == 100, "rescale changed aspect ratio");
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
