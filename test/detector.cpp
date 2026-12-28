// Check that the norm of a projected pattern follows the detector geometry.
#include "portability/runtime.hpp"
#include "modality/ebsd/detector.hpp"

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <vector>

int main(int argc, char* argv[]) {
	try {
		emsphinx::Runtime runtime(argc, argv);
		const size_t size = 60, dim = 65;
		const double pi = std::acos(-1.0);
		// Use several distances in one process. The norm of the first must not be kept for the others.
		for(const double distance : {0.5, 0.65, 0.9}) {
			emsphinx::ebsd::Geometry<double> geometry;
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

			// The pattern has a standard deviation of 1, so its squared norm is the solid angle of the detector.
			const double expected = std::sqrt(geometry.solidAngle(501) * 4 * pi);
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
