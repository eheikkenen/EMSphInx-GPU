// How finely the rotation grid of the cross correlation samples the orientations
// of one phase.
//
// The grid has the same step, 360 / side degrees, along all three Euler angles.
// Each rotation of the master pattern gives every grid orientation a symmetric
// copy, and the search finds whichever copy of the best orientation lies closest
// to a grid point. Whether the copies add new sample positions depends on the
// side: a 6-fold axis shifts alpha by side / 6 steps, which adds a half step
// offset for a side of 225 and none for 240. The CPU and GPU search the same grid.

#ifndef _SEARCH_SAMPLING_H_
#define _SEARCH_SAMPLING_H_

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

#include "idx/pseudosymmetry.hpp"

namespace emsphinx {

	// Lowest similarity between a master pattern and its copy turned by one of the
	// crystal's rotations. Masters of 120 crystals stayed above 0.994, and a cubic
	// one with its latitudes shifted by one ring had 0.80.
	constexpr double symmetryThreshold = 0.95;

	struct SearchSampling {
		double step       = 0;//grid step along each Euler angle in degrees
		size_t offsets    = 1;//distinct positions within a grid cell that are sampled (1: the grid alone)
		size_t irregular  = 0;//symmetric copies whose position within a cell depends on the orientation
		size_t rejected   = 0;//rotations of the point group that the master pattern doesn't have
		double similarity = 1;//lowest similarity between the master and its turned copies

		//@return: spacing of a simple cubic grid with as many samples in degrees
		double equivalent() const { return step / std::cbrt(double(offsets)); }
	};

	//@brief     : count the positions within a grid cell sampled by symmetric copies of the grid
	//@param side: rotation grid side length
	//@param ops : rotations of the master pattern
	template <typename Real>
	SearchSampling searchSampling(size_t side, const std::vector<xtal::Quat<Real>>& ops) {
		using Offset = std::array<double, 3>;
		const double pi = xtal::Constants<double>::pi, n = double(side);
		// Position of a grid point's copy within its cell (see Correlator::indexEuler and eulerIndex).
		auto copy = [&](const Offset& point, const xtal::Quat<Real>& op) {
			const double angles[3] = {2 * pi * point[2] / n - pi / 2, 2 * pi * point[0] / n - pi, 2 * pi * point[1] / n - pi / 2};
			xtal::Quat<double> q;
			xtal::zyz2qu(angles, q.data());
			const auto turned = q * xtal::Quat<double>(op.w, op.x, op.y, op.z);
			double eu[3];
			xtal::qu2zyz(turned.data(), eu);
			Offset index{(eu[1] / pi + 1) * n / 2, (2 * eu[2] / pi + 1) * n / 4, (2 * eu[0] / pi + 1) * n / 4};
			if(index[0] > n / 2) index = {n - index[0], index[1] + n / 2, index[2] + n / 2};//same rotation in the stored half
			for(double& v : index) v -= std::floor(v);
			return index;
		};
		auto same = [](const Offset& a, const Offset& b) {
			return std::equal(a.begin(), a.end(), b.begin(), [](double u, double v) {
				const double d = std::abs(u - v);
				return std::min(d, 1 - d) < 1e-6;
			});
		};

		SearchSampling result;
		result.step = 360 / n;
		std::vector<Offset> found{Offset{}};
		for(const auto& op : ops) {
			// Compare several grid points, away from beta = 0 and 180 degrees.
			Offset first{};
			bool regular = true;
			for(int i = 0; i < 8 && regular; ++i) {
				const Offset offset = copy({std::floor(n * (0.12 + 0.035 * i)), std::floor(n * (0.07 + 0.113 * i)), std::floor(n * (0.31 + 0.089 * i))}, op);
				if(i == 0) first = offset;
				regular = same(offset, first);
			}
			if(!regular) ++result.irregular;
			else if(std::none_of(found.begin(), found.end(), [&](const Offset& f) { return same(f, first); })) found.push_back(first);
		}
		result.offsets = found.size();
		return result;
	}

	//@brief       : find the rotations a master pattern really has, then count the positions their copies sample
	//@param side  : rotation grid side length
	//@param master: harmonics of the master pattern
	//@param limit : largest bandwidth to compare, higher values of the master are ignored
	template <typename Real>
	SearchSampling searchSampling(size_t side, MasterSpectra<Real> master, size_t limit = 113) {
		master.resize(static_cast<uint16_t>(std::min(master.getBw(), limit)));
		master.removeDC();
		const auto group = master.pointGroup();
		const auto* ops = reinterpret_cast<const xtal::Quat<Real>*>(group.template rotOps<Real>());
		std::vector<xtal::Quat<Real>> kept;
		double lowest = 1;
		for(size_t i = 0; i < group.numRotOps(); ++i) {
			const double similarity = double(detail::turnedSimilarity(master, ops[i]));
			lowest = std::min(lowest, similarity);
			if(similarity >= symmetryThreshold) kept.push_back(ops[i]);
		}
		auto result = searchSampling(side, kept);
		result.rejected = group.numRotOps() - kept.size();
		result.similarity = lowest;
		return result;
	}

}//emsphinx

#endif//_SEARCH_SAMPLING_H_
