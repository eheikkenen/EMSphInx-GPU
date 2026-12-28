// Pseudosymmetry: rotations that nearly reproduce a master pattern without
// being a symmetry of the crystal. Patterns from such a crystal can be
// indexed in the pseudosymmetric orientation by mistake.
// See Lenthe, Singh & De Graef (2019), J. Appl. Cryst. 52, 1157-1168.

#ifndef _PSEUDOSYMMETRY_H_
#define _PSEUDOSYMMETRY_H_

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

#include "idx/master.hpp"
#include "sht/sht_xcorr.hpp"
#include "xtal/quaternion.hpp"
#include "xtal/rotations.hpp"
#include "xtal/symmetry.hpp"

namespace emsphinx {

	// Similarity above which IndexEBSD warns about pseudosymmetry. In simulated
	// scans at bandwidth 113, crystals at 0.66 and below had no wrong picks.
	// Four of the five tested above 0.75 had 15 to 47% without a check.
	constexpr double pseudosymmetryThreshold = 0.7;

	template <typename Real>
	struct Pseudosymmetry {
		Real             similarity = 0;         //correlation with the unturned master, 1 for an exact symmetry
		xtal::Quat<Real> turn{1, 0, 0, 0};       //rotation in the crystal frame, with the smallest equivalent angle
	};

	namespace detail {
		//@brief : get the angle from a rotation to the closest one in a list
		//@return: angle in degrees
		template <typename Real>
		Real nearestTurn(const xtal::Quat<Real>& q, const xtal::Quat<Real>* list, size_t count) {
			Real best = 0;
			for(size_t i = 0; i < count; ++i) best = std::max(best, std::abs(q.dot(list[i])));
			return 2 * std::acos(std::min(best, Real(1))) * Real(xtal::Constants<Real>::rd2dg);
		}
	}

	//@brief      : get every distinct pseudosymmetric rotation described by a list
	//@param turns: rotations in the crystal frame, in either direction
	//@param group: point group of the crystal
	//@return     : rotations to apply to an indexed orientation (orientation * turn)
	//@note       : the search can return any symmetric equivalent of an orientation. All variants
	//              are needed to reach the same candidates from each of them. A pattern that
	//              matches after a turn also matches after the opposite turn.
	template <typename Real>
	std::vector<xtal::Quat<Real>> pseudosymmetryVariants(const std::vector<xtal::Quat<Real>>& turns, const xtal::PointGroup& group) {
		using Quat = xtal::Quat<Real>;
		const auto* ops = reinterpret_cast<const Quat*>(group.template rotOps<Real>());
		const size_t count = group.numRotOps();
		const Real same = 1;//rotations this close (degrees) count as one
		std::vector<Quat> variants;
		for(const Quat& given : turns) {
			const Real length = std::sqrt(given.dot(given));
			if(!(length > 0) || !std::isfinite(length)) throw std::runtime_error("invalid rotation in pseudosymmetry file");
			const Quat turn = given / length;
			for(const Quat& q : {turn, turn.conj()}) {
				for(size_t i = 0; i < count; ++i) {
					const Quat v = ops[i] * q;
					if(detail::nearestTurn(v, ops, count) < same) continue;//a symmetry of the crystal
					const bool known = std::any_of(variants.begin(), variants.end(), [&](const Quat& k) {
						return detail::nearestTurn(k.conj() * v, ops, count) < same;
					});
					if(!known) variants.push_back(v);
				}
			}
		}
		return variants;
	}

	//@brief       : find the rotation that comes closest to being an extra symmetry of a master pattern
	//@param master: harmonics of the master pattern
	//@param limit : largest bandwidth to compare, higher values of the master are ignored
	//@return      : strongest pseudosymmetry, with a similarity of 0 if there isn't a clear one
	//@note        : rotations of the crystal's Laue class are skipped. They swap polar directions in
	//               crystals without inversion symmetry, which EBSD patterns barely distinguish.
	template <typename Real>
	Pseudosymmetry<Real> strongestPseudosymmetry(MasterSpectra<Real> master, size_t limit = 113) {
		using Quat = xtal::Quat<Real>;
		const size_t bw = std::min(master.getBw(), limit);
		master.resize(static_cast<uint16_t>(bw));
		master.removeDC();
		const auto group = master.pointGroup(), laue = group.laueGroup();
		const auto* ops = reinterpret_cast<const Quat*>(group.template rotOps<Real>());
		const auto* laueOps = reinterpret_cast<const Quat*>(laue.template rotOps<Real>());
		auto isSymmetry = [&](const Quat& q) { return detail::nearestTurn(q, laueOps, laue.numRotOps()) < Real(2.5); };

		sphere::Correlator<Real> correlator(bw);
		Real eu[3];
		correlator.correlate(master.data(), master.data(), master.mirror(), master.nFold(), eu, false);
		auto refine = [&](Real* angles) {
			return correlator.refinePeak(master.data(), master.data(), master.mirror(), master.nFold(), angles);
		};
		const Quat identity(1, 0, 0, 0);
		xtal::qu2zyz(identity.data(), eu);
		const Real full = refine(eu);
		if(!(full > 0)) return {};

		// Collect the local maxima. A peak between grid points can look
		// up to a third lower than it is.
		struct Peak { Real value; size_t index; };
		std::vector<Peak> peaks;
		const Real offGrid = Real(0.65), floor = Real(0.3) * offGrid * full;
		const auto& grid = correlator.getXC();
		Real cube[3][3][3];
		for(size_t i = 0; i < grid.size(); ++i) {
			if(!(grid[i] > floor)) continue;
			correlator.template extractNeighborhood<1>(i, cube);
			const Real* first = &cube[0][0][0];
			if(std::all_of(first, first + 27, [&](Real v) { return v <= cube[1][1][1]; })) peaks.push_back({grid[i], i});
		}
		std::sort(peaks.begin(), peaks.end(), [](const Peak& a, const Peak& b) { return a.value > b.value; });

		Pseudosymmetry<Real> best;
		Quat q;
		for(const Peak& peak : peaks) {
			if(peak.value < best.similarity * full * offGrid) break;//can't beat the best one
			correlator.indexEuler(peak.index, eu);
			xtal::zyz2qu(eu, q.data());
			if(isSymmetry(q)) continue;
			const Real similarity = refine(eu) / full;
			xtal::zyz2qu(eu, q.data());
			if(similarity > best.similarity && !isSymmetry(q)) best = {similarity, q};
		}

		// Describe it by the smallest of the equivalent turns.
		Quat smallest = best.turn;
		for(size_t i = 0; i < group.numRotOps(); ++i) {
			const Quat v = ops[i] * best.turn;
			if(std::abs(v.w) > std::abs(smallest.w) + Real(1e-6)) smallest = v;
		}
		if(smallest.w < 0) smallest = -smallest;
		// The opposite turn is just as similar, so point the axis along its longest component.
		const Real axis[3] = {smallest.x, smallest.y, smallest.z};
		if(*std::max_element(axis, axis + 3, [](Real a, Real b) { return std::abs(a) < std::abs(b) - Real(1e-3); }) < 0) smallest = smallest.conj();
		best.turn = smallest;
		return best;
	}

}//emsphinx

#endif//_PSEUDOSYMMETRY_H_
