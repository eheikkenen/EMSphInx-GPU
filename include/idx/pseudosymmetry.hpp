// Pseudosymmetry: rotations that nearly reproduce a master pattern without
// being a symmetry of the crystal. Patterns from such a crystal can be
// indexed in the pseudosymmetric orientation by mistake.
// See Lenthe, Singh & De Graef (2019), J. Appl. Cryst. 52, 1157-1168.

#ifndef _PSEUDOSYMMETRY_H_
#define _PSEUDOSYMMETRY_H_

#include <algorithm>
#include <array>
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

	//@brief        : find the rotations that come close to being extra symmetries of a master pattern
	//@param master : harmonics of the master pattern
	//@param minimum: smallest similarity to report
	//@param limit  : largest bandwidth to compare, higher values of the master are ignored
	//@return       : distinct pseudosymmetric rotations, strongest first
	//@note         : rotations of the crystal's Laue class are skipped. They swap polar directions in
	//                crystals without inversion symmetry, which EBSD patterns barely distinguish.
	//@note         : rotations that pseudosymmetryVariants adds for a stronger one are left out
	template <typename Real>
	std::vector<Pseudosymmetry<Real>> findPseudosymmetry(MasterSpectra<Real> master, Real minimum = Real(pseudosymmetryThreshold), size_t limit = 113) {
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

		// Refine the local maxima. A peak between grid points can look
		// up to a third lower than it is.
		std::vector<Pseudosymmetry<Real>> peaks;
		const Real floor = minimum * Real(0.65) * full;
		const auto& grid = correlator.getXC();
		Real cube[3][3][3];
		Quat q;
		for(size_t i = 0; i < grid.size(); ++i) {
			if(!(grid[i] > floor)) continue;
			correlator.template extractNeighborhood<1>(i, cube);
			const Real* first = &cube[0][0][0];
			if(!std::all_of(first, first + 27, [&](Real v) { return v <= cube[1][1][1]; })) continue;
			correlator.indexEuler(i, eu);
			xtal::zyz2qu(eu, q.data());
			if(isSymmetry(q)) continue;
			const Real similarity = refine(eu) / full;
			xtal::zyz2qu(eu, q.data());
			if(similarity >= minimum && !isSymmetry(q)) peaks.push_back({similarity, q});
		}
		std::stable_sort(peaks.begin(), peaks.end(), [](const auto& a, const auto& b) { return a.similarity > b.similarity; });

		std::vector<Pseudosymmetry<Real>> found;
		std::vector<Quat> known;
		for(const auto& peak : peaks) {
			if(std::any_of(known.begin(), known.end(), [&](const Quat& k) { return isSymmetry(k.conj() * peak.turn); })) continue;
			const auto variants = pseudosymmetryVariants(std::vector<Quat>{peak.turn}, group);
			known.insert(known.end(), variants.begin(), variants.end());

			// Describe it by the equivalent turn with the smallest angle. Prefer
			// an axis along x, y or z, then one with positive components.
			Quat best;
			std::array<Real, 5> bestRank{-1};
			for(const Quat& turn : {peak.turn, peak.turn.conj()}) {
				for(size_t i = 0; i < group.numRotOps(); ++i) {
					for(size_t j = 0; j < group.numRotOps(); ++j) {
						const Quat v = ops[i] * turn * ops[j];
						for(const Quat& w : {v, -v}) {
							const std::array<Real, 5> rank{w.w, std::max({std::abs(w.x), std::abs(w.y), std::abs(w.z)}), w.x + w.y + w.z, w.z, w.x};
							const auto change = std::mismatch(rank.begin(), rank.end(), bestRank.begin(),
							                                  [](Real a, Real b) { return std::abs(a - b) < Real(1e-3); });
							if(change.first == rank.end() || *change.first < *change.second) continue;
							best = w;
							bestRank = rank;
						}
					}
				}
			}
			found.push_back({peak.similarity, best});
		}
		return found;
	}

}//emsphinx

#endif//_PSEUDOSYMMETRY_H_
