#ifndef EMSPHINX_EBSD_PSEUDOSYMMETRY_HPP
#define EMSPHINX_EBSD_PSEUDOSYMMETRY_HPP

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <string>
#include <vector>

#include "idx/pseudosymmetry.hpp"
#include "modality/ebsd/nml.hpp"

namespace emsphinx::ebsd {

// Explain the pseudosymmetries of each phase and how to check for them.
// The desktop app has no settings file to edit.
inline std::string pseudosymmetryWarning(const Namelist& nml, const std::vector<MasterSpectra<double>>& phases,
                                        const std::vector<std::vector<Pseudosymmetry<double>>>& risks, const std::string& settings = {}) {
	auto fileName = [](const std::string& path) { return path.substr(path.find_last_of("/\\") + 1); };
	auto clean = [](double v) { return std::abs(v) < 5e-4 ? 0.0 : v; };
	auto describe = [&](const xtal::Quat<double>& q) {
		// Scale the axis to make its longest component 1.
		const double longest = std::max({std::abs(q.x), std::abs(q.y), std::abs(q.z), 1e-12});
		std::ostringstream text;
		text << std::fixed << std::setprecision(0) << 2 * std::acos(std::min(q.w, 1.0)) * 180 / std::acos(-1.0)
		     << " degrees about [" << std::defaultfloat << std::setprecision(2)
		     << clean(q.x / longest) << ", " << clean(q.y / longest) << ", " << clean(q.z / longest) << ']';
		return text.str();
	};
	std::ostringstream text;
	text << std::fixed;
	for(size_t i = 0; i < risks.size(); ++i) {
		const auto& turns = risks[i];
		if(turns.empty()) continue;
		const std::string name = phases[i].phase().name;
		text << std::setprecision(2) << "pseudosymmetry warning: " << (name.empty() ? fileName(nml.masterFiles[i]) : name) << " has ";
		if(turns.size() == 1) {
			text << "a pseudosymmetric rotation of " << describe(turns[0].turn) << " (Cartesian).\n"
			     << "Normalized autocorrelation: " << turns[0].similarity << " (warning threshold: "
			     << emsphinx::pseudosymmetryThreshold << "). Patterns may be misindexed by this rotation.\n";
		} else {
			text << turns.size() << " pseudosymmetric rotations (Cartesian):\n";
			for(const auto& risk : turns) text << "  " << describe(risk.turn) << ", normalized autocorrelation: " << risk.similarity << '\n';
			text << "Warning threshold: " << emsphinx::pseudosymmetryThreshold << ". Patterns may be misindexed by these rotations.\n";
		}
		if(phases.size() == 1) {
			text << "\nTo test pseudosymmetric orientations during indexing, save the following as " << nml.ipath << "pseudosymmetry.txt:\n"
			     << "qu\n" << turns.size() << '\n' << std::setprecision(6);
			for(const auto& risk : turns) {
				const auto& q = risk.turn;
				text << clean(q.w) << ' ' << clean(q.x) << ' ' << clean(q.y) << ' ' << clean(q.z) << '\n';
			}
			text << '\n';
			if(settings.empty()) {
				text << "and select it as psymfile under Input Files.\n";
			} else {
				text << "and set in " << fileName(settings) << ":\n"
				     << " psymfile = 'pseudosymmetry.txt',\n";
			}
		} else {
			text << "Pseudosymmetric orientations can only be tested in single-phase scans (psymfile).\n";
		}
		text << '\n';
	}
	return text.str();
}

} // namespace emsphinx::ebsd

#endif
