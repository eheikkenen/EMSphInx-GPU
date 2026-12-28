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

// Explain the strongest pseudosymmetry of each phase and how to check for it.
// The desktop app has no settings file to edit.
inline std::string pseudosymmetryWarning(const Namelist& nml, const std::vector<MasterSpectra<double>>& phases,
                                        const std::vector<Pseudosymmetry<double>>& risks, const std::string& settings = {}) {
	auto fileName = [](const std::string& path) { return path.substr(path.find_last_of("/\\") + 1); };
	auto clean = [](double v) { return std::abs(v) < 5e-4 ? 0.0 : v; };
	std::ostringstream text;
	for(size_t i = 0; i < risks.size(); ++i) {
		const auto& risk = risks[i];
		if(risk.similarity < emsphinx::pseudosymmetryThreshold) continue;
		const auto& q = risk.turn;
		const std::string name = phases[i].phase().name;
		// Scale the axis to make its longest component 1.
		const double longest = std::max({std::abs(q.x), std::abs(q.y), std::abs(q.z), 1e-12});
		text << "pseudosymmetry warning: " << (name.empty() ? fileName(nml.masterFiles[i]) : name) << " has a pseudosymmetric rotation of "
		     << std::fixed << std::setprecision(0) << 2 * std::acos(std::min(q.w, 1.0)) * 180 / std::acos(-1.0)
		     << " degrees about [" << std::defaultfloat << std::setprecision(2)
		     << clean(q.x / longest) << ", " << clean(q.y / longest) << ", " << clean(q.z / longest) << "] (Cartesian).\n"
		     << std::fixed << "Normalized autocorrelation: " << risk.similarity << " (warning threshold: "
		     << emsphinx::pseudosymmetryThreshold << "). Patterns may be misindexed by this rotation.\n";
		if(phases.size() == 1) {
			text << "\nTo test pseudosymmetric orientations during indexing, save the following as " << nml.ipath << "pseudosymmetry.txt:\n"
			     << "qu\n1\n" << std::setprecision(6) << clean(q.w) << ' ' << clean(q.x) << ' ' << clean(q.y) << ' ' << clean(q.z) << "\n\n";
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
