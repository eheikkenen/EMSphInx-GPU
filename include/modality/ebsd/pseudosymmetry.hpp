#ifndef EMSPHINX_EBSD_PSEUDOSYMMETRY_HPP
#define EMSPHINX_EBSD_PSEUDOSYMMETRY_HPP

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <string>
#include <vector>

#include "idx/pseudosymmetry.hpp"
#include "idx/search_sampling.hpp"
#include "modality/ebsd/nml.hpp"

namespace emsphinx::ebsd {

// Explain the pseudosymmetries and polarity of each phase and how to check for them.
// The desktop app has no settings file to edit.
inline std::string pseudosymmetryWarning(const Namelist& nml, const std::vector<MasterSpectra<double>>& phases,
                                        const std::vector<SymmetryRisks<double>>& risks, const std::string& settings = {}) {
	using Quat = xtal::Quat<double>;
	auto fileName = [](const std::string& path) { return path.substr(path.find_last_of("/\\") + 1); };
	auto clean = [](double v) { return std::abs(v) < 5e-4 ? 0.0 : v; };
	auto describe = [&](const Quat& q) {
		// Scale the axis to make its longest component 1.
		const double longest = std::max({std::abs(q.x), std::abs(q.y), std::abs(q.z), 1e-12});
		std::ostringstream text;
		text << std::fixed << std::setprecision(0) << 2 * std::acos(std::min(q.w, 1.0)) * 180 / std::acos(-1.0)
		     << " degrees about [" << std::defaultfloat << std::setprecision(2)
		     << clean(q.x / longest) << ", " << clean(q.y / longest) << ", " << clean(q.z / longest) << ']';
		return text.str();
	};
	// List the rotations to test and how to select them.
	auto instructions = [&](const std::vector<Quat>& turns, bool instead) {
		std::ostringstream text;
		text << " save the following as " << nml.ipath << "pseudosymmetry.txt" << (instead ? " instead" : "") << ":\n"
		     << "qu\n" << turns.size() << '\n' << std::fixed << std::setprecision(6);
		for(const Quat& q : turns) text << clean(q.w) << ' ' << clean(q.x) << ' ' << clean(q.y) << ' ' << clean(q.z) << '\n';
		if(settings.empty()) text << "\nand select it as psymfile under Input Files.\n";
		else text << "\nand set in " << fileName(settings) << ":\n psymfile = 'pseudosymmetry.txt',\n";
		return text.str();
	};
	const bool single = phases.size() == 1;
	std::ostringstream text;
	text << std::fixed << std::setprecision(2);
	for(size_t i = 0; i < risks.size(); ++i) {
		const auto& turns = risks[i].turns;
		const auto& polarity = risks[i].polarity;
		std::string name = phases[i].phase().name;
		if(name.empty()) name = fileName(nml.masterFiles[i]);
		std::vector<Quat> tests;
		for(const auto& risk : turns) tests.push_back(risk.turn);
		if(!turns.empty()) {
			text << "pseudosymmetry warning: " << name << " has ";
			if(turns.size() == 1) {
				text << "a pseudosymmetric rotation of " << describe(turns[0].turn) << " (Cartesian).\n"
				     << "Normalized autocorrelation: " << turns[0].similarity << " (warning threshold: "
				     << emsphinx::pseudosymmetryThreshold << "). Patterns may be misindexed by this rotation.\n";
			} else {
				text << turns.size() << " pseudosymmetric rotations (Cartesian):\n";
				for(const auto& risk : turns) text << "  " << describe(risk.turn) << ", normalized autocorrelation: " << risk.similarity << '\n';
				text << "Warning threshold: " << emsphinx::pseudosymmetryThreshold << ". Patterns may be misindexed by these rotations.\n";
			}
			if(single) text << "\nTo test pseudosymmetric orientations during indexing," << instructions(tests, false);
			else text << "Pseudosymmetric orientations can only be tested in single-phase scans (psymfile).\n";
			text << '\n';
		}
		if(polarity.similarity >= emsphinx::pseudosymmetryThreshold) {
			const bool testable = polarity.similarity < emsphinx::polarityLimit;
			text << "polarity warning: " << name << " has two polarities, related by a rotation of " << describe(polarity.turn) << " (Cartesian).\n"
			     << "Normalized autocorrelation: " << std::setprecision(testable ? 2 : 3) << polarity.similarity << std::setprecision(2)
			     << " (warning threshold: " << emsphinx::pseudosymmetryThreshold << "). ";
			if(!testable) text << "They are nearly indistinguishable, so don't rely on the indexed polarity.\n";
			else {
				text << "Patterns may be indexed with the wrong polarity.\n";
				if(single) {
					text << (turns.empty() ? "\nTo test both polarities during indexing," : "\nTo test both polarities as well,")
					     << instructions(emsphinx::addPolarity(tests, polarity.turn, phases[i].pointGroup()), !turns.empty());
				} else text << "Both polarities can only be tested in single-phase scans (psymfile).\n";
			}
			text << '\n';
		}
	}
	return text.str();
}

// A psymfile replaces the suggested rotations, but the master must still
// reproduce the rotations of its own point group.
inline std::string symmetryWarnings(const Namelist& nml, const std::vector<MasterSpectra<double>>& phases,
                                    const std::vector<SearchSampling>& sampling, const std::vector<SymmetryRisks<double>>& risks,
                                    const std::string& settings = {}) {
	std::ostringstream text;
	text << std::fixed << std::setprecision(2);
	for(size_t i = 0; i < sampling.size(); ++i) {
		const auto& s = sampling[i];
		if(!s.rejected) continue;
		const auto& file = nml.masterFiles[i];
		const auto group = phases[i].pointGroup();
		text << "warning: " << file.substr(file.find_last_of("/\\") + 1) << " doesn't have "
		     << s.rejected << " of the " << int(group.numRotOps()) << " rotations of its point group " << group.name()
		     << " (lowest normalized autocorrelation: " << s.similarity << ", expected at least " << symmetryThreshold
		     << "). The master pattern may be faulty, which can shift the orientations.\n";
	}
	const auto suggestions = pseudosymmetryWarning(nml, phases, risks, settings);
	if(!suggestions.empty() && text.tellp() > 0) text << '\n';
	return text.str() + suggestions;
}

} // namespace emsphinx::ebsd

#endif
