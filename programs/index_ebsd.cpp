/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *
 *                                                                     *
 * Copyright (c) 2019-2019, De Graef Group, Carnegie Mellon University *
 * All rights reserved.                                                *
 *                                                                     *
 * Author: William C. Lenthe                                           *
 *                                                                     *
 * This package is free software; you can redistribute it and/or       *
 * modify it under the terms of the GNU General Public License as      *
 * published by the Free Software Foundation; either version 2 of the  *
 * License, or (at your option) any later version.                     *
 *                                                                     *
 * This program is distributed in the hope that it will be useful,     *
 * but WITHOUT ANY WARRANTY; without even the implied warranty of      *
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the       *
 * GNU General Public License for more details.                        *
 *                                                                     *
 * You should have received a copy of the GNU General Public License   *
 * along with this program; if not, check the Free Software Foundation *
 * website: <https://www.gnu.org/licenses/old-licenses/gpl-2.0.html>   *
 *                                                                     *
 *                                                                     *
 * Interested in a commercial license? Contact:                        *
 *                                                                     *
 * Center for Technology Transfer and Enterprise Creation              *
 * 4615 Forbes Avenue, Suite 302                                       *
 * Pittsburgh, PA 15213                                                *
 *                                                                     *
 * phone. : 412.268.7393                                               *
 * email  : innovation@cmu.edu                                         *
 * website: https://www.cmu.edu/cttec/                                 *
 *                                                                     *
 * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */


#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <optional>
#include <sstream>
#include <string>

#include "util/timer.hpp"
#include "modality/ebsd/fit.hpp"
#include "modality/ebsd/idx.hpp"
#include "modality/ebsd/pseudosymmetry.hpp"
#include "portability/runtime.hpp"

namespace {
using emsphinx::ebsd::IndexingData;
using emsphinx::ebsd::Namelist;

std::string formatSearchMemory(double gigabytes) {
	double amount = gigabytes;
	const char* unit = "GB";
	for(const char* smaller : {"MB", "kB", "B"}) {
		if(amount >= 1) break;
		amount *= 1000;
		unit = smaller;
	}
	std::ostringstream text;
	text << std::fixed << std::setprecision(1) << amount << ' ' << unit;
	return text.str();
}

void printSettings(const char* program, const Namelist& nml, const IndexingData<double>& idxData) {
	std::cout << '\n' << std::boolalpha;
	std::cout << "Running program \"" << program << "\"\n";
#ifndef EMSPHINX_DESKTOP_PACKAGE
	std::cout << "\tCompiled From        : " << __FILE__ << '\n';
	std::cout << "\tGit Branch           : " << emsphinx::GitBranch << '\n';
#else
	std::cout << "\tDesktop edition      : " << EMSPHINX_DESKTOP_PACKAGE << '\n';
#endif
	std::cout << "\tCommit Hash          : " << emsphinx::GitHash << '\n';
	std::cout << "\tVersion String       : " << emsphinx::Version << '\n';
#if defined(EMSPHINX_USE_KOKKOS)
	std::cout << "\tKokkos Exec Space    : " << Kokkos::DefaultExecutionSpace::name() << '\n';
#endif
#if defined(EMSPHINX_USE_METAL)
	std::cout << "\tFFT Backend          : FFTW + optional Metal search\n";
#elif defined(EMSPHINX_USE_CUFFT)
	std::cout << "\tFFT Backend          : FFTW + optional cuFFT (set `EMSPHINX_USE_CUFFT=0` to disable)\n";
#else
	std::cout << "\tFFT Backend          : FFTW\n";
#endif
	std::cout << "\tCPU refinement       : " << (!nml.refine && idxData.pseudosymmetric.empty() ? "off" :
		emsphinx::runtimeOptions().tableRefine ? "reference table" : emsphinx::sphere::detail::refineName()) << '\n';
	const bool mixed = idxData.usesMixedSht();
	std::cout << "\tPattern SHT precision: " << (mixed ? "float" : "double") << '\n';
	if(!mixed && emsphinx::runtimeOptions().shtPrecision == emsphinx::ShtPrecision::Mixed) {
		std::cerr << "Mixed SHT requested but unavailable. Build with EMSPHINX_FFTW_F=ON to enable it.\n";
	}
	std::cout << '\n';
	std::cout << "Geometry\n";
	std::cout << "\tSample Tilt          : " << idxData.phases.front().getSig() << " degrees\n";
	std::cout << "\tScintillator Distance: " << idxData.geom.sDst << " microns\n";
	std::cout << "\tCamera Tilt          : " << idxData.geom.dTlt << " degrees\n";
	std::cout << "\tCamera               : " << nml.patDims[0] << " x " << nml.patDims[1] << " with " << idxData.geom.pX << " micron pixels\n";
	std::cout << "\tPattern Center       : " << idxData.geom.cX << ", " << idxData.geom.cY << " fractional pixels\n";
	std::cout << "\tCircular Mask        : " << idxData.geom.circ << "\n";
	std::cout << "\tVertical Flip        : " << idxData.geom.flip << "\n";
	std::cout << "\n";
	std::cout << "Indexing patterns from \"" << nml.patFile;
	if(!nml.patName.empty()) std::cout << ":/" << nml.patName;
	std::cout << "\"\n";
	std::cout << "\tScan Dimensions      : " << nml.scanDims[0] << " x " << nml.scanDims[1] << " pixels\n";
	std::cout << "\tScan Resolution      : " << nml.scanSteps[0] << " x " << nml.scanSteps[1]  << " microns\n";
	std::cout << "\tPattern bitdepth     : " << idxData.pat->pixBytes() * 8 << '\n';
	std::cout << "\tTotal Patterns       : " << idxData.pat->numPat() << '\n';
	std::cout << "\tPatterns Processed   : " << idxData.numIdx << '\n';
	std::cout << "\tPattern Records Read : " << idxData.numPatWork << '\n';
	std::cout << "\tAHE grid points      : " << nml.nRegions << '\n';
	std::cout << "\n";
	std::cout << "Against master pattern" << (idxData.phases.size() > 1 ? "s" : "") << ":\n";
	for(size_t i = 0; i < nml.masterFiles.size(); i++) {
		std::cout << "\tFile Name            : " << nml.masterFiles[i] << '\n';
		std::cout << "\tPoint Group          : " << idxData.phases[i].pointGroup().name() << '\n';
		std::cout << "\tZ Rotational Symmetry: " << static_cast<int>(idxData.phases[i].pointGroup().zRot()) << '\n';
		std::cout << "\tEquatorial Mirror    : " << (idxData.phases[i].pointGroup().zMirror() ? "yes" : "no") << '\n';
	}
	std::cout << "\n";
	std::cout << "Indexing with\n";
	std::cout << "\tBandwidth            : " << nml.bw << '\n';
	std::cout << "\tSide Length          : " << idxData.gridSide << '\n';
	const auto format = std::cout.flags();
	const auto precision = std::cout.precision(3);
	std::cout << std::fixed << "\tGrid Step            : " << 360.0 / idxData.gridSide << " degrees\n";
	for(size_t i = 0; i < idxData.sampling.size(); ++i) {
		const auto& s = idxData.sampling[i];
		const std::string group = idxData.phases[i].pointGroup().name();
		std::cout << "\tSearch Sampling      : " << s.equivalent() << " degrees equivalent (" << group << ", "
		          << s.offsets << " sample position" << (s.offsets > 1 ? "s" : "") << " per grid cell";
		if(s.irregular) std::cout << " + " << s.irregular << " at orientation-dependent positions";
		std::cout << ")\n";
		if(s.rejected) {
			const std::string& file = nml.masterFiles[i];
			std::ostringstream warning;
			warning << std::fixed << std::setprecision(2) << "warning: " << file.substr(file.find_last_of("/\\") + 1) << " doesn't have "
			        << s.rejected << " of the " << int(idxData.phases[i].pointGroup().numRotOps()) << " rotations of its point group " << group
			        << " (lowest normalized autocorrelation: " << s.similarity << ", expected at least " << emsphinx::symmetryThreshold
			        << "). The master pattern may be faulty, which can shift the orientations.\n";
			std::cerr << warning.str();
		}
	}
	std::cout.precision(precision);
	std::cout.flags(format);
	if(!nml.pSymFile.empty()) std::cout << "\tPseudosymmetry       : " << idxData.pseudosymmetric.size() << " rotations from \"" << nml.pSymFile << "\"\n";
	std::cout << "\tROI Mask             : " << ( !nml.roi.hasShape() ? "entire scan" : nml.roi.to_string() )<< '\n';
	std::cout << "\tThread Count         : " << idxData.threadCount << '\n';
	if(idxData.droppedThreads) {
		std::cerr << "warning: using " << idxData.threadCount << " of " << idxData.threadCount + idxData.droppedThreads
		          << " threads because each CPU search needs " << formatSearchMemory(idxData.searchGigabytes)
		          << ". Set EMSPHINX_MEMORY_GB to change the memory limit.\n";
	}
	if(idxData.workerMask)
		std::cout << "\tWorker CPU mask      : 0x" << std::hex << idxData.workerMask << std::dec << '\n';
	std::cout << "\tBatch Size           : " << idxData.batchSize << '\n';
	std::cout << std::endl;

}

void printProgress(const emsphinx::ebsd::IndexingProgress& progress) {
	std::cout << '\r';
	Timer::Timer::PrintSeconds(progress.seconds, std::cout);
	std::cout << " elapsed, " << std::fixed << std::setprecision(1) << progress.fraction() * 100 << "% complete, ";
	if(progress.completed) {
		Timer::Timer::PrintSeconds(progress.remaining(), std::cout);
		std::cout << " remaining   ";
	} else {
		std::cout << "estimating time remaining   ";
	}
	std::cout.flush();
}

void printProfile(const emsphinx::Indexer<double>::StageStats& st) {
	if(!st.enabled) return;
	const double staged = st.processSec + st.unprojSec + st.shtSec + st.corrSec + st.refineSec;
	std::cout << "Stage Profile (sum over worker threads)\n";
	std::cout << "\tcomputeHarmonics calls : " << st.harmCalls << '\n';
	std::cout << "\tcorrelate calls        : " << st.corrCalls << '\n';
	std::cout << "\trefine calls           : " << st.refineCalls << '\n';
	std::cout << "\tGPU batch searches     : " << st.batchCalls << '\n';
	std::cout << "\tclose calls            : " << st.closeCalls << " settled in double precision, " << st.repeatCalls << " by a complete search\n";
	std::cout << "\tprocess sec            : " << st.processSec << '\n';
	std::cout << "\tunproject sec          : " << st.unprojSec << '\n';
	std::cout << "\tSHT sec                : " << st.shtSec << '\n';
	std::cout << "\tcorrelate sec          : " << st.corrSec << '\n';
	std::cout << "\trefine sec             : " << st.refineSec << '\n';
	std::cout << "\ttotal staged sec       : " << staged << '\n';
	if(staged > 0) {
		std::cout << "\tSHT share              : " << (100.0 * st.shtSec / staged) << "%\n";
		std::cout << "\tunproject+process share: " << (100.0 * (st.processSec + st.unprojSec) / staged) << "%\n";
		std::cout << "\tcorrelate+refine share : " << (100.0 * (st.corrSec + st.refineSec) / staged) << "%\n";
	}
}

// Fit the pattern center and print the line to use in the namelist.
void fitPatternCenter(const Namelist& nml, const std::string& settings) {
	emsphinx::ebsd::FitOptions options;
	options.progress = [](double fraction) {
		std::cerr << "\rfitting the pattern center: " << std::fixed << std::setprecision(0) << fraction * 100 << "%   " << std::flush;
	};
	const auto fit = emsphinx::ebsd::fitPatternCenter(nml, options);
	std::cerr << '\n';
	std::cout << "Fitted " << fit.patterns << " patterns at bandwidth " << fit.bandwidth << '\n';
	if(!fit.startScore) std::cout << "Starting score unavailable. None of the fitted patterns matched at the start.\n";
	else if(fit.compared < fit.patterns) std::cout << "Both mean scores use the same " << fit.compared << " patterns.\n";
	auto print = [](const char* name, const double* v, std::optional<double> score = std::nullopt) {
		std::cout << '\t' << name << std::defaultfloat << std::setprecision(6);
		for(int i = 0; i < 3; ++i) std::cout << std::setw(12) << v[i];
		if(score) std::cout << "    mean score " << std::fixed << std::setprecision(4) << *score;
		std::cout << '\n';
	};
	print("start         ", nml.pctr, fit.startScore);
	print("fit           ", fit.center.data(), fit.score);
	print("standard error", fit.error.data());
	if(fit.score < emsphinx::ebsd::poorFit) {
		std::cerr << "\nwarning: the patterns match the master pattern poorly, so this pattern center may be wrong.\n"
		          << "If the scan has other phases, list all of their files in masterfile, or select an area of one phase with roimask.\n";
	}
	std::cout << "\nTo use the fitted pattern center, set in " << settings.substr(settings.find_last_of("/\\") + 1) << ":\n"
	          << " pctr = " << std::defaultfloat << std::setprecision(8) << fit.center[0] << ", " << fit.center[1] << ", " << fit.center[2] << ",\n";
}

} // namespace

int main(int argc, char* argv[]) {
	try {
		if(argc == 2 && std::string(argv[1]) == "--version") {
			std::cout << "IndexEBSD " << emsphinx::Version
#ifdef EMSPHINX_USE_METAL
			          << " Metal\n";
#elif defined(EMSPHINX_USE_CUFFT)
			          << " CUDA\n";
#else
			          << " CPU\n";
#endif
			return EXIT_SUCCESS;
		}
#if defined(EMSPHINX_USE_METAL) || (defined(EMSPHINX_DESKTOP_PACKAGE) && defined(EMSPHINX_USE_CUFFT))
		ex_set_default_env("EMSPHINX_GPU_COMPUTE", "1");
#endif
		emsphinx::Runtime runtime(argc, argv);
		const bool fit = argc == 3 && std::string(argv[1]) == "--fit";
		if(argc != 2 && !fit) {
			std::cout << "usage: " << argv[0] << " input.nml\n"
			          << "       " << argv[0] << " --fit input.nml  (fit the pattern center)\n"
			          << "       " << argv[0] << " -t  (generate IndexEBSD.nml)\n"
			          << "       " << argv[0] << " --version\n";
			return EXIT_FAILURE;
		}

		const std::string path(argv[argc - 1]);
		Namelist nml;
		if(path == "-t") {
			if(std::filesystem::exists("IndexEBSD.nml")) throw std::runtime_error("IndexEBSD.nml already exists");
			nml.defaults();
			emsphinx::io::OutputFiles::write("IndexEBSD.nml", {}, [&](auto& out) {out << nml.to_string();});
			return EXIT_SUCCESS;
		}

		std::ifstream input(path);
		if(!input) throw std::runtime_error("cannot open namelist " + path);
		const std::string contents((std::istreambuf_iterator<char>(input)), std::istreambuf_iterator<char>());
		const auto warning = nml.from_string(contents, {}, !fit);//a fit has no output file
		nml.namelistPath = path;
		if(!warning.empty()) std::cout << "warning: unused namelist parameters: " << warning << '\n';

		if(fit) {
			fitPatternCenter(nml, path);
			return EXIT_SUCCESS;
		}

		IndexingData<double> scan(nml);
		printSettings(argv[0], nml, scan);
		std::cerr << emsphinx::ebsd::pseudosymmetryWarning(nml, scan.phases, scan.risks, path);
		emsphinx::ebsd::RunOptions options;
		options.progress = printProgress;
		const auto result = scan.run(options);
		std::cout << '\n' << std::fixed << std::setprecision(3) << result.progress.seconds
		          << "s to index (" << result.progress.rate() << " pat/s)\n"
		          << result.matchSummary() << '\n';
		printProfile(scan.stageStats());
		return EXIT_SUCCESS;
	} catch(const H5::Exception& error) {
		std::cerr << error.getDetailMsg() << '\n';
	} catch(const std::exception& error) {
		std::cerr << error.what() << '\n';
	}
	return EXIT_FAILURE;
}
