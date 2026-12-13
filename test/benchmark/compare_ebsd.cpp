// Compare a ranked match from two EMSphInx IndexEBSD outputs.
#include <H5Cpp.h>
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <vector>

#include "idx/roi.h"
#include "xtal/symmetry.hpp"

namespace {
// IndexEBSD uses phase -1 for missing matches and stores Phase as uint8.
constexpr unsigned unindexed = 255;

H5::DataSet dataset(const H5::Group& group, const std::string& name, size_t n) {
	auto data = group.openDataSet(name);
	if(data.getSpace().getSimpleExtentNpoints() != static_cast<hssize_t>(n))
		throw std::runtime_error("unexpected element count for " + name);
	return data;
}

int integer(const H5::Group& group, const std::string& name) {
	int value;
	dataset(group, name, 1).read(&value, H5::PredType::NATIVE_INT);
	return value;
}

std::string stringValue(const H5::Group& group, const std::string& name) {
	std::string value;
	dataset(group, name, 1).read(value, H5::StrType(0, H5T_VARIABLE));
	return value;
}

std::vector<double> field(const H5::Group& group, const std::string& name, size_t n) {
	auto data = dataset(group, name, n);
	if(data.getSpace().getSimpleExtentNdims() != 1)
		throw std::runtime_error("expected flat array for " + name);
	std::vector<double> values(n);
	data.read(values.data(), H5::PredType::NATIVE_DOUBLE);
	for(double v : values)
		if(!std::isfinite(v)) throw std::runtime_error("nonfinite value in " + name);
	return values;
}

struct Scan {
	int width, height;
	std::vector<xtal::PointGroup> groups;
	std::vector<std::string> materials;
	std::vector<char> mask;
	std::vector<double> phase, phi1, phi, phi2, metric, iq;

	Scan(const char* path, const std::string& rank) {
		H5::H5File file(path, H5F_ACC_RDONLY);
		auto scan = file.openGroup("Scan " + rank + "/EBSD");
		auto header = scan.openGroup("Header");
		width = integer(header, "nColumns");
		height = integer(header, "nRows");
		if(width <= 0 || height <= 0) throw std::runtime_error("invalid scan dimensions");
		const size_t n = size_t(width) * height;
		auto phases = header.openGroup("Phase");
		const auto count = phases.getNumObjs();
		if(!count || count > unindexed) throw std::runtime_error("invalid phase count");
		for(size_t i = 1; i <= count; ++i) {
			auto entry = phases.openGroup(std::to_string(i));
			const int symmetry = integer(entry, "Symmetry");
			if(symmetry < 1 || symmetry > 255) throw std::runtime_error("invalid symmetry");
			groups.push_back(xtal::PointGroup::FromTSL(symmetry));
			materials.push_back(stringValue(entry, "MaterialName"));
		}

		// OrientationMap::read expects CI, but IndexEBSD writes Metric.
		auto data = scan.openGroup("Data");
		phase = field(data, "Phase", n);
		for(double id : phase)
			if(id != unindexed && (id < 0 || id >= count || std::floor(id) != id))
				throw std::runtime_error("invalid phase index");
		phi1 = field(data, "Phi1", n);
		phi  = field(data, "Phi", n);
		phi2 = field(data, "Phi2", n);
		metric = field(data, "Metric", n);
		iq = field(data, "IQ", n);

		// Match IndexEBSD's full-scan fallback when the mask selects no points.
		emsphinx::RoiSelection roi;
		auto parameters = file.openGroup("NMLparameters/IndexEBSD");
		if(parameters.nameExists("roimask")) {
			const auto selection = stringValue(parameters, "roimask");
			// RoiSelection assumes a nonempty polygon has a first coordinate.
			if(!selection.empty()) {
				std::istringstream coordinates(selection);
				if(coordinates.peek() == 'i') coordinates.get();
				if(coordinates.peek() == 'e') coordinates.get();
				int first;
				if(!(coordinates >> first)) throw std::runtime_error("invalid ROI");
			}
			roi.from_string(selection);
		}
		mask = roi.buildMask(width, height);
		if(std::count(mask.begin(), mask.end(), 1) == 0)
			std::fill(mask.begin(), mask.end(), 1);
	}

	void orientation(size_t i, double* q) const {
		const double euler[] = {phi1[i], phi[i], phi2[i]};
		xtal::eu2qu(euler, q);
	}
};

struct Differences {
	double tolerance;
	double maximum = 0, sum = 0;
	size_t failures = 0, count = 0;

	void add(double delta) {
		if(!std::isfinite(delta)) throw std::runtime_error("nonfinite difference");
		maximum = std::max(maximum, delta);
		sum += delta;
		++count;
		if(delta > tolerance) ++failures;
	}

	void report(const char* key) const {
		std::cout << ",\"" << key << "\":{\"tolerance\":" << tolerance
		          << ",\"count\":" << count << ",\"mean\":" << (count ? sum/count : 0)
		          << ",\"max\":" << maximum << ",\"failures\":" << failures << "}";
	}
};

int compare(const Scan& ref, const Scan& candidate, bool points) {
	if(ref.width != candidate.width || ref.height != candidate.height || ref.mask != candidate.mask)
		throw std::runtime_error("scan dimensions or ROI differ");
	if(ref.groups != candidate.groups || ref.materials != candidate.materials)
		throw std::runtime_error("phase definitions differ");

	// Strict per-point regression limits for normalized indexing. Allow float
	// rounding and small refinement changes without averaging away outliers.
	Differences degrees{0.01}, metric{1e-5}, iq{1e-5};
	size_t phaseMismatches = 0, refMissing = 0, candidateMissing = 0;
	// Optional CSV for comparing bandwidths. A missing match or changed
	// phase has no comparable orientation, so its angle field stays empty.
	if(points) {
		std::cout << std::setprecision(10)
		          << "x,y,reference_phase,candidate_phase,reference_score,candidate_score,angle_deg\n";
	}
	for(size_t i = 0; i < ref.mask.size(); ++i) {
		if(!ref.mask[i]) continue;
		metric.add(std::abs(ref.metric[i] - candidate.metric[i]));
		iq.add(std::abs(ref.iq[i] - candidate.iq[i]));
		if(ref.phase[i] == unindexed) ++refMissing;
		if(candidate.phase[i] == unindexed) ++candidateMissing;
		if(points) {
			std::cout << i % ref.width << ',' << i / ref.width << ','
			          << ref.phase[i] << ',' << candidate.phase[i] << ','
			          << ref.metric[i] << ',' << candidate.metric[i] << ',';
		}
		if(ref.phase[i] != candidate.phase[i]) ++phaseMismatches;
		else if(ref.phase[i] != unindexed) {
			double q1[4], q2[4], dis[4];
			ref.orientation(i, q1);
			candidate.orientation(i, q2);
			ref.groups[size_t(ref.phase[i])].disoQu(q1, q2, dis);
			const double sine = std::hypot(dis[1], dis[2], dis[3]);
			const double angle = 360.0 / std::acos(-1.0) * std::atan2(sine, std::abs(dis[0]));
			degrees.add(angle);
			if(points) std::cout << angle;
		}
		if(points) std::cout << '\n';
	}
	const bool pass = !(phaseMismatches || degrees.failures || metric.failures || iq.failures);
	if(points) return pass ? 0 : 1;
	std::cout << std::setprecision(10) << std::boolalpha << "{\"pass\":" << pass
	          << ",\"pixels\":" << metric.count << ",\"phase_mismatches\":" << phaseMismatches
	          << ",\"reference_unindexed\":" << refMissing << ",\"candidate_unindexed\":" << candidateMissing;
	degrees.report("disorientation_deg");
	metric.report("metric_abs");
	iq.report("iq_abs");
	std::cout << "}\n";
	return pass ? 0 : 1;
}
} // namespace

int main(int argc, char** argv) {
	H5::Exception::dontPrint();
	const bool points = argc > 3 && std::string(argv[argc - 1]) == "--points";
	if(points) --argc;
	try {
		if(argc != 3 && !(argc == 5 && std::string(argv[3]) == "--scan"))
			throw std::runtime_error("usage: compare_ebsd REFERENCE.h5 CANDIDATE.h5 [--scan RANK] [--points]");
		const std::string rank = argc == 5 ? argv[4] : "1";
		if(rank.empty() || rank.find_first_not_of("0123456789") != std::string::npos)
			throw std::runtime_error("invalid scan rank");
		const Scan ref(argv[1], rank), candidate(argv[2], rank);
		return compare(ref, candidate, points);
	} catch(const H5::Exception& e) {
		std::cerr << e.getDetailMsg() << '\n';
	} catch(const std::exception& e) {
		std::cerr << e.what() << '\n';
	}
	if(!points) std::cout << "{\"pass\":false,\"error\":\"invalid or incompatible input\"}\n";
	return 2;
}
