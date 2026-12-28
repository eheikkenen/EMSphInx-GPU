// Generate best-match scans with a single controlled difference in the ROI.
#include "xtal/orientation_map.hpp"
#include <cstdint>
#include <cstdlib>
#include <fstream>

void writeScan(const char* path, double degrees = 0, int phase = 0,
               double metric = 0.8, double iq = 0.3) {
	xtal::OrientationMap<double> scan(3, 1);
	scan.phsList.resize(2);
	scan.phsList[0].name = "hexagonal";
	scan.phsList[0].pg = xtal::PointGroup("6/mmm");
	scan.phsList[1].name = "triclinic";
	scan.phase[0] = phase;
	scan.metric[0] = metric;
	scan.imQual[0] = iq;
	const double euler[] = {1.1, 1.5, 0.2 + degrees * std::acos(-1.0) / 180};
	xtal::eu2qu(euler, scan.qu[0].data());
	scan.qu[1] = scan.qu[2] = scan.qu[0];
	scan.phase[1] = 255; // Both scans have an unindexed point inside the ROI.
	scan.metric[2] = degrees; // A difference here must be ignored outside the ROI.

	emsphinx::io::writeHdf5(path, [&](H5::H5File& file) {
		auto nml = file.createGroup("NMLparameters").createGroup("IndexEBSD");
		const H5::StrType type(0, H5T_VARIABLE);
		nml.createDataSet("roimask", type, H5::DataSpace(H5S_SCALAR)).write(std::string("0,0,2,1"), type);
		scan.writeH5(file.createGroup("Scan 1"));
		scan.metric[0] = iq;
		scan.writeH5(file.createGroup("Scan 2"));
	});
	if(std::string(path) == "reference.h5") {
		const auto ctf = scan.toHKL();
		if(ctf.bc.size() != 3 || ctf.bc[0] != float(iq))
			throw std::runtime_error("missing CTF band contrast column");
		scan.write("reference.ctf");
	}
}


// Integer intensities keep the input independent of math libraries and CPUs.
// Shift three intersecting bands between successive detector patterns.
void writePatterns() {
	std::ofstream file("input data/synthetic β.up2", std::ios::binary);
	file.exceptions(std::ios::badbit | std::ios::failbit);
	const int32_t header[] = {1, 64, 64, 16};
	file.write(reinterpret_cast<const char*>(header), sizeof(header));
	for(int p = 0; p < 6; ++p) {
		for(int y = 0; y < 64; ++y) {
			for(int x = 0; x < 64; ++x) {
				const int a = std::abs(2*x - 3*y + 20 + 5*p);
				const int b = std::abs(4*x + y - 140 - 6*p);
				const int c = std::abs(x + 3*y - 116 + 3*p);
				const uint16_t pixel = 4000 + 37*x + 71*y + 16000/(1+a) + 21000/(1+b) + 13000/(1+c);
				file.write(reinterpret_cast<const char*>(&pixel), sizeof(pixel));
			}
		}
	}
}

// Stored Euler angles (radians), normalized score and IQ from Windows FFTW
// with double precision. These are regression values for synthetic input. The
// bands don't belong to a crystal, so no orientation is the right one, and a
// small change to the projection can lead to a completely different match.
void writeIndexReference() {
	const double expected[][5] = {
		{3.65072870255,  1.05374550819, 4.78619194031, 0.409645318985, 0.735131263733},
		{0.464485108852, 2.44128274918, 3.40046477318, 0.367460876703, 0.742178320885},
		{0.474554926157, 2.42995905876, 3.39372181892, 0.353315114975, 0.748850822449},
		{5.66708993912,  1.63923299313, 2.87447047234, 0.407497376204, 0.749007642269},
		{6.23952865601,  2.06902289391, 3.88251519203, 0.4021294415,   0.74293833971},
		{6.21917581558,  2.0492181778,  5.46936702728, 0.429655045271, 0.7307908535}
	};
	xtal::OrientationMap<double> scan(3, 2);
	scan.phsList.resize(1);
	scan.phsList[0].name.clear(); // The bundled nickel master has an empty material name.
	scan.phsList[0].pg = xtal::PointGroup("m3m");
	for(size_t i = 0; i < 6; ++i) {
		scan.phase[i] = 0;
		xtal::eu2qu(expected[i], scan.qu[i].data());
		scan.metric[i] = expected[i][3];
		scan.imQual[i] = expected[i][4];
	}
	emsphinx::io::writeHdf5("reference.h5", [&](H5::H5File& file) {
		file.createGroup("NMLparameters").createGroup("IndexEBSD");
		scan.writeH5(file.createGroup("Scan 1"));
	});
}

int main(int argc, char** argv) {
	if(argc == 2 && std::string(argv[1]) == "--index") {
		writePatterns();
		writeIndexReference();
		return 0;
	}
	writeScan("reference.h5");
	writeScan("equivalent.h5", 60);
	writeScan("rotated.h5", 30);
	writeScan("phase.h5", 0, 1);
	writeScan("missing.h5", 0, 255);
	writeScan("invalid.h5", 0, 2);
	writeScan("metric.h5", 0, 0, 0.7);
	writeScan("iq.h5", 0, 0, 0.8, 0.2);
}
