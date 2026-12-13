// Generate best-match scans with a single controlled difference in the ROI.
#include "xtal/orientation_map.hpp"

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

int main() {
	writeScan("reference.h5");
	writeScan("equivalent.h5", 60);
	writeScan("rotated.h5", 30);
	writeScan("phase.h5", 0, 1);
	writeScan("missing.h5", 0, 255);
	writeScan("invalid.h5", 0, 2);
	writeScan("metric.h5", 0, 0, 0.7);
	writeScan("iq.h5", 0, 0, 0.8, 0.2);
}
