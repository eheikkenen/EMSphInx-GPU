#include "modality/ebsd/pattern.hpp"
#include "modality/ebsd/nml.hpp"
#include <array>
#include <cmath>
#include <iostream>

namespace {
using emsphinx::ebsd::PatternFile;
using Bits = PatternFile::Bits;

void check(bool ok, const char* message) {
	if(!ok) throw std::runtime_error(message);
}

template<class F> void expectError(F f) {
	try { f(); }
	catch(const std::runtime_error&) { return; }
	throw std::runtime_error("invalid input accepted");
}

// Read the three patterns, of two pixels each, one at a time and out of order.
template<class T>
void checkSingles(const PatternFile& file, const std::array<T, 6>& pixels) {
	for(size_t i : {2, 0, 1, 1}) {
		T single[2]{};
		file.read(reinterpret_cast<char*>(single), i);
		check(single[0] == pixels[2 * i] && single[1] == pixels[2 * i + 1], "read the wrong pattern");
	}
	expectError([&] { char out[16]; file.read(out, 3); });
}

template<class T>
void checkHdf5(const H5::PredType& type, Bits bits, T value, bool chunked) {
	const char* path = "patterns.h5";
	const std::array<T, 6> pixels{0, 1, value, 3, 4, 5};
	{
		H5::H5File file(path, H5F_ACC_TRUNC);
		H5::StrType text(H5::PredType::C_S1, 5);
		file.createDataSet("Manufacturer", text, H5::DataSpace(H5S_SCALAR)).write("EDAX", text);
		hsize_t dims[] = {3, 1, 2}, chunk[] = {1, 1, 2};
		H5::DSetCreatPropList props;
		if(chunked) props.setChunk(3, chunk);
		file.createDataSet("Images", type, H5::DataSpace(3, dims), props).write(pixels.data(), type);
	}
	int w, h;
	Bits reported;
	uint64_t n;
	check(PatternFile::GetFileDims(path, w, h, reported, n, "Images") && w == 2 && h == 1 &&
	      n == 3 && reported == bits, "invalid HDF5 metadata");
	const auto file = PatternFile::Read(path, "Images");
	check(file->pixelType() == bits && file->flipY(), "invalid HDF5 pixel type or flip");
	checkSingles<T>(*file, pixels);
	std::array<T, 6> out{};
	check(file->extract(reinterpret_cast<char*>(out.data()), 2) == std::vector<size_t>{0, 1}, "first batch");
	check(file->extract(reinterpret_cast<char*>(out.data() + 4), 2) == std::vector<size_t>{2}, "last batch");
	check(file->extract(nullptr, 1).empty() && out == pixels, "HDF5 changed pixel values");
}

// Reading single patterns must not move the position of the next batch.
void checkAnyOrder() {
	const std::array<uint8_t, 6> pixels{1, 2, 3, 4, 5, 6};
	const int32_t header[] = {1, 2, 1, 16};
	{
		std::ofstream out("order.up1", std::ios::binary);
		out.write(reinterpret_cast<const char*>(header), sizeof(header));
		out.write(reinterpret_cast<const char*>(pixels.data()), pixels.size());
	}
	auto file = PatternFile::Read("order.up1");
	char batch[4];
	check(file->extract(batch, 1).size() == 1 && batch[0] == 1, "first UP pattern");
	checkSingles<uint8_t>(*file, pixels);
	check(file->extract(batch, 2) == std::vector<size_t>{1, 2} && batch[0] == 3 && batch[3] == 6, "single reads moved the next batch");
}

void checkNamelistRoundTrip() {
	emsphinx::ebsd::Namelist original, parsed;
	original.defaults();
	original.ipath = "my data/";
	original.patFile = "my data/scan.up2";
	original.masterFiles = {"my data/alpha.sht", "my data/beta.sht"};
	original.pSymFile = "my data/operators.txt";
	original.pctr[0] = std::nextafter(0.5, 1.0);
	original.scanSteps[1] = 1.0 / 3.0;
	parsed.from_string(original.to_string());
	check(parsed.patFile == original.patFile && parsed.masterFiles == original.masterFiles &&
	      parsed.pSymFile == original.pSymFile, "input folder was lost or repeated");
	check(parsed.pctr[0] == original.pctr[0] && parsed.scanSteps[1] == original.scanSteps[1],
	      "saving a namelist lost calibration precision");

	// Changes made after opening a file must reach the saved HDF5 settings.
	parsed.bw = 113;
	parsed.pctr[0] = 0.53;
	{
		H5::H5File output("edited.h5", H5F_ACC_TRUNC);
		parsed.writeFileHeader(output);
		auto settings = output.openGroup("NMLparameters/IndexEBSD");
		int bw;
		double center[3];
		settings.openDataSet("bw").read(&bw, H5::PredType::NATIVE_INT);
		settings.openDataSet("pctr").read(center, H5::PredType::NATIVE_DOUBLE);
		check(bw == parsed.bw && center[0] == parsed.pctr[0], "output retained settings from before the edit");
	}
	for(double distance : {0.0, -1.0, std::numeric_limits<double>::quiet_NaN()}) {
		auto bad = original;
		bad.pctr[2] = distance;
		expectError([&] { bad.sanityCheck(); });
		expectError([&] { bad.sanityCheck(false); });
	}
	for(const char* key : {"ipath", "psymfile", "vendorfile"}) {
		auto invalid = original.to_string();
		const auto start = invalid.find(std::string(" ") + key + " ");
		check(start != std::string::npos, "missing optional field");
		invalid.replace(start, invalid.find('\n', start) - start, std::string(" ") + key + " = 1,");
		expectError([&] { parsed.from_string(invalid); });
	}
	emsphinx::RoiSelection roi;
	check(roi.indexMask(3, 2) == std::vector<char>(6, 1), "empty ROI must index everything");
	for(const char* mask : {"10,10,2,2", "i0,0,3,2", "0,0,0,1", "i", "text", "0,0,1,1,abc"})
		expectError([&] { roi.from_string(mask); roi.indexMask(3, 2); });

	// Fitting the pattern center needs no output file, indexing does.
	const auto complete = original.to_string();
	const auto output = complete.find(" datafile ");
	check(output != std::string::npos, "missing output file");
	for(const char* line : {"", " datafile = '',"}) {
		auto settings = complete;
		settings.replace(output, settings.find('\n', output) - output, line);
		parsed.from_string(settings, {}, false);
		check(parsed.dataFile.empty() && parsed.patFile == original.patFile, "wrong settings without an output file");
		expectError([&] { parsed.from_string(settings); });
	}

	// File access errors must reach the caller, not be misreported as bad numeric dimensions.
	auto text = original.to_string();
	const auto dims = text.find(" scandims ");
	check(dims != std::string::npos, "missing scan dimensions");
	text.replace(dims, text.find('\n', dims) - dims, " scandims = 'source.ang',");
	try {
		parsed.from_string(text, [](auto& scan) -> bool {
			check(scan.scanFile == "my data/source.ang", "scan path not resolved");
			throw std::runtime_error("scan access denied");
		});
		throw std::runtime_error("ignored scan access failure");
	} catch(const std::runtime_error& error) {
		check(std::string(error.what()) == "scan access denied", "lost scan access error");
	}

	// Opening a namelist must work before the pattern volume is accessible.
	for(const char* path : {"my data/scan.H5", "my data/scan.hdf", "my data/scan.HdF5"}) {
		original.patFile = path;
		original.patName = "Scan 1/EBSD/Data/Pattern";
		parsed.from_string(original.to_string());
		check(parsed.patFile == path && parsed.patName == original.patName,
		      "opening a namelist lost the dataset of an unavailable pattern file");
	}
}

void checkStreams() {
	{
		const int32_t legacy[] = {4, 1, 0x12345678, 0};
		std::ofstream("legacy.up2", std::ios::binary).write(reinterpret_cast<const char*>(legacy), sizeof(legacy));
		auto file = PatternFile::Read("legacy.up2");
		int32_t pixels[2]{};
		check(file->numPat() == 1 && file->extract(reinterpret_cast<char*>(pixels), 1).size() == 1 &&
		      pixels[0] == legacy[2], "legacy UP data offset");
	}
	const char* path = "patterns.up2";
	auto header = [&](int32_t width, int32_t offset) {
		const int32_t fields[] = {1, width, 1, offset};
		std::ofstream(path, std::ios::binary).write(reinterpret_cast<const char*>(fields), sizeof(fields));
	};
	header(2, 99);
	expectError([&] { PatternFile::Read(path); });
	header(0, 16);
	expectError([&] { PatternFile::Read(path); });
	header(2, 16);
	const uint16_t values[] = {1500, 64000};
	std::ofstream(path, std::ios::binary | std::ios::app).write(reinterpret_cast<const char*>(values), sizeof(values));
	auto file = PatternFile::Read(path);
	uint16_t out[2]{};
	check(file->numPat() == 1 && file->flipY(), "invalid UP metadata");
	check(file->extract(reinterpret_cast<char*>(out), 2).size() == 1 &&
	      out[0] == values[0] && out[1] == values[1], "UP pixels changed");
	file->setNum(2); // Simulate a file that ended before the final record.
	expectError([&] { file->extract(reinterpret_cast<char*>(out), 1); });
	emsphinx::ebsd::BufferedPatternFile buffer;
	buffer.setShape(2, 1, Bits::U8);
	buffer.setNum(1);
	buffer.allocate();
	buffer.data()[0] = 'x';
	char copy[2];
	check(buffer.extract(copy, 1).size() == 1 && copy[0] == 'x' && buffer.extract(copy, 1).empty(),
	      "buffered pattern cursor");
}
}

int main() {
	H5::Exception::dontPrint();
	try {
		for(bool chunked : {false, true}) {
			checkHdf5<uint8_t>(H5::PredType::NATIVE_UINT8, Bits::U8, 200, chunked);
			checkHdf5<uint16_t>(H5::PredType::NATIVE_UINT16, Bits::U16, 61000, chunked);
			checkHdf5<float>(H5::PredType::NATIVE_FLOAT, Bits::F32, -0.125f, chunked);
		}
		checkStreams();
		checkAnyOrder();
		checkNamelistRoundTrip();
	} catch(const H5::Exception& e) {
		std::cerr << e.getDetailMsg() << '\n';
		return 1;
	} catch(const std::exception& e) {
		std::cerr << e.what() << '\n';
		return 1;
	}
}
