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

#include <sstream>
#include <fstream>
#include <cmath>

#include "modality/ebsd/pattern.hpp"
#include "util/timer.hpp"
#include "util/output_files.hpp"
#include "H5Cpp.h"
#include "portability/runtime.hpp"

//@brief    : in place bin a pattern (without changing its type, result with be averaged)
//@param in : raw buffer holding pattern (of pixel type T)
//@param out: location to write output (cannot overlap with input)
//@param bin: binning factor
//@param w  : binned pattern width  (input width  is w * bin)
//@param h  : binned pattern height (input height is h * bin)
template <typename T>
void binAvg(T const* in, T* out, const size_t bin, const size_t w, const size_t h) {
	if(0 == bin){
		throw std::runtime_error("bin factor must be positive");
	} else if(1 == bin) {
		std::copy(in, in + w * h, out);
		// std::transform(in, in + w * h, out, [](const T& i){return (float)i;});//handle trivial case
	} else {
		std::vector<double> row(w);//space large enough to hold a single row
		for(size_t j = 0; j < h; j++) {//loop over output rows
			std::fill(row.begin(), row.end(), 0.0);//initialize output with zero
			for(size_t k = 0; k < bin; k++) {//loop over input rows associated with this output row
				for(size_t i = 0; i < w; i++) {//loop over output columns
					row[i] += std::accumulate(in, in + bin, 0.0);
					in += bin;
				}
			}
			std::for_each(row.begin(), row.end(), [bin](double& v){v /= bin * bin;});//convert from sum to average
			if(std::is_integral<T>::value) std::for_each(row.begin(), row.end(), [](double& v){v = std::round(v);});//round to nearest int if needed
			for(size_t i = 0; i < w; i++) out[i] = (T)row[i];//convert back to T
			out += w;
		}
	}
}

// Keep one pattern in memory and write it at its scan position. The source
// vendor tells IndexEBSD how to interpret the original detector row order.
template<typename Pixel>
void copyPatterns(const emsphinx::ebsd::PatternFile& pats, size_t binning,
                  H5::DataSet& dataset, const H5::DataType& type) {
	const size_t w = pats.width() / binning, h = pats.height() / binning;
	const hsize_t count[] = {1, h, w};
	const H5::DataSpace memory(3, count);
	auto space = dataset.getSpace();
	std::vector<Pixel> input(pats.numPix()), reduced(binning == 1 ? 0 : w * h);
	for(size_t i = 0; i < pats.numPat(); ++i) {
		const auto indices = pats.extract(reinterpret_cast<char*>(input.data()), 1);
		if(indices.size() != 1) throw std::runtime_error("incomplete pattern data");
		const hsize_t start[] = {indices[0], 0, 0};
		space.selectHyperslab(H5S_SELECT_SET, count, start);
		if(binning != 1) binAvg(input.data(), reduced.data(), binning, w, h);
		dataset.write(binning == 1 ? input.data() : reduced.data(), type, memory, space);
	}
}

int main(int argc, char *argv[]) try {
	emsphinx::Runtime runtime(argc, argv);

	//sanity check argument count
	if(!(3 == argc || 4 == argc)) {
		std::cout << "usage: " << argv[0] << " inputFile outputFile [binning]\n";
		std::cout << "\tinputFile  - pattern file to read (*.up1, *.up2, or *.ebsp)\n";
		std::cout << "\toutputFile - output HDF5 file (use patdset = 'patterns')\n";
		std::cout << "\tbinning    - [optional] binning size (must evenly divide into pattern size)\n";
		return EXIT_FAILURE;
	}

	//prase arguments
	size_t binning = 1;
	std::string inputFile (argv[1]);
	std::string outputFile(argv[2]);
	if(argc == 4) {
		if(!(std::istringstream(argv[3]) >> binning)) {
			std::cout << "couldn't parse binning from 3rd argument `" << argv[3] << "'\n";
			return EXIT_FAILURE;
		}
	}

	//sanity check binning size
	if(0 == binning) {//dont % 0
		std::cout << "binning must be a positive\n";
		return EXIT_FAILURE;
	}

	//attempt to open pattern file (handles format via extension)
	Timer::Timer t;
	std::shared_ptr<emsphinx::ebsd::PatternFile> pats = emsphinx::ebsd::PatternFile::Read(inputFile);
	if(emsphinx::ImageSource::Bits::UNK == pats->pixelType()) {
		std::cout << "unknown pixel type\n";
		return EXIT_FAILURE;
	}

	//now print some info
	std::cout << "found " << pats->numPat() << " patterns in " << inputFile << ":\n";
	std::cout << "\twidth : " << pats->width () << '\n';
	std::cout << "\theight: " << pats->height() << '\n';
	std::cout << "\ttype  : ";
	switch(pats->pixelType()) {
		case emsphinx::ImageSource::Bits::U8 : std::cout << "8 bit\n"  ; break;
		case emsphinx::ImageSource::Bits::U16: std::cout << "16 bit\n" ; break;
		case emsphinx::ImageSource::Bits::F32: std::cout << "float\n"  ; break;
		case emsphinx::ImageSource::Bits::UNK: // intentional fall through
		default: throw std::logic_error("unknown pixel type");
	}
	std::cout << "\tbytes : " << pats->imBytes() << "\n";
	double mb = double(pats->imBytes() * pats->numPat()) / (1024*1024);
	std::cout << "total size: ";
	if(mb > 1024) {
		std::cout << mb / 1024 << " GB\n";
	} else {
		std::cout << mb        << " MB\n";
	}

	//make sure our binning is valid
	if(0 != (pats->width() % binning) || 0 != (pats->height() % binning)) {
		std::cout << "binning doesn't evenly divide pattern size\n";
		return EXIT_FAILURE;
	}

	std::cout << t.poll() << "s to parse pattern file\n";

	//build up data type and space
	H5::DataType dType;
	switch(pats->pixelType()) {//determine data set type
		case emsphinx::ImageSource::Bits::U8 : dType = H5::PredType::NATIVE_UINT8 ; break;
		case emsphinx::ImageSource::Bits::U16: dType = H5::PredType::NATIVE_UINT16; break;
		case emsphinx::ImageSource::Bits::F32: dType = H5::PredType::NATIVE_FLOAT ; break;
		case emsphinx::ImageSource::Bits::UNK: // intentional fall through
		default: throw std::logic_error("unknown pixel type");
	}
	emsphinx::io::OutputFiles outputs;
	const auto staged = outputs.add(outputFile, {inputFile});
	const hsize_t dims[] = {pats->numPat(), pats->height() / binning, pats->width() / binning};
	H5::H5File hf(staged, H5F_ACC_TRUNC);
	{
		const std::string vendor = emsphinx::ebsd::detail::getFileExt(inputFile) == "ebsp" ? "Oxford" : "EDAX";
		const H5::StrType text(0, H5T_VARIABLE);
		hf.createDataSet("Manufacturer", text, H5::DataSpace(H5S_SCALAR)).write(vendor, text);
		H5::DSetCreatPropList props;
		props.setAllocTime(H5D_ALLOC_TIME_EARLY);
		auto dataset = hf.createDataSet("patterns", dType, H5::DataSpace(3, dims), props);
		switch(pats->pixelType()) {
			case emsphinx::ImageSource::Bits::U8:  copyPatterns<uint8_t >(*pats, binning, dataset, dType); break;
			case emsphinx::ImageSource::Bits::U16: copyPatterns<uint16_t>(*pats, binning, dataset, dType); break;
			case emsphinx::ImageSource::Bits::F32: copyPatterns<float   >(*pats, binning, dataset, dType); break;
			default: throw std::logic_error("unknown pixel type");
		}
	}
	hf.flush(H5F_SCOPE_GLOBAL);
	hf.close();
	outputs.publish();
	std::cout << t.poll() << "s to repack patterns\n";
	return EXIT_SUCCESS;
} catch(const H5::Exception& error) {
	std::cerr << error.getDetailMsg() << '\n';
	return EXIT_FAILURE;
} catch(const std::exception& error) {
	std::cerr << error.what() << '\n';
	return EXIT_FAILURE;
}
