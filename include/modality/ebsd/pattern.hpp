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

#ifndef _EBSD_PATTERN_H_
#define _EBSD_PATTERN_H_

#include <algorithm>
#include <cstdio>
#include <fstream>
#include <limits>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <H5Cpp.h>
#include "util/sysnames.hpp"
#include "util/bmp.hpp"
#include <vector>
#include <string>
#include <istream>
#include <mutex>

#include "idx/base.hpp"

namespace emsphinx {

	namespace ebsd {

		//@brief: abstract base class to hold patterns for indexing
		class PatternFile : public ImageSource {
			public:
		
				//@brief : get patterns held in file
				//@return: number of patterns
				size_t numPat() const {return num;}

				//@brief : check if the patterns need to be vertically flipped
				//@return: true/false if the patterns do/don't need to be flipped
				bool flipY() const {return flp;}

				//@brief   : set pattern shape
				//@param px: width of pattern in pixels
				//@param py: height of pattern in pixels
				//@param bt: bit depth of pixels
				void setShape(const size_t px, const size_t py, const Bits bt);

				//@brief   : set number of patterns
				//@param np: width of pattern in pixels
				void setNum(const size_t np) {num = np;}

				// Number of physical records needed to reach every selected pixel.
				virtual size_t readCount(const std::vector<char>& mask) const {
					size_t end = std::min(numPat(), mask.size());
					while(end && !mask[end - 1]) --end;
					return end;
				}

				//@brief    : extract the next batch of patterns into a buffer
				//@param out: location to write
				//@param cnt: maximum number of patterns to extract
				//@return   : vector of the indices of each pattern extracted (e.g. {0,2,1,3} for the first 4 patterns but out of order)
				//@note     : implementations should be thread safe (only for other extract calls)
				virtual std::vector<size_t> extract(char * const out, const size_t cnt) const = 0;

				//@brief    : read a single pattern without reading the ones before it
				//@param out: location to write
				//@param i  : index of the pattern
				//@note     : don't mix this with extract, they can share one position in the file
				virtual void read(char * const out, const size_t i) const = 0;

				//@brief     : get pattern info from a file without reading entire thing
				//@param name: file name to get info from
				//@param w   : location to write width  (-1 if the file have width  information)
				//@param h   : location to write height (-1 if the file have height information)
				//@param bit : location to write bitdepth
				//@param num : location to write number (or file size in bytes if width/height are unknown)
				//@param aux : pattern file path for h5 files
				//@return    : true if the file can be read (based on extension), false otherwise
				static bool GetFileDims(const std::string name, int& w, int& h, Bits& bit, uint64_t& num, std::string aux = "");

				//@brief     : read experimental patterns from a file
				//@param name: name of pattern file to read (appropriate reader will be selected from the file name)
				//@param aux : auxiliary information (for hdf5 datasets this is the path to the dataset)
				//@param px  : width of patterns in pixels (0 to determine automatically)
				//@param py  : height of patterns in pixels (0 to determine automatically)
				//@return    : shared pointer to a pattern file
				static std::shared_ptr<PatternFile> Read(const std::string name, const std::string aux = "", const size_t px = 0, const size_t py = 0);

				//@brief     : search an h5 file for pattern datasets
				//@param name: name of pattern file to check (must be hdf5 type)
				//@return    : paths to suitable datasets (empty if none found), these are suitable for the 'aux' argument of the Read function
				static std::vector<std::string> SearchH5(const std::string name);

				//@brief     : get the vendor string from an hdf file
				//@param name: file to get vendor string from
				//@return    : vendor string or "" if none were found
				static std::string GetVendor(std::string name);

				//@brief    : read experimental patterns from individual image files
				//@param fmt: expression of pattern files to read (used with printf formatting to create files)
				//@param px : width of scan (how many patterns)
				//@param py : height of scan (how many patterns)
				//@return   : shared pointer to a pattern file
				static std::shared_ptr<PatternFile> FromImages(const std::string fmt, const size_t px, const size_t py);

			protected:
				size_t num = 0;
				bool flp = false;
				mutable std::mutex mut;
		};

		// All ordered formats share the same cursor. Advance only after the
		// complete batch has been read, including a short final batch.
		class SequentialPatternFile : public PatternFile {
			mutable size_t next = 0;
			virtual void readBatch(char* out, size_t first, size_t count) const = 0;

			public:
				std::vector<size_t> extract(char* out, size_t count) const final {
					std::lock_guard<std::mutex> lock(mut);
					if(!count || next >= num) return {};
					count = std::min(count, num - next);
					if(!imBytes() || count > std::numeric_limits<size_t>::max() / imBytes())
						throw std::runtime_error("invalid pattern batch size");
					std::vector<size_t> indices(count);
					std::iota(indices.begin(), indices.end(), next);
					readBatch(out, next, count);
					next += count;
					return indices;
				}

				void read(char* out, size_t i) const final {
					std::lock_guard<std::mutex> lock(mut);
					if(i >= num) throw std::runtime_error("pattern index out of range");
					readBatch(out, i, 1);
				}
		};

		class BufferedPatternFile : public SequentialPatternFile {
			std::vector<char> buffer;

			void readBatch(char* out, size_t first, size_t count) const override {
				if(num > buffer.size() / imBytes()) throw std::runtime_error("incomplete pattern buffer");
				std::copy_n(buffer.data() + first * imBytes(), count * imBytes(), out);
			}

			public:
				void allocate() {
					if(!imBytes() || num > buffer.max_size() / imBytes()) throw std::runtime_error("invalid pattern buffer size");
					buffer.resize(imBytes() * num);
				}
				char* data() {return buffer.data();}
		};

		// Raw and UP files are read from an owned stream, usually in order.
		class IfStreamedPatternFile : public SequentialPatternFile {
			mutable std::ifstream input;
			mutable size_t position = 0;//pattern at the current position of the stream
			std::streamoff begin = 0;//start of the first pattern

			void readBatch(char* out, size_t first, size_t count) const override {
				const size_t bytes = count * imBytes();
				if(first != position && !input.seekg(begin + std::streamoff(first) * std::streamoff(imBytes())))
					throw std::runtime_error("cannot find a pattern in the file");
				if(bytes > std::numeric_limits<std::streamsize>::max() ||
				   !input.read(out, static_cast<std::streamsize>(bytes)))
					throw std::runtime_error("incomplete pattern data");
				position = first + count;
			}

			public:
				IfStreamedPatternFile(const std::string& name, size_t width, size_t height, Bits type,
				                      int64_t offset, bool flip) : input(name, std::ios::binary | std::ios::ate) {
					setShape(width, height, type);
					const std::streamoff length = input.tellg();
					if(offset < 0 || length < offset || !input.seekg(offset))
						throw std::runtime_error("cannot read pattern data from " + name);
					begin = offset;
					num = (length - offset) / imBytes();
					flp = flip;
				}
		};

		namespace detail {
			inline ImageSource::Bits patternBits(const H5::DataType& type) {
				using Bits = ImageSource::Bits;
				if(type == H5::PredType::NATIVE_UINT8 ) return Bits::U8;
				if(type == H5::PredType::NATIVE_UINT16) return Bits::U16;
				if(type == H5::PredType::NATIVE_FLOAT ) return Bits::F32;
				throw std::runtime_error("only uint8, uint16, and float HDF5 patterns are supported");
			}

			// Let HDF5 handle both contiguous and chunked layouts. The dataset
			// keeps its file open. Only the requested patterns enter memory.
			class Hdf5PatternFile : public SequentialPatternFile {
				H5::DataSet data;
				H5::DataType type;

				void readBatch(char* out, size_t first, size_t count) const override {
					try {
						const hsize_t start[] = {first, 0, 0};
						const hsize_t shape[] = {count, height(), width()};
						auto space = data.getSpace();
						space.selectHyperslab(H5S_SELECT_SET, shape, start);
						data.read(out, type, H5::DataSpace(3, shape), space);
					} catch(const H5::Exception& e) {
						throw std::runtime_error("failed to read HDF5 patterns: " + e.getDetailMsg());
					}
				}

				public:
					Hdf5PatternFile(const H5::DataSet& source, const hsize_t* dims, bool flip)
						: data(source), type(data.getDataType()) {
						setShape(dims[2], dims[1], patternBits(type));
						num = dims[0];
						flp = flip;
					}
			};
		}

		//@brief: oxford has enough peculiarities that I've written a separate class for now (it may be worth generalizing the streamed pattern file interface to make this unnecessary)
		class OxfordPatternFile : public PatternFile {
			mutable std::ifstream                       ifs;//underlying file
			        std::vector<size_t>                 idx;//order of patterns in file (usually close to 0,1,2,3,... but not always)
			mutable std::vector<size_t>::const_iterator nxt;//next pattern to extract
			std::streamoff                              begin = 0;//start of the first pattern in the file
			std::streamoff                              block = 0;//bytes from one pattern to the next

			public:
				//@brief     : open an oxford pattern file and get order
				//@param name: name of file to map
				OxfordPatternFile(std::string name);

				size_t readCount(const std::vector<char>& mask) const override {
					// Physical order can differ from the logical scan order.
					size_t end = idx.size();
					while(end && (idx[end - 1] >= mask.size() || !mask[idx[end - 1]])) --end;
					return end;
				}

				//@brief    : extract the next batch of patterns into a buffer
				//@param out: location to write
				//@param cnt: maximum number of patterns to extract
				//@return   : vector of the indices of each pattern extracted (e.g. {0,2,1,3} for the first 4 patterns but out of order)
				//@note     : implementations should be thread safe (only for other extract calls)
				std::vector<size_t> extract(char * const out, const size_t cnt) const override {return extract(out, cnt, NULL, NULL);}

				void read(char * const out, const size_t i) const override {
					{
						std::lock_guard<std::mutex> lock(mut);
						nxt = std::find(idx.cbegin(), idx.cend(), i);
						if(nxt == idx.cend()) throw std::runtime_error("pattern index out of range");
						if(!ifs.seekg(begin + (nxt - idx.cbegin()) * block)) throw std::runtime_error("cannot find a pattern in the file");
					}
					extract(out, 1);
				}

				//@brief    : extract the next batch of patterns into a buffer
				//@param out: location to write
				//@param cnt: maximum number of patterns to extract
				//@param vx : location to put x coordinates (or NULL to ignore coordinates)
				//@param vy : location to put y coordinates (or NULL to ignore coordinates)
				//@return   : vector of the indices of each pattern extracted (e.g. {0,2,1,3} for the first 4 patterns but out of order)
				//@note     : implementations should be thread safe (only for other extract calls)
				std::vector<size_t> extract(char * const out, const size_t cnt, std::vector<double>* vx, std::vector<double>* vy) const;
		};

	}//ebsd

}//emsphinx

////////////////////////////////////////////////////////////////////////
//                          Implementations                           //
////////////////////////////////////////////////////////////////////////

#include <cctype>
#include <sstream>
#include <stack>
#include <cmath>

namespace emsphinx {
	
	namespace ebsd {

		namespace detail {
			//@brief     : get the extension of a file name
			//@param name: file name to get extension of
			//@return    : extension (all lower case)
			std::string getFileExt(const std::string name) {
				size_t pos = name.find_last_of(".");//find the last '.' in the name
				if(std::string::npos == pos) return "";//handle files with no extension
				std::string ext = name.substr(pos+1);//extract the file extension
				std::transform(ext.begin(), ext.end(), ext.begin(), [](unsigned char c){return std::tolower(c);});//convert to lowercase
				return ext;
			}

			//@breif: helper struct for reading various versions of EDAX up1/up2 format
			//@note : based on IDL code from Dave Rowenhorst: https://github.com/USNavalResearchLaboratory/NLPAR
			struct UpHeader {
				//version 1,2,3
				int32_t vers     ;//file version
				int32_t patDim[2];//pattern dimensions in pixels (width, height)
				int32_t dStart   ;//offset to raw pattern data in bytes (normally 16 for version 1, 42 for version 3)

				//version 2/3 only (it isn't 100% clear what the difference between versions 2 and 3 are)
				int8_t  extPat   ;//number of extra patterns
				int32_t scnDim[2];//scan dimensions in pixel (cols, rows)
				int8_t  hexFlg   ;//hexagonal grid flag (0 for square grid, 1 for hex grid)
				double  scnRes[2];//pixel size in microns (dx, dy)

				//@brief   : read a UP header from an input stream
				//@param is: input stream to read from
				//@return  : is
				std::istream& read(std::istream& is) {
					//start by reading shared 4xint32_t
					if(!is.read((char*)&vers  , sizeof(int32_t)    )) throw std::runtime_error("failed to read UP file version");
					if(!is.read((char*) patDim, sizeof(int32_t) * 2)) throw std::runtime_error("failed to read UP pattern dims");
					if(!is.read((char*)&dStart, sizeof(int32_t)    )) throw std::runtime_error("failed to read UP data start"  );

					//fill in defaults for optional data
					extPat = 0;
					scnDim[0] = scnDim[1] = -1;
					hexFlg = 0;
					scnRes[0] = scnRes[1] = NAN;

					//detect version 0: {width, height, raw data}
					if(patDim[0] < 1 || patDim[1] < 1 || patDim[0] > 5000 || patDim[1] > 5000 || dStart < 0) {
						if(vers > 2) {
							patDim[1] = patDim[0];
							patDim[0] = vers;
							vers = 0;
							dStart = 8;
							return is;
						}
						throw std::runtime_error("invalid UP file");
					}

					//next version specific code
					switch(vers) {
						case 1: break;//we already read the whole header
						case 2://intentional fall through (same as version 3)
						case 3:
							if(!is.read((char*)&extPat, sizeof(int8_t )    )) throw std::runtime_error("failed to read UP extra patterns" );
							if(!is.read((char*) scnDim, sizeof(int32_t) * 2)) throw std::runtime_error("failed to read UP scan dimensions");
							if(!is.read((char*)&hexFlg, sizeof(int8_t )    )) throw std::runtime_error("failed to read UP grid type flag" );
							if(!is.read((char*) scnRes, sizeof(double ) * 2)) throw std::runtime_error("failed to read UP scan resolution");
						break;
						case 4: break;//crude hack - pretend v4 UP-file format associated with APEX is v1 format. Ignore extra header data and only use square scans.

						default: throw std::runtime_error("unsupported UP file version");
					}

					//we can calculate the number of patterns without a file size for version 2/3 files here
					//square grid (hexFlg == 0): scnDim[0] * scnDim[1]
					//hex grid and    extra pattern (hexFlg == 1, extPat == 1): scnDim[0] * scnDim[1]
					//hex grid and no extra pattern (hexFlg == 1, extPat == 0): scnDim[0] * scnDim[1] - scnDim[1] / 2

					return is;
				}
			};

		}

		//@brief   : set pattern shape
		//@param px: width of pattern in pixels
		//@param py: height of pattern in pixels
		//@param bt: bit depth of pixels
		void PatternFile::setShape(const size_t px, const size_t py, const Bits bt) {
			bits = bt;
			const size_t bytes = pixBytes();
			if(!bytes || !px || !py || px > std::numeric_limits<size_t>::max() / bytes / py)
				throw std::runtime_error("invalid pattern shape or bit depth");
			w = px;
			h = py;
		}

		//@brief     : get pattern info from a file without reading entire thing
		//@param name: file name to get info from
		//@param w   : location to write width  (-1 if the file have width  information)
		//@param h   : location to write height (-1 if the file have height information)
		//@param bit : location to write bitdepth
		//@param num : location to write number (or file size in bytes if width/height are unknown)
		//@param aux : pattern file path for h5 files
		//@return    : true if the file can be read (based on extension), false otherwise
		bool PatternFile::GetFileDims(const std::string name, int& w, int& h, Bits& bit, uint64_t& num, std::string aux) {
			w = h = -1;
			num = 0;
			bit = Bits::UNK;
			const std::string ext = detail::getFileExt(name);

			//handle easy types first (these have a header with all required data)
			if("up1" == ext || "up2" == ext || "ebsp" == ext) {
				std::shared_ptr<PatternFile> pat = Read(name);
				w   = (int)pat->width    ();
				h   = (int)pat->height   ();
				num =      pat->numPat   ();
				bit =      pat->pixelType();
			} else if("data" == ext) {
				const auto fileBytes = fileSize(name);
				if(fileBytes < 0) return false;
				bit = Bits::F32;
				num = fileBytes;
			} else if("h5" == ext || "hdf" == ext || "hdf5" == ext) {
				//open the dataset and get information
				hsize_t dims[3];
				H5::DataSet dSet = H5::H5File(name, H5F_ACC_RDONLY).openDataSet(aux);//open the file and get the dataset we're after
				if(3 != dSet.getSpace().getSimpleExtentNdims()) throw std::runtime_error("hdf pattern dataset must be 3D");
				dSet.getSpace().getSimpleExtentDims(dims);//read extent in each dimension
				w   = (int)dims[2];
				h   = (int)dims[1];
				num =      dims[0];

				bit = detail::patternBits(dSet.getDataType());
			} else {
				return false;
			}
			return true;
		}

		//@brief     : read experimental patterns from a file
		//@param name: name of pattern file to read (appropriate reader will be selected from the file name)
		//@param aux : auxiliary information (for hdf5 datasets this is the path to the dataset)
		//@param px  : width of patterns in pixels (0 to determine automatically)
		//@param py  : height of patterns in pixels (0 to determine automatically)
		//@return    : shared pointer to a pattern file
		std::shared_ptr<PatternFile> PatternFile::Read(const std::string name, const std::string aux, const size_t px, const size_t py) {
			//extract extension
			const std::string ext = detail::getFileExt(name);

			//read based on file extension
			if(0 == ext.compare("up1") || 0 == ext.compare("up2")) {
				//open file and read header
				detail::UpHeader header;
				{
					//read header
					std::ifstream is(name, std::ios::in | std::ios::binary);
					header.read(is);
				}

				//sanity check header 
				if((0 != px && px != header.patDim[0]) || (0 != py && py != header.patDim[1])) throw std::runtime_error("patterns aren't expected shape");
				const Bits b = 0 == ext.compare("up1") ? ImageSource::Bits::U8 : ImageSource::Bits::U16;

				// Legacy v0 stores only width and height before the first pattern.
				if(header.patDim[0] <= 0 || header.patDim[1] <= 0 || header.dStart < (header.vers == 0 ? 8 : 16))
					throw std::runtime_error("invalid UP pattern header");
				return std::make_shared<IfStreamedPatternFile>(name, header.patDim[0], header.patDim[1], b, header.dStart, true);
			} else if(0 == ext.compare("h5") || 0 == ext.compare("hdf") || 0 == ext.compare("hdf5")) {
				try {
					//open the dataset and get information
					H5::H5File file = H5::H5File(name, H5F_ACC_RDONLY);//open the file
					H5::DataSet dSet = file.openDataSet(aux);//get the dataset we're after
					hsize_t dims[3];
					if(3 != dSet.getSpace().getSimpleExtentNdims()) throw std::runtime_error("hdf pattern dataset must be 3D");
					dSet.getSpace().getSimpleExtentDims(dims);//read extent in each dimension
					if((0 != px && px != dims[2]) || (0 != py && py != dims[1])) throw std::runtime_error("patterns aren't expected shape");

					//determine if patterns need to be flipped using vendor
					bool vendorFlip = false;
					std::string vendor = GetVendor(name);
					if     ("EDAX"     == vendor) vendorFlip = true ;
					else if("Oxford"   == vendor) vendorFlip = false;
					else if("Bruker"   == vendor) vendorFlip = false;
					else if("Bruker Nano" == vendor) vendorFlip = false;//h5 files from BCF -> H5 converter software
					else if("DREAM.3D" == vendor) vendorFlip = false;
					else if("EMsoft"   == vendor) vendorFlip = true;
					else throw std::runtime_error("unknown EBSD vendor: " + vendor);

					return std::make_shared<detail::Hdf5PatternFile>(dSet, dims, vendorFlip);
				} catch (H5::Exception& e) {//convert hdf5 exceptions into std::exception
					std::ostringstream ss;
					ss << "H5 error attempting to read EBSD patterns:\n";
					ss << "\tfile - " << name << '\n';
					ss << "\tdset - " << aux  << '\n';
					ss << "\tfunc - " << e.getCFuncName() << '\n';
					ss << "detailed message:\n" << e.getCDetailMsg();
					throw std::runtime_error(ss.str());
				}
			} else if(0 == ext.compare("data")) {
				return std::make_shared<IfStreamedPatternFile>(name, px, py, Bits::F32, 0, false);
			} else if(ext == "ebsp") {
				return std::make_shared<OxfordPatternFile>(name);
			}
			throw std::runtime_error("couldn't find EBSD pattern reader for '" + name + "'");
		}

		std::vector<std::string> PatternFile::SearchH5(const std::string name) {
			H5::Exception::dontPrint();//silence caught errors

			//@brief: function to loop over an hdf5 location adding children names to a list
			//@param gid   : location id
			//@param name  : name of child
			//@param opData: operator data (pointer to vector to store names in)
			H5G_iterate_t iterFunc = [](hid_t gid, const char * name, void *opData)->herr_t{
				std::vector<std::string>* pDsets = (std::vector<std::string>*)opData;
				pDsets->push_back(name);
				return 0;
			};

			//open file and allocate space for valid names
			std::vector<std::string> choices;
			H5::H5File file(name.c_str(), H5F_ACC_RDONLY);

			//recursively loop over locations in files checking for validity
			std::stack<std::string> locs;
			locs.push(".");//add root
			while(!locs.empty()) {
				//get top of stack
				std::string loc = locs.top();
				locs.pop();

				//get all children of top
				int idx = 0;
				std::vector<std::string> children;
				file.iterateElems(loc.c_str(), &idx, iterFunc, &children);

				//loop over children classifying
				for(std::string& child : children) {
					std::string name = loc + "/" + child;//build full path
					try {
						file.openGroup(name.c_str());//try to open as a group
						locs.push(name);//if openGroup didn't throw it is a group, add to recursion
					} catch(...) {//this location is a dataset, check if it is valid
						H5::DataSpace space = file.openDataSet(name.c_str()).getSpace();
						if(3 == space.getSimpleExtentNdims()) {//pattern datasets must be 3d
							hsize_t dims[3];
							space.getSimpleExtentDims(dims);
							if(dims[2] > 4) choices.push_back(name);//ebsd H5 files can have RGB(A) images for e.g. coordinate system
						}
					}
				}
			}
			return choices;
		}

		//@brief     : get the vendor string from an hdf file
		//@param name: file to get vendor string from
		//@return    : vendor string or "" if none were found
		std::string PatternFile::GetVendor(std::string name) {
			//find the manufacturer dataset
			H5::H5File file = H5::H5File(name, H5F_ACC_RDONLY);//open the file
			int idx = 0;
			int pad = -1;//1 for "Manufacturer", 2 for " Manufacturer", 0 for nothing
			file.iterateElems(".", &idx, [](int, const char* nm, void* pPad)->int{
				if(std::string("Manufacturer") == nm) {
					*(int*)pPad = 0;//save type
					return 1;//non zero -> stop searching
				} else if(std::string(" Manufacturer") == nm) {//some EDAX files have a stray leading space...
					*(int*)pPad = 1;//save type
					return 1;//non zero -> stop searching
				}
				return 0;//0 -> keep searching
			}, &pad);
			if(-1 == pad) throw std::runtime_error(name + " doesn't have a Manufacturer string");
			std::string manStr = pad == 1 ? " Manufacturer" : "Manufacturer";

			//determine the vendor and use to set pattern flip flag
			try {
				std::string vendor;
				file.openDataSet(manStr).read( vendor, H5::StrType(0, H5T_VARIABLE), H5::DataSpace(H5S_SCALAR));
				return vendor;
			} catch (H5::Exception&) {//H5T_VARIABLE + std::string seems to fail here...
				std::string vendor(128, 0);
				file.openDataSet(manStr).read((void*)vendor.data(), H5::StrType(0, vendor.size()), H5::DataSpace(H5S_SCALAR));//try reading as fixed length
				vendor.erase(std::find(vendor.begin(), vendor.end(), '\0'), vendor.end());//get rid of extra padding nulls
				return vendor;
			}
		}

		//@brief    : read experimental patterns from individual image files
		//@param fmt: expression of pattern files to read (used with printf formatting to create files)
		//@param px : width of scan (how many patterns)
		//@param py : height of scan (how many patterns)
		//@return   : shared pointer to a pattern file
		std::shared_ptr<PatternFile> PatternFile::FromImages(const std::string fmt, const size_t px, const size_t py) {
			//generate a list of filenames
			std::vector<std::string> fileNames;
			std::string name;//location to write filename
			for(size_t j = 0; j < py; j++) {
				for(size_t i = 0; i < px; i++) {
					const int length = std::snprintf(nullptr, 0, fmt.c_str(), i, j);
					if(length < 0) throw std::runtime_error("invalid image file name");
					name.resize(length);
					std::snprintf(name.data(), name.size() + 1, fmt.c_str(), i, j);
					fileNames.push_back(name);
				}
			}
			if(fileNames.empty()) throw std::runtime_error("no file names created for image files");

			//read based on file extension
			const std::string ext = detail::getFileExt(fmt);//extract extension
			if(0 == ext.compare("bmp")) {
				//read first pattern header
				bmp::Header hdr;
				{
					std::ifstream is(fileNames.front(), std::ios::in | std::ios::binary);
					if(!is || !hdr.read(is)) throw std::runtime_error("failed to read bitmap header");
				}

				//parse shape etc
				auto ptr = std::make_shared<BufferedPatternFile>();
				const size_t bitCount = hdr.bitCount;
				switch(bitCount) {
					case 8 : break;
					case 24: break;//potentially a grayscale image as rgb
					default: throw std::runtime_error("unsupported bitmap pattern bit depth");
				}
				ptr->setShape(hdr.width, hdr.height, ImageSource::Bits::U8);
				ptr->setNum(fileNames.size());

				//allocate data and get pointer
				ptr->allocate();
				const size_t imBytes = ptr->imBytes();
				char* buff = ptr->data();

				//loop over images reading
				for(const auto& nm : fileNames) {
					//open file and read header
					std::ifstream is(nm, std::ios::in | std::ios::binary);
					if(!is || !hdr.read(is)) throw std::runtime_error("failed to read bitmap header");

					//make sure the pattern size is the same
					if(hdr.width != ptr->width() || hdr.height != ptr->height()) throw std::runtime_error("pattern shape mismatch");
					if(hdr.bitCount != bitCount) throw std::runtime_error("pattern bitdepth mismatch");

					//read the pattern
					if(!hdr.readImage(is, buff, true)) throw std::runtime_error("failed to read bitmap data");
					buff += imBytes;
				}

				return ptr;
			}

			throw std::runtime_error("couldn't find reader for '" + name + "' (currently only bmp images are supported)");
		}

		//@brief     : open an oxford pattern file and get order
		//@param name: name of file to map
		OxfordPatternFile::OxfordPatternFile(std::string name) : ifs(name, std::ios::in | std::ios::binary) {//open the input file
			// Version 4 adds one byte before the table of pattern offsets.
			uint8_t header[8];
			if(!ifs.read(reinterpret_cast<char*>(header), sizeof(header)))
				throw std::runtime_error("failed to read Oxford header from " + name);
			const size_t headerSize = sizeof(header) + (header[0] == 0xFC ? 1 : 0);
			ifs.seekg(headerSize);
			uint64_t offset;
			if(!ifs.read(reinterpret_cast<char*>(&offset), sizeof(offset)))
				throw std::runtime_error("failed to read first pattern position from " + name);

			//Seek to the first pattern and get some info
			//each pattern block has a 16 byte header, some (maybe 0) padding space, the pattern, and then 18 tail bytes:
			// uint8_t x position
			// double  x position (in microns)
			// uint8_t y position
			// double  y position (in microns)
			ifs.seekg(offset);
			uint32_t leadIn, width, height, bytes;
			if (!ifs.read((char*)&leadIn, sizeof(uint32_t))) throw std::runtime_error("failed to read lead in of first pattern in " + name);
			if (!ifs.read((char*)&height, sizeof(uint32_t))) throw std::runtime_error("failed to read width of first pattern in " + name);
			if (!ifs.read((char*)&width, sizeof(uint32_t))) throw std::runtime_error("failed to read height of first pattern in " + name);
			if (!ifs.read((char*)&bytes, sizeof(uint32_t))) throw std::runtime_error("failed to read bytes of first pattern in " + name);

			// The first offset need not be the smallest. Each pattern contributes
			// one table entry, a block header, padding, pixels and a coordinate pair.
			ifs.seekg(0, std::ios::end);
			const size_t filesize = ifs.tellg();
			const uint64_t blockBytes = 16ULL + leadIn + bytes + 18;
			const size_t numPat = (filesize - headerSize) / (sizeof(uint64_t) + blockBytes);
			if(!numPat) throw std::runtime_error("no complete Oxford patterns in " + name);
			ifs.seekg(headerSize);
			std::vector<uint64_t> offsets(numPat);//save space to hold all offsets
			if(!ifs.read((char*)offsets.data(), sizeof(uint64_t) * offsets.size())) throw std::runtime_error("failed to read offsets from " + name);

			//now that we have ALL offsets, make sure "offset" is actually the lowest value from them
			offset = *std::min_element(offsets.begin(), offsets.end());

			//parse the bit depth
			Bits bits;
			if(bytes == width * height) {
				bits = Bits::U8;
			} else if(bytes == width * height * 2) {
				bits = Bits::U16;
			} else {
				throw std::runtime_error("couldn't determine pixel type for patterns in " + name);
			}

			//now convert from offsets to index of each pattern in order
			idx.assign(numPat, numPat);//save space to hold all offsets	d fill with numPat (largest index + 1)
			for(size_t i = 0; i < numPat; i++) {//loop over offsets
				uint64_t off = offsets[i] - offset;//convert from absolute offset to offset to from first pattern
				if(0 != off % blockBytes) throw std::runtime_error("inconsistent block sizes aren't currently supported for .ebsp files");
				off /= blockBytes;//we know of the offset of pattern i (in patterns)
				if(off >= numPat) throw std::runtime_error("invalid Oxford pattern offset in " + name);
				idx[(size_t)off] = i;//what we actually need to know is which pattern is at each position
			}

			//make sure we got all the patterns
			for(const size_t& i : idx) {
				if(i == numPat) throw std::runtime_error("not all patterns were found in " + name);
			}

			//if we made it this far we can stream the file, save all the information required
			setShape(width, height, bits);
			setNum(numPat);
			flp = false;

			//move to first pattern
			begin = offset;
			block = blockBytes;
			nxt = idx.cbegin();
			ifs.seekg(offset);
		}

		//@brief    : extract the next batch of patterns into a buffer
		//@param out: location to write
		//@param cnt: maximum number of patterns to extract
		//@param vx : location to put x coordinates (or NULL to ignore coordinates)
		//@param vy : location to put y coordinates (or NULL to ignore coordinates)
		//@return   : vector of the indices of each pattern extracted (e.g. {0,2,1,3} for the first 4 patterns but out of order)
		//@note     : implementations should be thread safe (only for other extract calls)
		std::vector<size_t> OxfordPatternFile::extract(char * const out, const size_t cnt, std::vector<double>* vx, std::vector<double>* vy) const {
			std::lock_guard<std::mutex> lock(mut);
			std::vector<size_t> ret;
			const size_t pByt = imBytes();
			for(size_t i = 0; i < cnt && nxt != idx.cend(); ++i) {
				uint32_t padding;
				if(!ifs.read(reinterpret_cast<char*>(&padding), sizeof(padding)))
					throw std::runtime_error("truncated Oxford pattern header");
				ifs.ignore(12); // height, width and byte count
				ifs.ignore(padding);
				ifs.read(out + i * pByt, pByt);

				double x, y;
				ifs.ignore(1);
				ifs.read(reinterpret_cast<char*>(&x), sizeof(x));
				ifs.ignore(1);
				if(!ifs.read(reinterpret_cast<char*>(&y), sizeof(y)))
					throw std::runtime_error("truncated Oxford pattern");
				if(NULL != vx) vx->push_back(x);
				if(NULL != vy) vy->push_back(y);

				//save index of pattern and advance
				ret.push_back(*nxt);
				++nxt;
			}
			return ret;
		}

	}//ebsd

}//emsphinx

#endif//_EBSD_PATTERN_H_
