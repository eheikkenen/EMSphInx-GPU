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

#ifndef _EBSD_IDX_H_
#define _EBSD_IDX_H_

#include "util/png.hpp"

#include <fstream>
#include <iomanip>
#include <limits>
#include <shared_mutex>
#include <memory>
#include <vector>
#include <functional>
#include <utility>

#include "modality/ebsd/run.hpp"
#include "util/hdf5_output.hpp"
#include "util/output_files.hpp"
#include "util/image.hpp"
#include "xtal/orientation_map.hpp"
#include "modality/ebsd/pattern.hpp"
#include "modality/ebsd/nml.hpp"
#include "modality/ebsd/imprc.hpp"
#include "modality/ebsd/detector.hpp"
#include "idx/indexer.hpp"
#include "idx/pseudosymmetry.hpp"
#include "idx/search_sampling.hpp"

namespace emsphinx {

	namespace ebsd {

		namespace detail {
			class PatternCenterFitter;

			// File order can differ from scan order, and a fit samples scattered pixels.
			// For a failed group we only know where the group started.
			inline std::runtime_error patternFailure(const char* operation, size_t pixel, size_t width,
			                                         size_t count, const std::exception& error) {
				std::string message = std::string(operation) + " failed";
				if(count > 1) message += " for a group of " + std::to_string(count) + " patterns starting";
				return std::runtime_error(message + " at row " + std::to_string(pixel / width + 1) +
				                          ", column " + std::to_string(pixel % width + 1) + ". " + error.what());
			}

			struct PatternGroup {
				const size_t* indices;
				size_t count, width;

				// A declined batch requests individual searches. An exception means
				// the search failed. A completed search can still have no match.
				template<class Real, class Pixel>
				bool index(Indexer<Real>& worker, const Pixel* images, Result<Real>* results, size_t ranks,
				           bool refine, const std::atomic<bool>* stop) const {
					if constexpr(accelerator::supported<Real>) {
						try {
							if(worker.tryIndexBatch(images, count, results, ranks, refine)) return true;
						} catch(const std::exception& error) {
							throw patternFailure("Indexing", indices[0], width, count, error);
						}
					}
					for(size_t i = 0; i < count; ++i) {
						if(stop && stop->load()) return false;
						try {
							// indexImage resets all ranks, including partial batch results.
							worker.indexImage(images + i * worker.wrk.size(), results + i * ranks, ranks, refine);
						} catch(const std::exception& error) {
							throw patternFailure("Indexing", indices[i], width, 1, error);
						}
					}
					return true;
				}
			};

			struct ScanOutputs {
				io::OutputFiles files;
				std::string data, vendor, ipf, quality;

				explicit ScanOutputs(const Namelist& nml) {
					if(!nml.vendorFile.empty() && !xtal::detail::isH5(nml.vendorFile)
					   && tsl::getFileType(nml.vendorFile) != tsl::FileType::Ang
					   && hkl::getFileType(nml.vendorFile) != hkl::FileType::Ctf)
						throw std::runtime_error("unsupported vendor output: " + nml.vendorFile);
					auto inputs = nml.masterFiles;
					inputs.insert(inputs.end(), {nml.patFile, nml.pSymFile, nml.scanFile, nml.namelistPath});
					auto prepare = [&](const std::string& name) {
						return name.empty() ? std::string{} : files.add(nml.opath + name, inputs);
					};
					vendor = prepare(nml.vendorFile);
					ipf = prepare(nml.ipfName);
					quality = prepare(nml.qualName);
					data = prepare(nml.dataFile); // Publish the primary result last.
				}
			};
		}

		template <typename Real>
		struct IndexingData {
			// Input settings are snapshotted once. The client owns the optional
			// RGB buffer and takes the preview lock exclusively when copying it.
			// Without outputs the scan can't run, only provide data for a fit.
			explicit IndexingData(const Namelist& settings, char* preview = nullptr,
			                      std::shared_mutex* previewLock = nullptr, const RunOptions& options = {},
			                      bool outputs = true);
			IndexingData(const IndexingData&) = delete;
			IndexingData& operator=(const IndexingData&) = delete;

			RunResult run(const RunOptions& options = {});
			typename Indexer<Real>::StageStats stageStats() const;
			bool usesMixedSht() const {return indexers.front()->usesMixedSht();}

			std::vector<MasterSpectra<Real>> phases;
			std::shared_ptr<PatternFile> pat;
			std::vector<xtal::OrientationMap<Real>> om;
			Geometry<Real> geom;
			size_t numIdx, numPatWork, threadCount, batchSize, gridSide;
			size_t droppedThreads = 0;//workers left out to fit the CPU searches in memory
			double searchGigabytes = 0;//memory for each worker's CPU search
			std::uintptr_t workerMask;
			std::vector<xtal::Quat<Real>> pseudosymmetric;//rotations to check after indexing each pattern
			std::vector<SymmetryRisks<Real>> risks;//pseudosymmetry and polarity of each phase, if there is no file to check
			std::vector<SearchSampling> sampling;//how finely the search covers the orientations of each phase

		private:
			friend class detail::PatternCenterFitter;
			const Namelist namelist;
			std::vector<char> idxMask;
			std::vector<std::unique_ptr<Indexer<Real>>> indexers;
			std::vector<std::vector<char>> patBufs;
			char* ipf;
			std::shared_mutex* ipfMutex;
			std::unique_ptr<detail::ScanOutputs> pending;

			template<class Pixel> size_t indexBatch(size_t id, size_t count, const RunOptions& options);
			size_t writeBatch(const std::vector<size_t>& indices, const Result<Real>* results);
			void save(H5::H5File& file, const detail::ScanOutputs& output, std::time_t start, std::time_t end, double seconds, uint64_t unmatched);
		};

		template <typename Real>
		IndexingData<Real>::IndexingData(const Namelist& nml, char* preview, std::shared_mutex* previewLock, const RunOptions& options, bool outputs)
			: namelist(nml), ipf(preview), ipfMutex(previewLock) {
			auto checkStop = [&] { if(options.cancelled()) throw SetupCancelled{}; };
			checkStop();
			nml.sanityCheck(outputs); // Also validate edited and programmatically created settings.
			gridSide = sphere::correlationSide(nml.bw, runtimeOptions().gridSide);
			//read master patterns
			for(const std::string& file : nml.masterFiles) {
				checkStop();
				phases.push_back(MasterSpectra<Real>(file));//compute SHT of master patterns once
				phases.back().resize(nml.bw);
			}
			for(size_t i = 1; i < phases.size(); i++) {
				if(phases.front().getSig() != phases[i].getSig() || phases.front().getKv() != phases[i].getKv()) throw std::runtime_error("all master patterns must have the same tilt and kV");
			}

			// Validate the effective rotations before reserving any output files.
			if(!nml.pSymFile.empty()) {
				checkStop();
				if(1 != phases.size()) throw std::runtime_error("psymfile is only supported for single-phase indexing");
				phases[0].addPseudoSym(nml.pSymFile);
				pseudosymmetric = pseudosymmetryVariants(phases[0].pseudoSym(), phases[0].pointGroup());
				if(pseudosymmetric.empty()) {
					throw std::runtime_error("psymfile '" + nml.pSymFile + "' contains no usable pseudosymmetric rotations. "
					                         "Supply a rotation distinct from the crystal symmetries or clear psymfile to resume automatic warnings.");
				}
			} else if(outputs) {
				for(const MasterSpectra<Real>& phase : phases) {
					checkStop();
					risks.push_back({findPseudosymmetry(phase), findPolarity(phase)});
				}
			}
			if(outputs) {
				for(const MasterSpectra<Real>& phase : phases) {
					checkStop();
					sampling.push_back(searchSampling(gridSide, phase));
				}
			}

			//read patterns and sanity check number / size
			checkStop();
			pat = PatternFile::Read(nml.patFile, nml.patName, nml.patDims[0], nml.patDims[1]);
			const size_t numScanPts = (size_t)nml.scanDims[0] * nml.scanDims[1];
			if(pat->numPat() < numScanPts) throw std::runtime_error("not enough patterns for scan");
			if(pat->width() != nml.patDims[0] || pat->height() != nml.patDims[1]) throw std::runtime_error("detector/pattern size mismatch");

			checkStop();
			//build mask and convert from 0/1 to 0/3 if needed (for old style indexing bitmask)
			idxMask = nml.roi.indexMask(nml.scanDims[0], nml.scanDims[1]);
			numIdx = std::count_if(idxMask.cbegin(), idxMask.cend(), [](const uint8_t& v){return v != 0;});
			// Reserve outputs only after the inputs and scan selection are valid.
			checkStop();
			if(outputs) pending = std::make_unique<detail::ScanOutputs>(nml);
			if(nml.refine) {
				for(char& v : idxMask) {
					if(v == 1) v = 3;
				}
			}
			numPatWork = pat->readCount(idxMask);
			// A reordered file can include records outside the scan before the last selected pixel.
			if(pat->numPat() > idxMask.size()) idxMask.resize(pat->numPat(), 0);

			//read tilt from master pattern monte carlo data and build geometry
			geom.sampleTilt(phases.front().getSig());
			geom.cameraTilt(nml.thetac);
			geom.cameraSize(nml.patDims[0], nml.patDims[1], nml.delta);
			geom.setPatternCenter(nml.ven, nml.pctr);
			geom.maskPattern(nml.circRad >= 0, nml.circRad);
			geom.flipPattern(pat->flipY());

			//determine threading / batch values
			const auto placement = WorkerPlacement::detect();
			threadCount = nml.nThread;
			if(!threadCount) {
				threadCount = placement.cores ? placement.cores : ThreadPool::Concurrency();
				if constexpr(accelerator::supportsScalar<Real>) {
					threadCount = accelerator::workerCount(threadCount, numIdx, gridSide, phases.size(), placement.cores);
				}
			}
			batchSize = nml.batchSize ? size_t(nml.batchSize) : Indexer<Real>::BatchEstimate(nml.bw, threadCount, numIdx);

			//create orientation map from input scan dimensions and add phases from master patterns
			xtal::OrientationMap<Real> newOm(nml.scanDims[0], nml.scanDims[1], nml.scanSteps[0], nml.scanSteps[1]);
			// Pixels outside the ROI never reach writeBatch. Phase zero is a real match.
			std::fill(newOm.phase.begin(), newOm.phase.end(), uint_fast8_t(-1));
			for(const MasterSpectra<Real>& mp : phases) newOm.phsList.push_back(mp.phase()); 
			newOm.calib.sTlt  = phases.front().getSig();
			newOm.calib.cTlt  = geom.dTlt;
			newOm.calib.kv    = phases.front().getKv();
			newOm.calib.ven   = ::ebsd::Calibration<Real>::Vendor::EDAX;//just use tsl pattern center for now (it will be converted when a vendor file is written)
			newOm.calib.ratio = Real(geom.w) / geom.h;
			newOm.calib.xStar = (geom.cX + Real(geom.w) / 2) / geom.w;
			newOm.calib.yStar = (geom.cY + Real(geom.h) / 2) / geom.w;
			newOm.calib.zStar = geom.sDst / (geom.pX * geom.w);
			const size_t extraScans = 1 == phases.size() ? pseudosymmetric.size() : 1;//do we need extra scans for psuedosymmetry or multi phase
			om.assign(phases.size() + extraScans, newOm);

			//build image processor
			checkStop();
			auto prc = std::make_unique<PatternProcessor<Real>>();
			prc->setSize(geom.w, geom.h, nml.circRad, nml.gausBckg, nml.nRegions);

			//build back projector
			checkStop();
			const size_t gridDim = nml.bw + (nml.bw % 2 == 0 ? 3 : 2);
			std::array<Real, 4> quNp = geom.northPoleQuat();
			auto prj = std::make_unique<BackProjector<Real>>(geom, gridDim, std::sqrt(Real(2)), quNp.data());

			//build cross correlators
			checkStop();
			std::vector< std::unique_ptr< sphere::PhaseCorrelator<Real> > > corrs;
			int groupSize = 0;//patterns per GPU launch that suits every phase
			const bool refine = nml.refine || !pseudosymmetric.empty();//pseudosymmetric orientations are compared after refinement
			if(nml.normed) {
				//build a spherical harmonic transformer once
				square::DiscreteSHT<Real> sht(gridDim, nml.bw, square::Layout::Legendre);
				checkStop();
				std::vector<Real> sph(gridDim * gridDim * 2, 0);//spherical grid

				//compute the SHT of the window function once
				// Don't unproject a solid image: rounding can leave it with contrast, which turns into noise.
				prj->mask(sph.data());
				std::vector< std::complex<Real> > mlm(nml.bw * nml.bw);
				sht.analyze(sph.data(), mlm.data());

				//now loop over the phases computing SHT(function^2) and building normalized correlators
				std::vector< std::complex<Real> > flm2(nml.bw * nml.bw);
				groupSize = std::numeric_limits<int>::max();
				for(const MasterSpectra<Real>& p : phases) {
					checkStop();
					sht.synthesize(p.data(), sph.data());//reconstruct function on legendre grid
					std::transform(sph.cbegin(), sph.cend(), sph.cbegin(), sph.begin(), std::multiplies<Real>());//square function

					sht.analyze(sph.data(), flm2.data());//compute SHT(function^2)
					auto corr = std::make_unique<sphere::NormalizedCorrelator<Real>>(
						static_cast<int>(nml.bw), p.data(), flm2.data(), p.mirror(), p.nFold(), mlm.data(), gridSide);
					corr->tuneBatchWidth(refine);
					groupSize = std::min(groupSize, corr->batchWidth());
					corrs.push_back(std::move(corr));
				}
				if(!nml.batchSize) batchSize = detail::alignBatchSize(batchSize, groupSize);
			} else {
				//build unnormalized spherical cross correlators
				for(const MasterSpectra<Real>& p : phases) {
					checkStop();
					auto flm = std::make_shared<std::vector<std::complex<Real>>>(p.data(), p.data() + nml.bw * nml.bw);//copy harmonics into shared pointer
					corrs.push_back(std::make_unique<sphere::UnNormalizedCorrelator<Real>>(
						static_cast<int>(nml.bw), flm, p.mirror(), p.nFold(), gridSide));
				}
			}

			// Each worker owns a transform workspace. Skip workers that cannot
			// receive even one batch, including when a large batch was specified.
			if(!nml.nThread && numPatWork) threadCount = std::min(threadCount, 1 + (numPatWork - 1) / batchSize);

			// Full CPU searches can outgrow the installed memory at large bandwidths.
			const bool batched = groupSize > 0 && refine;
			if(std::any_of(corrs.begin(), corrs.end(), [batched](const auto& c) { return c->searchesOnHost(batched); })) {
				const detail::SearchMemory memory(gridSide, nml.bw, phases.size(), sizeof(Real));
				const double limit = runtimeOptions().memoryLimit;
				const size_t fit = memory.workers(threadCount, limit < 0 ? 0.8 * physicalMemory() : limit * 1e9);
				droppedThreads = threadCount - fit;
				searchGigabytes = memory.worker / 1e9;
				threadCount = fit;
			}
			workerMask = placement.maskFor(threadCount);
			indexers.reserve(threadCount);
			checkStop();
			indexers.push_back(std::make_unique<Indexer<Real>>(nml.bw, std::move(prc), std::move(prj), corrs));
			indexers.front()->pSym.front() = pseudosymmetric;
			indexers.front()->pSymGroups.front() = phases.front().pointGroup();
			for(size_t i = 1; i < threadCount; ++i) {
				checkStop();
				indexers.push_back(indexers.front()->clone());
			}
			patBufs.resize(threadCount);
			for(auto& buffer : patBufs) {
				checkStop();
				buffer.resize(batchSize * pat->imBytes());
			}
		}

		template <typename Real>
		RunResult IndexingData<Real>::run(const RunOptions& options) {
			// PatternFile advances its read cursor. Restarting requires a fresh scan.
			if(!pending) throw std::logic_error("indexing run already started");
			auto output = std::move(pending); // Clean up on all exits, including cancellation.
			const detail::BatchSchedule schedule{threadCount, numPatWork, batchSize, numIdx, workerMask};
			auto work = [this, &options](size_t id, size_t count) {
				switch(pat->pixelType()) {
					case PatternFile::Bits::U8:  return indexBatch<uint8_t>(id, count, options);
					case PatternFile::Bits::U16: return indexBatch<uint16_t>(id, count, options);
					case PatternFile::Bits::F32: return indexBatch<float>(id, count, options);
					default: throw std::runtime_error("unsupported pattern pixel type");
				}
			};
			uint64_t unmatched = 0;
			auto result = detail::runBatches(schedule, options, work, [&](std::time_t start, std::time_t end, double seconds) {
				// Count only the best match after all workers finish. Masked pixels
				// and empty runner-up ranks are not missing matches.
				const auto& phase = om.front().phase;
				for(size_t i = 0; i < phase.size(); ++i)
					if(idxMask[i] && phase[i] == uint_fast8_t(-1)) ++unmatched;
				io::writeHdf5(output->data, [&](H5::H5File& file) {
					save(file, *output, start, end, seconds, unmatched);
				});
			});
			if(!result.cancelled) {
				output->files.publish();
				result.unmatched = unmatched;
			}
			return result;
		}

		template <typename Real>
		typename Indexer<Real>::StageStats IndexingData<Real>::stageStats() const {
			typename Indexer<Real>::StageStats total;
			for(const auto& worker : indexers) {
				const auto& stage = worker->getStageStats();
				total.enabled |= stage.enabled;
				total.harmCalls += stage.harmCalls;
				total.corrCalls += stage.corrCalls;
				total.batchCalls += stage.batchCalls;
				total.refineCalls += stage.refineCalls;
				total.closeCalls += stage.closeCalls;
				total.repeatCalls += stage.repeatCalls;
				total.processSec += stage.processSec;
				total.unprojSec += stage.unprojSec;
				total.shtSec += stage.shtSec;
				total.corrSec += stage.corrSec;
				total.refineSec += stage.refineSec;
			}
			return total;
		}

		template <typename Real>
		void IndexingData<Real>::save(H5::H5File& file, const detail::ScanOutputs& output, std::time_t s, std::time_t e, double t, uint64_t unmatched) {
			namelist.writeFileHeader(file);
			{//write indexing start / stop times
				std::stringstream ss;
				ss << std::put_time(std::localtime(&s), "%a %b %d %Y %T");
				std::string startStr = ss.str();
				ss.str("");
				ss << std::put_time(std::localtime(&e), "%a %b %d %Y %T");
				std::string endStr = ss.str();
				ss.str("");
				double rate = t > 0 ? double(numIdx) / t : 0;
				const uint64_t selected = numIdx;
				auto header = file.openGroup("EMheader");
				const auto& countType = H5::PredType::NATIVE_UINT64;
				header.createDataSet("SelectedPatterns", countType, H5::DataSpace(H5S_SCALAR)).write(&selected, countType);
				header.createDataSet("UnmatchedPatterns", countType, H5::DataSpace(H5S_SCALAR)).write(&unmatched, countType);
				header.createDataSet("StartTime", H5::StrType(0, H5T_VARIABLE), H5::DataSpace(H5S_SCALAR)).write(startStr, H5::StrType(0, H5T_VARIABLE));
				header.createDataSet("StopTime" , H5::StrType(0, H5T_VARIABLE), H5::DataSpace(H5S_SCALAR)).write(endStr  , H5::StrType(0, H5T_VARIABLE));
				header.createDataSet("PatPerS"  , H5::PredType::NATIVE_DOUBLE , H5::DataSpace(H5S_SCALAR)).write(&rate   , H5::PredType::NATIVE_DOUBLE );
			}

			//choose IPF reference direction and hsl function
			Real n[3] = {0, 0, 1};
			std::function<void(Real const*const, Real*const)> h2r = xtal::sph2rgb<Real>;

			//save out vendor file and images if needed
			std::vector<uint8_t> ipfMap = om.front().ipfColor(n, h2r);
			std::vector<uint8_t> xcMap  = image::to8Bit(om.front().metric.data(), om.front().metric.size());
			std::vector<uint8_t> iqMap  = image::to8Bit(om.front().imQual.data(), om.front().imQual.size());
			if(!output.vendor.empty()) om.front().write(output.vendor);
			if(!output.ipf.empty()) png::write(ipfMap.data(), om.front().width, om.front().height, 3, output.ipf);
			if(!output.quality.empty()) png::write(xcMap.data(), om.front().width, om.front().height, 1, output.quality);

			//write all scans to HDF5
			size_t padNum = (size_t) ceil(std::log10(om.size()+1));//how many digits does the longest number take
			for(size_t i = 0; i < om.size(); i++) {
				// The first map was also used for the optional standalone images.
				if(i != 0) {
					ipfMap = om[i].ipfColor(n, h2r);
					xcMap = image::to8Bit(om[i].metric.data(), om[i].metric.size());
					iqMap = image::to8Bit(om[i].imQual.data(), om[i].imQual.size());
				}

				//build string prefix "0i_"
				std::stringstream ss;
				ss << std::setfill('0') << std::setw(padNum) << i + 1;

				//write scan data
				om[i].name = "Match " + ss.str();
				hsize_t dims[3] = {om[i].height, om[i].width, 3};
				H5::Group grp = file.createGroup("Scan " + ss.str());
				om[i].writeH5(grp);
				// H5IMmake_image_8bit(grp.getId(), "IPF Map", om[i].width, om[i].height, ipfMap.data());//this requires HL liberary
				grp.createDataSet("IPF Map", H5::PredType::NATIVE_UINT8, H5::DataSpace(3, dims)).write(ipfMap.data(), H5::PredType::NATIVE_UINT8);
				grp.createDataSet("XC Map" , H5::PredType::NATIVE_UINT8, H5::DataSpace(2, dims)).write(xcMap .data(), H5::PredType::NATIVE_UINT8);
				grp.createDataSet("IQ Map" , H5::PredType::NATIVE_UINT8, H5::DataSpace(2, dims)).write(iqMap .data(), H5::PredType::NATIVE_UINT8);
				if(0 == i && !pseudosymmetric.empty()) {
					// Small values mark pixels where a pseudosymmetric orientation fits almost as well.
					// A missing comparison must be distinguishable from a tie.
					std::vector<float> margin(om[0].metric.size(), std::numeric_limits<float>::quiet_NaN());
					for(size_t j = 0; j < margin.size(); ++j) {
						if((idxMask[j] & 1) && om[0].phase[j] == 0 && om[1].phase[j] == 0)
							margin[j] = float(om[0].metric[j] - om[1].metric[j]);
					}
					grp.createDataSet("Pseudosymmetry Margin", H5::PredType::NATIVE_FLOAT, H5::DataSpace(2, dims)).write(margin.data(), H5::PredType::NATIVE_FLOAT);
				}
			}
		}

		template <typename Real>
		template <class Pixel>
		size_t IndexingData<Real>::indexBatch(size_t id, size_t count, const RunOptions& options) {
			auto& worker = *indexers[id];
			auto* buffer = patBufs[id].data();
			const auto indices = pat->extract(buffer, count);
			if(indices.size() != count) throw std::runtime_error("incomplete pattern batch");
			const size_t bytes = pat->imBytes();
			const size_t ranks = om.size();
			const Result<Real> empty{0, 0, -1, {}};
			auto& results = worker.batchResults;
			results.assign(indices.size() * ranks, empty);

			// A contiguous group must use the same indexing and refinement mode.
			for(size_t k = 0; k < indices.size();) {
				if(options.cancelled()) return 0;
				const char mask = idxMask[indices[k]];
				size_t end = k + 1;
				while(end < indices.size() && idxMask[indices[end]] == mask) ++end;
				if(!mask) {
					k = end;
					continue;
				}
				const bool index = mask & 0x01;
				const bool refine = mask & 0x02;
				if(index) {
					const detail::PatternGroup group{indices.data() + k, end - k, om.front().width};
					if(!group.index(worker, reinterpret_cast<const Pixel*>(buffer + k * bytes),
					                results.data() + k * ranks, ranks, refine, options.stop)) return 0;
				} else if(refine) {
					for(; k < end; ++k) {
						if(options.cancelled()) return 0;
						auto* input = reinterpret_cast<Pixel*>(buffer + k * bytes);
						auto* row = results.data() + k * ranks;
						const size_t i = indices[k];
						row->phase = om[0].phase[i];
						std::copy_n(om[0].qu[i].data(), 4, row->qu);
						try {
							worker.refineImage(input, *row);
						} catch(const std::exception& error) {
							throw detail::patternFailure("Refinement", i, om.front().width, 1, error);
						}
					}
				}
				k = end;
			}
			return writeBatch(indices, results.data());
		}

		template <typename Real>
		size_t IndexingData<Real>::writeBatch(const std::vector<size_t>& indices, const Result<Real>* results) {
			// Workers own disjoint pixels. A preview reader takes the exclusive
			// lock for its snapshot, while writers may still run concurrently.
			std::shared_lock<std::shared_mutex> lock;
			if(ipf && ipfMutex) lock = std::shared_lock<std::shared_mutex>(*ipfMutex);
			size_t completed = 0;
			const Real normal[3] = {0, 0, 1};
			for(size_t k = 0; k < indices.size(); ++k) {
				const size_t i = indices[k];
				const char mask = idxMask[i];
				if(!mask) continue;
				const auto* row = results + k * om.size();
				const bool index = mask & 0x01;
				const size_t ranks = index ? om.size() : 1;
				for(size_t j = 0; j < ranks; ++j) {
					std::copy_n(row[j].qu, 4, om[j].qu[i].data());
					om[j].metric[i] = row[j].corr;
					om[j].imQual[i] = row[j].iq;
					if(index) om[j].phase[i] = static_cast<uint_fast8_t>(row[j].phase);
				}
				if(index && ipf) {
					Real direction[3], rgb[3] = {};
					if(row->phase >= 0) {
						xtal::quat::rotateVector(row->qu, normal, direction);
						om[0].phsList[row->phase].pg.template ipfColor<Real>(direction, rgb, xtal::sph2rgb<Real>);
					}
					std::transform(rgb, rgb + 3, ipf + 3 * i, [](Real v) { return char(std::round(v * 255)); });
				}
				++completed;
			}
			return completed;
		}

	}//ebsd

}//emsphinx


#endif//_EBSD_IDX_H_
