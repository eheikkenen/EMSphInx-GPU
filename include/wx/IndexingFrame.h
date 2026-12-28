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

#ifndef _IDX_FRAME_H
#define _IDX_FRAME_H

#include <atomic>
#include <filesystem>
#include <functional>
#include <shared_mutex>
#include <thread>

#include <wx/artprov.h>
#include <wx/xrc/xmlres.h>
#include <wx/string.h>
#include <wx/bitmap.h>
#include <wx/image.h>
#include <wx/icon.h>
#include <wx/menu.h>
#include <wx/gdicmn.h>
#include <wx/font.h>
#include <wx/colour.h>
#include <wx/settings.h>
#include <wx/sizer.h>
#include <wx/gauge.h>
#include <wx/button.h>
#include <wx/statusbr.h>
#include <wx/frame.h>
#include <wx/splitter.h>
#include <wx/progdlg.h>
#include <wx/msgdlg.h>
#include <wx/clipbrd.h>
#include <wx/dialog.h>
#include <wx/textctrl.h>
#include <wx/weakref.h>

#ifdef __WXMAC__
#include "MacFileAccess.h"
#endif
#include "ImagePanel.h"
#include "EbsdSummaryPanel.h"
#include "EbsdNamelistWizard.h"
#include "BibtexDialog.h"

#include "modality/ebsd/nml.hpp"
#include "modality/ebsd/idx.hpp"
#include "modality/ebsd/pseudosymmetry.hpp"
#include "util/timer.hpp"

///////////////////////////////////////////////////////////////////////////

///////////////////////////////////////////////////////////////////////////////
/// Class IndexingFrame
///////////////////////////////////////////////////////////////////////////////

BEGIN_DECLARE_EVENT_TYPES()
	DECLARE_EVENT_TYPE(wxEVT_IndexingThread, -1)//type for thread to communicate with frame
END_DECLARE_EVENT_TYPES()

class IndexingFrame : public wxFrame {
	private:
		std::thread                  idxThd ;//thread for indexing
		std::atomic<bool> stopRequested{false};
		bool closing = false;
		enum class Activity { Load, Index, Citations, Wizard };
		Activity activity = Activity::Index;
		emsphinx::ebsd::Namelist loaded;
		std::string warnings, references, indexSummary;
		wxString previousStatus;
		void displayRefs();
		wxWeakRef<wxDialog> symmetryDialog;
		void showSymmetryWarning(const wxString& message);
#ifdef __WXMAC__
		emsphinx::mac::FileAccess access;
#endif
		void checkAccess(const std::string& path, bool output = false);
		void setBusy(bool busy);
		void startWorker(Activity next, std::function<bool()> work);
		void post(int status, const wxString& message);
		std::shared_mutex previewMutex;
		emsphinx::ebsd::Namelist     nml    ;//namelist
		wxImage                      imOrig ;//original image (e.g. iq)
		wxImage                      imPaint;//ipf painted image

		enum IdxStatus {
			IdxError = -  1,
			IdxExit  = -  2,
			IdxMessage = -3,
			IdxAccess = -4,
			IdxSymmetryWarning = -5,
			IdxCmplt =  101,
		};

	protected:
		wxMenuBar       * m_menubar ;
		wxMenu          * m_menuFile;
		wxMenu          * m_menuHelp;
		wxMenu          * m_menuTool;
		wxMenu          * m_menuWisd;
		wxSplitterWindow* m_split   ;
		wxImagePanel    * m_imPan   ;
		EbsdSummaryPanel* m_sumPan  ;
		wxGauge         * m_prog    ;
		wxButton        * m_btn     ;
		wxStatusBar     * m_statBar ;

		//@brief: menu item functions
		virtual void OnFileOpen   ( wxCommandEvent& event ) { loadNamelist(); }
		virtual void OnFileLoad   ( wxCommandEvent& event ) { saveNamelist(); }
		virtual void OnFileWizard ( wxCommandEvent& event ) { runWizard   (); }
		virtual void OnClearWisdom( wxCommandEvent& event ) { clearWisdom (); }
		virtual void OnBuildWisdom( wxCommandEvent& event ) { buildWisdom (); }
		virtual void OnLoadWisdom ( wxCommandEvent& event ) { loadWisdom  (); }
		virtual void OnSaveWisdom ( wxCommandEvent& event ) { saveWisdom  (); }
		virtual void OnMp2Sht     ( wxCommandEvent& event ) { mp2sht      (); }
		virtual void OnSht2Im     ( wxCommandEvent& event ) { sht2im      (); }
		virtual void OnHelpAbout  ( wxCommandEvent& event ) { showAbout   (); }
		virtual void OnHelpRefs   ( wxCommandEvent& event ) { showRefs(true); }
		virtual void OnHelpHelp   ( wxCommandEvent& event ) { showHelp    (); }

		void WizardClosed(wxCloseEvent& event);

		//@brief: action for start/stop button click
		virtual void OnBtn( wxCommandEvent& event ) {
			if("Start" == m_btn->GetLabel()) startIdx();
			else stopIdx();
		}

		//@brief: action for indexing thread updates
		void OnThread(wxCommandEvent& event);
		void OnClose(wxCloseEvent& event);

	public:
		//@brief: load settings from a namelist file
		void loadNamelist();

		//@brief: save the current settings to a namelist file
		void saveNamelist();

		//@brief: run the indexing wizard
		void runWizard();
		void showWizard(const emsphinx::ebsd::Namelist& settings);

		//@brief: clear wisdom
		void clearWisdom();

		//@brief: build wisdom
		void buildWisdom();

		//@brief: load wisdom
		void loadWisdom();

		//@brief: save wisdom
		void saveWisdom();

		//@brief: run mp2sht prompt
		void mp2sht();

		//@brief: run sht2im prompt
		void sht2im();

		//@brief: run the about window
		void showAbout();

		//@brief      : run the references
		//@param force: should the references be shown even if the dialog was previously silenced
		void showRefs(const bool force);

		//@brief: show the program help
		void showHelp();

		void startIdx();

		void stopIdx();

		void setImage(wxImage im) {m_imPan->setImage(im); imOrig = im; imPaint = im.Copy(); m_imPan->Refresh();}

		IndexingFrame( wxWindow* parent, wxWindowID id = wxID_ANY, const wxString& title = "EMSphInx", const wxPoint& pos = wxDefaultPosition, const wxSize& size = wxSize( 720,540 ), long style = wxDEFAULT_FRAME_STYLE|wxTAB_TRAVERSAL );

		~IndexingFrame();

		wxDECLARE_EVENT_TABLE();
};

BEGIN_EVENT_TABLE(IndexingFrame, wxFrame)
    EVT_CLOSE(IndexingFrame::OnClose)
    EVT_COMMAND(wxID_ANY, wxEVT_IndexingThread, IndexingFrame::OnThread)
END_EVENT_TABLE()

///////////////////////////////////////////////////////////////////////////
// C++ code generated with wxFormBuilder (version Oct 26 2018)
// http://www.wxformbuilder.org/
//
// PLEASE DO *NOT* EDIT THIS FILE!
///////////////////////////////////////////////////////////////////////////

///////////////////////////////////////////////////////////////////////////

#include <wx/filedlg.h>
#include <wx/aboutdlg.h>
#include <wx/choicdlg.h>
#include <wx/colordlg.h>
#include "WisdomPrompt.h"
#include "MPConvertDlg.h"
#include "constants.hpp"
#include "xtal/diagram.hpp"
#include "sht_file.hpp"

DEFINE_EVENT_TYPE(wxEVT_IndexingThread)

//@brief: load settings from a namelist file
void IndexingFrame::loadNamelist() {
	wxFileDialog opDlg(this, _("Load Namelist file"), "", "", "Namelist files (*.nml)|*.nml", wxFD_OPEN|wxFD_FILE_MUST_EXIST);
	if(opDlg.ShowModal() == wxID_CANCEL) return;//cancel

	// Keep the displayed settings intact on a failed or cancelled load.
	startWorker(Activity::Load, [this, path = opDlg.GetPath().ToStdString(wxConvUTF8)] {
		checkAccess(path);
		const auto namelist = std::filesystem::u8path(path);
		std::ifstream input(namelist);
		if(!input) throw std::runtime_error("Cannot open namelist: " + path);
		std::string text((std::istreambuf_iterator<char>(input)), {});
		// Resolve relative entries without changing the process directory.
		const auto folder = namelist.parent_path();
		auto resolve = [&](std::string& file) {
			if(!file.empty()) file = (folder / std::filesystem::u8path(file)).u8string();
		};
		warnings = loaded.from_string(text, [&](auto& scan) {
			resolve(scan.scanFile);
			checkAccess(scan.scanFile);
			return scan.readScanFile();
		});
		// Keep resolved inputs independent if the user picks a replacement file.
		loaded.ipath.clear();
		loaded.namelistPath = path;
		resolve(loaded.patFile);
		resolve(loaded.pSymFile);
		for(auto& file : loaded.masterFiles) resolve(file);
		// Display the actual destinations, including any relative opath.
		for(auto* file : {&loaded.dataFile, &loaded.vendorFile, &loaded.ipfName, &loaded.qualName}) {
			if(!file->empty()) {
				*file = loaded.opath + *file;
				resolve(*file);
			}
		}
		loaded.opath.clear();
		return !stopRequested;
	});
}

//@brief: save the current settings to a namelist file
void IndexingFrame::saveNamelist() {
	if(!m_sumPan->applyEdits(nml)) return;
	wxFileDialog svDlg(this, _("Save Namelist file"), "", "", "Namelist files (*.nml)|*.nml", wxFD_SAVE|wxFD_OVERWRITE_PROMPT);
	if(svDlg.ShowModal() == wxID_CANCEL) return;//cancel
	try {
		const auto path = svDlg.GetPath().ToStdString(wxConvUTF8);
		auto inputs = nml.masterFiles;
		inputs.insert(inputs.end(), {nml.patFile, nml.pSymFile, nml.scanFile});
		emsphinx::io::OutputFiles::write(std::filesystem::u8path(path), inputs, [&](auto& out) {out << nml.to_string();});
		nml.namelistPath = path;
	} catch(const std::exception& error) {
		wxMessageBox(wxString::FromUTF8(error.what()), "Error Saving Namelist", wxOK | wxICON_ERROR, this);
	}
}

//@brief: run the indexing wizard
void IndexingFrame::runWizard() {
	if(!m_sumPan->applyEdits(nml)) return;
#ifdef __WXMAC__
	// Restoring the wizard reads the pattern and selected masters. Let the
	// user stop a pending macOS access request before constructing any panels.
	if(!nml.patFile.empty() || !nml.masterFiles.empty()) {
		loaded = nml;
		return startWorker(Activity::Wizard, [this] {
			auto check = [this](const std::string& file) {
				try {
					checkAccess(file);
				} catch(const std::system_error& error) {
					// Allow the wizard to replace a missing input.
					if(error.code() != std::errc::no_such_file_or_directory) throw;
				}
			};
			check(loaded.patFile);
			for(const auto& file : loaded.masterFiles) check(file);
			return !stopRequested;
		});
	}
#endif
	showWizard(nml);
}

void IndexingFrame::showWizard(const emsphinx::ebsd::Namelist& settings) {
	EbsdNamelistWizard* wizard = new EbsdNamelistWizard(this, settings);
	wizard->Show();
	wizard->Connect( wxEVT_CLOSE_WINDOW, wxCloseEventHandler( IndexingFrame::WizardClosed ), NULL, this );
}

//@brief: clear wisdom
void IndexingFrame::clearWisdom() {
	wxMessageDialog dlg(this, "Delete all accumulated FFT wisdom?", "Confirm Clear FFT Wisdom", wxCENTRE|wxYES_NO|wxNO_DEFAULT);
	if(wxID_YES == dlg.ShowModal()) fft::clearWisdom<double>();
}

//@brief: build wisdom
void IndexingFrame::buildWisdom() {
	WisdomPrompt wisDlg(this);
	if(wxID_OK == wisDlg.ShowModal()) {
		//get bandwidths and create progress dialog
		std::vector<size_t> bandwidths = wisDlg.getBandwidths();//this shouldn't throws since the ok button tests it first
		const size_t bwMax = bandwidths.back();
		const size_t Nt = bwMax / 2 + 2;//number of rings in largest bandwidth grid
		std::stringstream ss;
		ss << "planning FFTs for " << Nt << " spherical grid rings";
		wxProgressDialog ringDlg("Building FFT Wisdom", ss.str(), Nt, this, wxPD_CAN_ABORT | wxPD_APP_MODAL | wxPD_AUTO_HIDE | wxPD_ELAPSED_TIME);
		ringDlg.Show();

		//plan ffts in another thread (not a pool, planning doesn't seem to be thread safe)
		std::atomic<size_t> prg;//counter for current progress
		std::atomic_flag flg;//keep working flag
		prg.store(0);
		flg.test_and_set();
		std::thread work([Nt,&prg,&flg](){
			for(size_t y = 0; y < Nt; y++) {
				fft::RealFFT<double> plan(std::max<size_t>(1, 8 * y), fft::flag::Plan::Patient);//plan the fft
				++prg;//increment completed counter
				if(!flg.test_and_set()) return;//cancelled
			}
		});

		//wait for planning to finish
		const std::chrono::milliseconds uptFreq(250);//milliseconds between updates (too long -> unresponsive, too short -> resource intensive), 0.25 ~human reaction time
		size_t curPrg = 0;
		while(curPrg != Nt) {
			ss.str("");
			ss << "planning 1D FFT for " << std::max<size_t>(1, 8 * curPrg) << " point ring";
			if(!ringDlg.Update(curPrg, ss.str())) {
				flg.clear();
				work.join();
				return;
			}
			curPrg = prg.load();
		}
		work.join();
		ringDlg.Update(Nt);

		//now do the same thing for the 3D ffts
		ss.str("");
		ss << "planning 3D FFTs for " << bandwidths.size() << " bandwidths";
		wxProgressDialog euDlg("Building FFT Wisdom", ss.str(), bandwidths.size(), this, wxPD_CAN_ABORT | wxPD_APP_MODAL | wxPD_AUTO_HIDE | wxPD_ELAPSED_TIME);
		euDlg.Show();

		//plan ffts in another thread (not a pool, planning doesn't seem to be thread safe)
		prg.store(0);
		flg.test_and_set();
		work = std::thread([&bandwidths,&prg,&flg](){
			for(const size_t& bw : bandwidths) {
				fft::SepRealFFT3D<double> plan(bw, fft::flag::Plan::Patient);
				++prg;//increment completed counter
				if(!flg.test_and_set()) return;//cancelled
			}
		});

		//wait for planning to finish
		curPrg = 0;
		while(curPrg != bandwidths.size()) {
			ss.str("");
			ss << "planning 3D FFT for bandwidth " << bandwidths[curPrg];
			if(!euDlg.Update(curPrg, ss.str())) {
				flg.clear();
				work.join();
				return;
			}
			curPrg = prg.load();
		}
		work.join();
	}
}

//@brief: load wisdom
void IndexingFrame::loadWisdom() {
	wxFileDialog opDlg(this, _("Import Wisdom file"), "", "", "", wxFD_OPEN|wxFD_FILE_MUST_EXIST);
	if(opDlg.ShowModal() == wxID_CANCEL) return;//cancel
	try {
		fft::loadWisdom<double>(opDlg.GetPath().ToStdString(wxConvUTF8).c_str());
	} catch (std::exception& e) {
		wxMessageDialog msgDlg(this, e.what(), "Error Importing Wisdom");
		msgDlg.ShowModal();
	}
}

//@brief: save wisdom
void IndexingFrame::saveWisdom() {
	wxFileDialog svDlg(this, _("Export Wisdom file"), "", "", "", wxFD_SAVE|wxFD_OVERWRITE_PROMPT);
	if(svDlg.ShowModal() == wxID_CANCEL) return;//cancel
	try {
		fft::saveWisdom<double>(svDlg.GetPath().ToStdString(wxConvUTF8).c_str());
	} catch (std::exception& e) {
		wxMessageDialog msgDlg(this, e.what(), "Error Exporting Wisdom");
		msgDlg.ShowModal();
	}
}

//@brief: run mp2sht prompt
void IndexingFrame::mp2sht() {
	MpConvertDialog dlg(this);
	if(wxID_OK == dlg.ShowModal()) {
		//build progress dialog
		wxProgressDialog prgDlg("Converting Master Pattern", "Reading EMsoft master pattern", 100, this, wxPD_APP_MODAL | wxPD_AUTO_HIDE);
		prgDlg.Show();
		prgDlg.Update(0);

		// Read controls on the UI thread and report errors there after joining.
		const auto input = dlg.getInput(), output = dlg.getOutput();
		const auto formula = dlg.getFormula(), name = dlg.getName(), symbol = dlg.getSSyb();
		const size_t bw = dlg.getBw();
		std::string failure;
		std::atomic<int> status{0};
		std::thread work([=, &status, &failure](){
			try {
				//read the master pattern
				status.store(0);
				emsphinx::MasterPattern<double> mp(input);

				//do the harmonic transform
				status.store(1);
				const bool nrm = true;
				emsphinx::MasterSpectra<double> spec(mp, bw, nrm);

				//read the metadata
				status.store(2);
				float fprm[25];
				int32_t iprm[11];
				iprm[1] = (int32_t) sht::Modality::EBSD;
				iprm[2] = bw;
				fprm[0] = (float) spec.getKv ();
				fprm[1] = (float) spec.getSig();
				fprm[2] = 0.0f;
				fprm[3] = 0.0f;

				//read in crystal data
				H5::H5File file(input, H5F_ACC_RDONLY);
				file.openGroup("CrystalData").openDataSet("SpaceGroupNumber" ).read(iprm + 3, H5::PredType::NATIVE_INT32); iprm[0] = iprm[3];//effective space group
				file.openGroup("CrystalData").openDataSet("SpaceGroupSetting").read(iprm + 4, H5::PredType::NATIVE_INT32);
				file.openGroup("CrystalData").openDataSet("LatticeParameters").read(fprm + 4, H5::PredType::NATIVE_FLOAT);
				file.openGroup("CrystalData").openDataSet("Natomtypes"       ).read(iprm + 5, H5::PredType::NATIVE_INT32);
				std::vector<int32_t> aTy(iprm[5]);
				std::vector<float> aCd(iprm[5] * 5);
				file.openGroup("CrystalData").openDataSet("AtomData" ).read(aCd .data(), H5::PredType::NATIVE_FLOAT);
				file.openGroup("CrystalData").openDataSet("Atomtypes").read(aTy.data(), H5::PredType::NATIVE_INT32);

				//read in simulation data
				file.openGroup("NMLparameters").openGroup("MCCLNameList"      ).openDataSet("sig"       ).read(fprm + 10, H5::PredType::NATIVE_FLOAT);
				fprm[11] = NAN;//sig end
				fprm[12] = NAN;//sig step
				file.openGroup("NMLparameters").openGroup("MCCLNameList"      ).openDataSet("omega"     ).read(fprm + 13, H5::PredType::NATIVE_FLOAT);
				file.openGroup("NMLparameters").openGroup("MCCLNameList"      ).openDataSet("EkeV"      ).read(fprm + 14, H5::PredType::NATIVE_FLOAT);
				file.openGroup("NMLparameters").openGroup("MCCLNameList"      ).openDataSet("Ehistmin"  ).read(fprm + 15, H5::PredType::NATIVE_FLOAT);
				file.openGroup("NMLparameters").openGroup("MCCLNameList"      ).openDataSet("Ebinsize"  ).read(fprm + 16, H5::PredType::NATIVE_FLOAT);
				file.openGroup("NMLparameters").openGroup("MCCLNameList"      ).openDataSet("depthmax"  ).read(fprm + 17, H5::PredType::NATIVE_FLOAT);
				file.openGroup("NMLparameters").openGroup("MCCLNameList"      ).openDataSet("depthstep" ).read(fprm + 18, H5::PredType::NATIVE_FLOAT);
				fprm[19] = std::numeric_limits<float>::infinity();//thickness
				file.openGroup("NMLparameters").openGroup("BetheList"         ).openDataSet("c1"        ).read(fprm + 20, H5::PredType::NATIVE_FLOAT);
				file.openGroup("NMLparameters").openGroup("BetheList"         ).openDataSet("c2"        ).read(fprm + 21, H5::PredType::NATIVE_FLOAT);
				file.openGroup("NMLparameters").openGroup("BetheList"         ).openDataSet("c3"        ).read(fprm + 22, H5::PredType::NATIVE_FLOAT);
				file.openGroup("NMLparameters").openGroup("BetheList"         ).openDataSet("sgdbdiff"  ).read(fprm + 23, H5::PredType::NATIVE_FLOAT);
				file.openGroup("NMLparameters").openGroup("EBSDMasterNameList").openDataSet("dmin"      ).read(fprm + 24, H5::PredType::NATIVE_FLOAT);

				file.openGroup("NMLparameters").openGroup("MCCLNameList"      ).openDataSet("totnum_el" ).read(iprm +  6, H5::PredType::NATIVE_INT32);
				file.openGroup("NMLparameters").openGroup("MCCLNameList"      ).openDataSet("multiplier").read(iprm +  7, H5::PredType::NATIVE_INT32);
				file.openGroup("NMLparameters").openGroup("MCCLNameList"      ).openDataSet("numsx"     ).read(iprm +  8, H5::PredType::NATIVE_INT32);
				file.openGroup("NMLparameters").openGroup("EBSDMasterNameList").openDataSet("npx"       ).read(iprm +  9, H5::PredType::NATIVE_INT32);
				iprm[10] = 1;//lattitude grid type

				//assemble file
				status.store(3);
				sht::File shtFile;
				std::string doi = "https://doi.org/10.1016/j.ultramic.2019.112841";
				std::string note = "created with EMSphinxEBSD";
				char emVers[8] = "5_0_0_0";
				const auto cprm = formula + std::string(5, '\0');
				shtFile.initFileEMsoft(iprm, fprm, doi.c_str(), note.c_str(), (double*)spec.data());//initialize header + harmonics
				shtFile.addDataEMsoft(iprm + 3, fprm + 4, aTy.data(), aCd.data(), emVers, cprm.c_str());//add crystal + simulation data
				// The pinned SHTfile reader stops at the first null separator.
				auto& crystal = shtFile.mpData.xtals.back();
				crystal.setName(name);
				crystal.setStructSym(symbol);
				emsphinx::io::OutputFiles::write(output, {input}, [&](auto& out) {shtFile.write(out);});
			} catch(const H5::Exception& error) {
				failure = error.getDetailMsg();
			} catch(const std::exception& error) {
				failure = error.what();
			} catch (...) {
				failure = "Unknown error converting the master pattern";
			}
			status.store(-1);
		});

		//wait for work to finish
		int vStat = 0;
		while(vStat != -1) {
			std::this_thread::sleep_for(std::chrono::milliseconds(50));
			switch(vStat) {
				case 0: prgDlg.Update(0); break;
				case 1: prgDlg.Update(10, "Computing spherical harmonic transform"); break;
				case 2: prgDlg.Update(90, "Reading simulation metadata"); break;
				case 3: prgDlg.Update(95, "Writing output"); break;
			}
			vStat = status.load();
		}
		work.join();
		prgDlg.Update(100);
		if(!failure.empty())
			wxMessageBox(wxString::FromUTF8(failure), "Error Converting Master Pattern", wxOK | wxICON_ERROR, this);
	}
}

void IndexingFrame::sht2im() {
	//get input file
	wxFileDialog opDlg(this, _("Select Master Pattern"), "", "", "spherical harmonic transform (*.sht)|*.sht", wxFD_OPEN|wxFD_FILE_MUST_EXIST);
	if(opDlg.ShowModal() == wxID_CANCEL) return;//cancel

	try {
		//read in the master spectrum and reconstruct square legendre projection
		emsphinx::MasterSpectra<double> spec(opDlg.GetPath().ToStdString(wxConvUTF8));
		const size_t dim = spec.getBw() + (spec.getBw() % 2 == 0 ? 3 : 2);
		emsphinx::MasterPattern<double> mp(dim);
		mp.lyt = emsphinx::square::Layout::Legendre;
		mp.setPhase(spec.phase());
		emsphinx::square::DiscreteSHT<double> sht(dim, spec.getBw(), emsphinx::square::Layout::Legendre);
		sht.synthesize(spec.data(), mp.nh.data(), mp.sh.data());//now we have a real space square legendre master pattern

		//get annotation color
		wxColourData cData;
		cData.SetColour(wxColor(0xA0, 0x00, 0x00));
		wxColourDialog clrDlg(this, &cData);
		if(clrDlg.ShowModal() == wxID_CANCEL) return;
		svg::Color clr(
			double(clrDlg.GetColourData().GetColour().Red  ()) / 255,
			double(clrDlg.GetColourData().GetColour().Green()) / 255,
			double(clrDlg.GetColourData().GetColour().Blue ()) / 255
			//svg::Color doesn't have alpha
		);

		//build diagram
		xtal::Diagram::Type t = xtal::Diagram::Type::Stereo;
		xtal::Diagram nh(mp.toLambert(), clr, t);

		emsphinx::io::OutputFiles outputs;
		const auto save = [&](bool north, const wxString& title) {
			wxFileDialog dialog(this, title, "", "", "scalable vector graphics (*.svg)|*.svg", wxFD_SAVE|wxFD_OVERWRITE_PROMPT);
			if(dialog.ShowModal() == wxID_CANCEL) return false;
			const auto path = dialog.GetPath().ToStdString(wxConvUTF8);
			std::ofstream out(outputs.add(path, {opDlg.GetPath().ToStdString(wxConvUTF8)}));
			out << nh.getHemi(north);
			out.close();
			if(!out) throw std::runtime_error("failed to write " + path);
			return true;
		};
		const bool mirror = mp.pointGroup().zMirror();
		if(!save(true, mirror ? _("Output File") : _("Northern Hemisphere"))) return;
		if(!mirror && !save(false, _("Southern Hemisphere"))) return;
		outputs.publish();
	} catch (std::exception& e) {
		wxMessageDialog msgDlg(this, e.what(), "Error Creating Diagram");
		msgDlg.ShowModal();
	}
}

void IndexingFrame::WizardClosed(wxCloseEvent& event) {
	EbsdNamelistWizard* wizard = (EbsdNamelistWizard*) event.GetEventObject();
	if(wizard->isFinished()) {
		if(symmetryDialog) symmetryDialog->Close();
		m_sumPan->setNamelist(wizard->getNamelist());
		nml = wizard->getNamelist();
		wxImage im = wizard->getMap();
		setImage(im);
	} else {
	}
	event.Skip();
}

//@brief: run the about window
void IndexingFrame::showAbout() {
	wxAboutDialogInfo aboutInfo;
	aboutInfo.SetName("EMSphInx");
	aboutInfo.SetVersion(emsphinx::GitBranch + "-" + emsphinx::GitHash);//the ":" in Version seems to cause display issues...
	aboutInfo.SetDescription(_("Spherical Harmonics EBSD Indexing"));
	aboutInfo.SetCopyright("\
EMSphInx: (C) 2019 De Graef Group, Carnegie Mellon University\n\
crystallography: (C) 2015-2019 William C. Lenthe\n\
utilities: (C) 2018-2019 William C. Lenthe\n\
wxWidgets: (C) 1998-2005 Julian Smart, Robert Roebling et al\n\
FFTW: (C) 2003, 2007-11 Matteo Frigo, Massachusetts Institute of Technology\n\
miniz: (C) 2013-2014 RAD Game Tools and Valve Software\n\
miniz: (C) 2010-2014 Rich Geldreich and Tenacious Software LLC\n\
");
	aboutInfo.SetWebSite("https://github.com/EMsoft-org/Emsphinx");
	aboutInfo.AddDeveloper("William C. Lenthe");
	aboutInfo.AddArtist("William C. Lenthe");
	aboutInfo.SetLicense("\
GPL-2.0 (https://www.gnu.org/licenses/old-licenses/gpl-2.0.html)\n\
with BSD-3 components, see the license file for details\n\
Interested in a commercial license? Contact:\n\
\n\
Center for Technology Transfer and Enterprise Creation\n\
4615 Forbes Avenue, Suite 302\n\
Pittsburgh, PA 15213\n\
\n\
phone: 412.268.7393\n\
email: innovation@cmu.edu\n\
website: https://www.cmu.edu/cttec/");
    wxAboutBox(aboutInfo);
}

//@brief      : run the references
//@param force: should the references be shown even if the dialog was previously silenced
void IndexingFrame::showRefs(const bool force) {
	if(!force && wxFileExists(getUserAppDataDir() + "silenced")) return;
	// The menu can be used before indexing, when none of the master files
	// have been authorized yet. Keep these reads off the event thread too.
	std::vector<std::string> masters;
	for(const auto& file : m_sumPan->getMP()) masters.push_back(file.ToStdString(wxConvUTF8));
	startWorker(Activity::Citations, [this, masters = std::move(masters)] {
		std::string doi, crystals;
		for(const auto& path : masters) {
			if(stopRequested) return false;
			try {
				checkAccess(path);
			} catch(const std::system_error& error) {
				if(error.code() == std::errc::no_such_file_or_directory) continue;
				throw;
			}
			std::ifstream input(path, std::ios::binary);
			if(!input) continue;
			sht::File file;
			file.read(input);
			if(file.header.doiLen()) doi += file.header.doi.substr(0, file.header.doiLen()) + '\n';
			for(const auto& crystal : file.mpData.xtals)
				if(crystal.refsLen()) crystals += crystal.refs.substr(0, crystal.refsLen()) + '\n';
		}
		references = "indexing:\n" + emsphinx::references::LentheIdx
		           + "\nmaster pattern file format:\n" + emsphinx::references::LentheFile
		           + "\npseudo-symmetry:\n" + emsphinx::references::LenthePS;
		if(!doi.empty()) references += "\nmaster patterns:\n" + doi;
		if(!crystals.empty()) references += "\ncrystal structures:\n" + crystals;
		return !stopRequested;
	});
}

void IndexingFrame::displayRefs() {
	const std::string silFil = getUserAppDataDir() + "silenced";
	const bool silenced = wxFileExists(silFil);
	BibtexDialog dialog(references, this);
	dialog.Silence(silenced);
	dialog.ShowModal();
	if(dialog.Silence() && !silenced) {
		std::ofstream os(silFil);
	} else if(!dialog.Silence() && silenced) {
		remove(silFil.c_str());
	}
}

//@brief: show the program help
void IndexingFrame::showHelp() {
	if(!wxLaunchDefaultBrowser("https://emsphinx.readthedocs.io/")) {
		wxMessageDialog msgDlg(this, "Please visit https://emsphinx.readthedocs.io/ for documentation", "Error Launching Browser");
		msgDlg.ShowModal();
	}
}

void IndexingFrame::post(int status, const wxString& message) {
	auto* event = new wxCommandEvent(wxEVT_IndexingThread);
	event->SetInt(status);
	event->SetString(message);
	wxQueueEvent(this, event);
}

void IndexingFrame::checkAccess(const std::string& path, bool output) {
#ifdef __WXMAC__
	if(path.empty()) return;
	post(IdxMessage, "Checking access to " + wxString::FromUTF8(path));
	if(!access.check(path, output, stopRequested)) throw emsphinx::ebsd::SetupCancelled{};
#endif
}

void IndexingFrame::setBusy(bool busy) {
	// File commands can replace the preview, Tools changes FFTW state,
	// and Citations reads the master files.
	for(size_t i = 0; i < m_menubar->GetMenuCount(); ++i) m_menubar->EnableTop(i, !busy);
	m_sumPan->EnableEditing(!busy);
	m_btn->SetLabel(busy ? "Stop" : "Start");
	m_btn->Enable(true);
}

void IndexingFrame::startWorker(Activity next, std::function<bool()> work) {
	activity = next;
	setBusy(true);
	previousStatus = m_statBar->GetStatusText();
	if(activity == Activity::Load || activity == Activity::Index) m_prog->SetValue(0);
	switch(activity) {
		case Activity::Load: m_statBar->SetStatusText("Reading Namelist"); break;
		case Activity::Index: m_statBar->SetStatusText("Initializing Indexers"); break;
		case Activity::Citations: m_statBar->SetStatusText("Reading Citations"); break;
		case Activity::Wizard: m_statBar->SetStatusText("Checking Wizard Inputs"); break;
	}
	stopRequested = false;
	try {
		idxThd = std::thread([this, work = std::move(work)] {
			try {
				// Finish cleanup (including staging) before queuing completion.
				if(work()) return post(IdxCmplt, "");
			} catch(const emsphinx::ebsd::SetupCancelled&) {
				// Same UI transition as cancellation during indexing.
			} catch(const H5::Exception& error) {
				return post(IdxError, error.getDetailMsg());
#ifdef __WXMAC__
			} catch(const std::system_error& error) {
				const auto code = error.code();
				const bool denied = code == std::errc::permission_denied || code == std::errc::operation_not_permitted
				                 || code == std::errc::timed_out;
				return post(denied ? IdxAccess : IdxError, wxString::FromUTF8(error.what()));
#endif
			} catch(const std::exception& error) {
				return post(IdxError, error.what());
			} catch(...) {
				return post(IdxError, "Unexpected worker failure");
			}
			post(IdxExit, "");
		});
	} catch(const std::exception& error) {
		setBusy(false);
		m_statBar->SetStatusText("Unable to start worker");
		wxMessageBox(error.what(), "Unable to start worker", wxOK | wxICON_ERROR, this);
	}
}

void IndexingFrame::OnClose(wxCloseEvent& event) {
	if(idxThd.joinable() && event.CanVeto()) {
		closing = true;
		stopIdx();
		event.Veto(); // Keep processing events until the worker releases the preview.
	} else {
		event.Skip();
	}
}

void IndexingFrame::showSymmetryWarning(const wxString& message) {
	auto* dialog = new wxDialog(this, wxID_ANY, "Symmetry warning", wxDefaultPosition,
	                            wxDefaultSize, wxDEFAULT_DIALOG_STYLE | wxRESIZE_BORDER);
	symmetryDialog = dialog;
	auto* text = new wxTextCtrl(dialog, wxID_ANY, message, wxDefaultPosition, dialog->FromDIP(wxSize(640, 265)),
	                            wxTE_MULTILINE | wxTE_READONLY | wxTE_WORDWRAP);
	auto* copy = new wxButton(dialog, wxID_ANY, "Copy to Clipboard");
	auto* close = new wxButton(dialog, wxID_CLOSE);
	auto* buttons = new wxBoxSizer(wxHORIZONTAL);
	buttons->Add(copy);
	buttons->AddStretchSpacer();
	buttons->Add(close);
	auto* layout = new wxBoxSizer(wxVERTICAL);
	layout->Add(text, 1, wxEXPAND | wxALL, 10);
	layout->Add(buttons, 0, wxEXPAND | wxLEFT | wxRIGHT | wxBOTTOM, 10);
	dialog->SetSizerAndFit(layout);
	copy->Bind(wxEVT_BUTTON, [text](wxCommandEvent&) {
		wxClipboardLocker clipboard;
		if(!clipboard) return;
		wxTheClipboard->SetData(new wxTextDataObject(text->GetValue()));
	});
	close->Bind(wxEVT_BUTTON, [dialog](wxCommandEvent&) { dialog->Close(); });
	dialog->SetEscapeId(wxID_CLOSE);
	dialog->Bind(wxEVT_CLOSE_WINDOW, [dialog](wxCloseEvent&) { dialog->Destroy(); });
	dialog->CentreOnParent();
	dialog->Show();
}

void IndexingFrame::OnThread(wxCommandEvent& event) {
	const int status = event.GetInt();
	const bool done = status == IdxCmplt || status == IdxExit || status == IdxError || status == IdxAccess;
	if(done) {
		idxThd.join();
		if(closing) {
			Close();
			return;
		}
		setBusy(false);
	} else if(stopRequested) {
		return;
	}

	if(status == IdxSymmetryWarning) return showSymmetryWarning(event.GetString());
	if(!done) m_statBar->SetStatusText(event.GetString());
	if(status == IdxMessage) return;
	if(activity == Activity::Index) {
		m_prog->SetValue(done ? (status == IdxCmplt ? 100 : 0) : status);
		{
			std::unique_lock<std::shared_mutex> lock(previewMutex);
			m_imPan->setImage(imPaint);
		}
		m_imPan->Refresh();
		m_imPan->paintNow();
	}
	if(!done) return;
	if(activity == Activity::Citations || activity == Activity::Wizard) m_statBar->SetStatusText(previousStatus);
	if(status == IdxCmplt) {
		if(activity == Activity::Citations) return displayRefs();
		if(activity == Activity::Wizard) return showWizard(loaded);
		if(activity == Activity::Index) {
			m_statBar->SetStatusText("Indexing Complete. " + wxString::FromUTF8(indexSummary));
			return showRefs(false);
		}
		if(symmetryDialog) symmetryDialog->Close();
		nml = std::move(loaded);
		m_sumPan->setNamelist(nml);
		m_statBar->SetStatusText("Namelist Loaded");
		if(!warnings.empty()) wxMessageBox("Unused parameters: " + warnings, "Namelist Warnings", wxOK, this);
	} else if(status == IdxExit) {
		if(activity == Activity::Load) m_statBar->SetStatusText("Load Cancelled");
		if(activity == Activity::Index) m_statBar->SetStatusText("Indexing Stopped");
	} else if(status == IdxError) {
		if(activity != Activity::Citations) m_statBar->SetStatusText(event.GetString());
		const wxString title = activity == Activity::Index ? "Error Indexing" :
		                       activity == Activity::Wizard ? "Error Opening Wizard" :
		                       activity == Activity::Load ? "Error Reading Namelist" : "Error Reading Citations";
		wxMessageBox(event.GetString(), title, wxOK | wxICON_ERROR, this);
#ifdef __WXMAC__
	} else if(status == IdxAccess) {
		if(activity != Activity::Citations) m_statBar->SetStatusText("File access unavailable");
		wxMessageDialog prompt(this, event.GetString() +
			"\n\nCheck for a macOS permission prompt or select the files named in the namelist, then retry. "
			"Selecting files will not change the indexing settings.", "File Access", wxYES_NO | wxICON_WARNING);
		prompt.SetYesNoLabels("Select Files…", "Cancel");
		if(prompt.ShowModal() == wxID_YES) {
			wxFileDialog files(this, "Select the referenced files to allow access", "", "", wxFileSelectorDefaultWildcardStr,
			                   wxFD_OPEN | wxFD_FILE_MUST_EXIST | wxFD_MULTIPLE);
			if(files.ShowModal() == wxID_OK) {
				wxArrayString paths;
				files.GetPaths(paths);
				for(const auto& path : paths) access.selected(path.ToStdString(wxConvUTF8));
			}
		}
#endif
	}
}

void IndexingFrame::startIdx() {
	if(!m_sumPan->applyEdits(nml)) return;

	//make sure we have a scan (most parameters are sanity checked during indexing, but rescaling an empty image throws)
	if(nml.scanDims[0] < 1 || nml.scanDims[1] < 1) {
		wxMessageDialog msgDlg(this, "Empty scan (0 pixels)", "Error Indexing");
		msgDlg.ShowModal();//make sure user sees message (since it will be overwritten with "Indexing Stopped")
		return;
	}

	//make sure the image is the right size
	if( !imOrig.IsOk() || imOrig.GetWidth() != nml.scanDims[0] || imOrig.GetHeight() != nml.scanDims[1]) {
		imOrig = wxImage (nml.scanDims[0], nml.scanDims[1]);
		imOrig.SetAlpha();
		unsigned char* pAlpha = imOrig.GetAlpha();
		std::fill(pAlpha, pAlpha + nml.scanDims[0] * nml.scanDims[1], 0xFF);
		setImage(imOrig);
	}

	// Keep the RGB storage stable until the last worker has stopped.
	if(symmetryDialog) symmetryDialog->Close();
	imPaint = imOrig.Copy();
	auto* pixels = reinterpret_cast<char*>(imPaint.GetData());
	startWorker(Activity::Index, [this, settings = nml, pixels] {
		settings.sanityCheck();
#ifdef __WXMAC__
		for(const auto& file : settings.masterFiles) checkAccess(file);
		checkAccess(settings.pSymFile);
		checkAccess(settings.patFile);
		for(const auto* file : {&settings.vendorFile, &settings.ipfName, &settings.qualName, &settings.dataFile})
			if(!file->empty()) checkAccess(settings.opath + *file, true);
		post(IdxMessage, "Initializing Indexers");
#endif
		emsphinx::ebsd::RunOptions options;
		options.interval = std::chrono::milliseconds(250);
		options.stop = &stopRequested;
		emsphinx::ebsd::IndexingData<double> scan(settings, pixels, &previewMutex, options);
		const auto warning = emsphinx::ebsd::symmetryWarnings(settings, scan.phases, scan.sampling, scan.risks);
		if(!warning.empty()) post(IdxSymmetryWarning, wxString::FromUTF8(warning).Trim());
		options.progress = [&](const emsphinx::ebsd::IndexingProgress& progress) {
			std::ostringstream text;
			Timer::Timer::PrintSeconds(progress.seconds, text);
			text << " elapsed, ";
			if(progress.completed) {
				Timer::Timer::PrintSeconds(progress.remaining(), text);
				text << " remaining";
			} else {
				text << "estimating time remaining";
			}
			text << " (" << std::fixed << std::setprecision(2) << progress.rate() << " pat/s, "
			     << scan.threadCount << (scan.threadCount == 1 ? " worker)" : " workers)");
			if(scan.droppedThreads) text << ", limited by memory";
			post(std::min(100, int(progress.fraction() * 100 + 0.5)), text.str());
		};
		const auto result = scan.run(options);
		indexSummary = result.matchSummary(); // Read by the UI after joining this worker.
		return !result.cancelled;
	});
}

void IndexingFrame::stopIdx() {
	stopRequested = true;
	m_statBar->SetStatusText("Stop Requested");
	m_btn->Enable(false);
}

IndexingFrame::IndexingFrame( wxWindow* parent, wxWindowID id, const wxString& title, const wxPoint& pos, const wxSize& size, long style ) : wxFrame( parent, id, title, pos, size, style ) {
	//build menus
	m_menubar  = new wxMenuBar( 0 );
	m_menuFile = new wxMenu();
	m_menuTool = new wxMenu();
	m_menuWisd = new wxMenu();
	m_menuHelp = new wxMenu();

	//build menu items
	wxMenuItem* m_menuWisI       = new wxMenuItem( m_menuTool, wxID_ANY  , wxString( wxT("FFTW Wisdom"                 ) )                            , wxEmptyString                              , wxITEM_NORMAL, m_menuWisd );
	wxMenuItem* m_menuFileOpen   = new wxMenuItem( m_menuFile, wxID_ANY  , wxString( wxT("Open..."                     ) ) + wxT('\t') + wxT("ctrl+o"), wxString( wxT("load a namelist file"      ) ), wxITEM_NORMAL );
	wxMenuItem* m_menuFileSaveAs = new wxMenuItem( m_menuFile, wxID_ANY  , wxString( wxT("Save As..."                  ) ) + wxT('\t') + wxT("ctrl+s"), wxString( wxT("export a namelist file"    ) ), wxITEM_NORMAL );
	wxMenuItem* m_menuFileWizard = new wxMenuItem( m_menuFile, wxID_ANY  , wxString( wxT("Wizard..."                   ) ) + wxT('\t') + wxT("ctrl+w"), wxString( wxT("launch nml builder"        ) ), wxITEM_NORMAL );

	wxMenuItem* m_menuWisClear   = new wxMenuItem( m_menuTool, wxID_ANY  , wxString( wxT("Clear Wisdom"                ) )                            , wxString( wxT("clear accumulated wisdom"  ) ), wxITEM_NORMAL );
	wxMenuItem* m_menuWisBuild   = new wxMenuItem( m_menuTool, wxID_ANY  , wxString( wxT("Build Wisdom..."             ) )                            , wxString( wxT("compute wisdom"            ) ), wxITEM_NORMAL );
	wxMenuItem* m_menuWisImprt   = new wxMenuItem( m_menuTool, wxID_ANY  , wxString( wxT("Import Wisdom..."            ) )                            , wxString( wxT("load wisdom from file"     ) ), wxITEM_NORMAL );
	wxMenuItem* m_menuWisExprt   = new wxMenuItem( m_menuTool, wxID_ANY  , wxString( wxT("Export Wisdom..."            ) )                            , wxString( wxT("export wisdom to file"     ) ), wxITEM_NORMAL );
	wxMenuItem* m_menuMp2Sht     = new wxMenuItem( m_menuTool, wxID_ANY  , wxString( wxT("Convert Master Pattern..."   ) )                            , wxString( wxT("*.h5 to *.sht"             ) ), wxITEM_NORMAL );
	wxMenuItem* m_menuSht2Im     = new wxMenuItem( m_menuTool, wxID_ANY  , wxString( wxT("Extract Master Projection...") )                            , wxString( wxT("*.sht to *.png hemispheres") ), wxITEM_NORMAL );

	wxMenuItem* m_menuHelpAbout  = new wxMenuItem( m_menuHelp, wxID_ABOUT, wxString( wxT("About"       )                 )                            , wxString( wxT("about this software"       ) ), wxITEM_NORMAL );
	wxMenuItem* m_menuHelpRefs   = new wxMenuItem( m_menuHelp, wxID_ANY  , wxString( wxT("Citations...")                 )                            , wxString( wxT("relevant literature"       ) ), wxITEM_NORMAL );
	wxMenuItem* m_menuHelpHelp   = new wxMenuItem( m_menuHelp, wxID_HELP , wxString( wxT("Help..."     )                 )                            , wxString( wxT("documentation browser"     ) ), wxITEM_NORMAL );

	//set menu item bitmaps
	m_menuFileOpen  ->SetBitmap( wxArtProvider::GetBitmap( wxART_FILE_OPEN   , wxART_MENU ) );
	m_menuFileSaveAs->SetBitmap( wxArtProvider::GetBitmap( wxART_FILE_SAVE_AS, wxART_MENU ) );
	m_menuFileWizard->SetBitmap( wxNullBitmap                                               );
	m_menuWisClear  ->SetBitmap( wxArtProvider::GetBitmap( wxART_DELETE      , wxART_MENU ) );
	m_menuWisBuild  ->SetBitmap( wxNullBitmap                                               );
	m_menuWisImprt  ->SetBitmap( wxArtProvider::GetBitmap( wxART_FILE_OPEN   , wxART_MENU ) );
	m_menuWisExprt  ->SetBitmap( wxArtProvider::GetBitmap( wxART_FILE_SAVE_AS, wxART_MENU ) );
	m_menuHelpAbout ->SetBitmap( wxArtProvider::GetBitmap( wxART_INFORMATION , wxART_MENU ) );
	m_menuHelpRefs  ->SetBitmap( wxNullBitmap                                               );
	m_menuHelpHelp  ->SetBitmap( wxArtProvider::GetBitmap( wxART_HELP_BOOK   , wxART_MENU ) );

	//assemble file menu
	m_menuFile->Append( m_menuFileOpen   );
	m_menuFile->Append( m_menuFileSaveAs );
	m_menuFile->Append( m_menuFileWizard );
	m_menubar ->Append( m_menuFile, wxT("File") );

	//assemble tool menu
	m_menuTool->Append( m_menuWisClear );
	m_menuTool->Append( m_menuWisBuild );
	m_menuTool->Append( m_menuWisImprt );
	m_menuTool->Append( m_menuWisExprt );
	m_menuTool->AppendSeparator();
	m_menuTool->Append( m_menuMp2Sht   );
	m_menuTool->Append( m_menuSht2Im   );

	m_menubar ->Append( m_menuTool, wxT("Tools") );

	//assemble help menu
	m_menuHelp->Append( m_menuHelpAbout );
	m_menuHelp->Append( m_menuHelpRefs  );
	m_menuHelp->Append( m_menuHelpHelp  );
	m_menubar ->Append( m_menuHelp, wxT("Help") );

	this->SetMenuBar( m_menubar );

	//create splitter window
	m_split = new wxSplitterWindow( this, wxID_ANY, wxDefaultPosition, wxDefaultSize, wxSP_3DSASH|wxSP_LIVE_UPDATE );
	m_split->SetSashGravity(0.5); // Give both the preview and settings room as the frame grows.
	m_split->SetMinimumPaneSize(50);

	//create image + indexing parameters and add to splitter
	m_imPan  = new wxImagePanel    ( m_split, wxID_ANY,              wxDefaultPosition, wxDefaultSize, wxTAB_TRAVERSAL );
	m_sumPan = new EbsdSummaryPanel( m_split, wxID_ANY,              wxDefaultPosition, wxDefaultSize, wxTAB_TRAVERSAL );
	m_split->SplitVertically(m_imPan, m_sumPan);

	//create sizers and assemble
	wxBoxSizer* vSizer = new wxBoxSizer( wxVERTICAL   );
	wxBoxSizer* hSizer = new wxBoxSizer( wxHORIZONTAL );
	vSizer->Add( m_split, 1, wxEXPAND, 5 );
	vSizer->Add( hSizer , 0, wxEXPAND, 5 );

	//build and assemble controls
	m_prog   = new wxGauge         ( this, wxID_ANY, 100        , wxDefaultPosition, wxDefaultSize, wxGA_HORIZONTAL );
	m_btn    = new wxButton        ( this, wxID_ANY, wxT("Start"), wxDefaultPosition, wxDefaultSize, 0 );
	m_prog->SetValue( 0 );
	m_prog->SetRange( 100 );
	hSizer->Add( m_prog  , 1, wxEXPAND, 0 );
	hSizer->Add( m_btn   , 0, wxEXPAND, 0 );

	//layout
	m_statBar = this->CreateStatusBar( 1, wxSTB_ELLIPSIZE_END|wxSTB_SIZEGRIP, wxID_ANY );
	SetSizer(vSizer);
	SetMinClientSize(vSizer->GetMinSize());
	SetClientSize(size);
	this->Centre( wxBOTH );

	// Connect Events
	m_btn->Connect( wxEVT_COMMAND_BUTTON_CLICKED, wxCommandEventHandler( IndexingFrame::OnBtn ), NULL, this );
	m_menuFile->Bind(wxEVT_COMMAND_MENU_SELECTED, wxCommandEventHandler( IndexingFrame::OnFileOpen   ), this, m_menuFileOpen  ->GetId());
	m_menuFile->Bind(wxEVT_COMMAND_MENU_SELECTED, wxCommandEventHandler( IndexingFrame::OnFileLoad   ), this, m_menuFileSaveAs->GetId());
	m_menuFile->Bind(wxEVT_COMMAND_MENU_SELECTED, wxCommandEventHandler( IndexingFrame::OnFileWizard ), this, m_menuFileWizard->GetId());
	m_menuTool->Bind(wxEVT_COMMAND_MENU_SELECTED, wxCommandEventHandler( IndexingFrame::OnClearWisdom), this, m_menuWisClear  ->GetId());
	m_menuTool->Bind(wxEVT_COMMAND_MENU_SELECTED, wxCommandEventHandler( IndexingFrame::OnBuildWisdom), this, m_menuWisBuild  ->GetId());
	m_menuTool->Bind(wxEVT_COMMAND_MENU_SELECTED, wxCommandEventHandler( IndexingFrame::OnLoadWisdom ), this, m_menuWisImprt  ->GetId());
	m_menuTool->Bind(wxEVT_COMMAND_MENU_SELECTED, wxCommandEventHandler( IndexingFrame::OnSaveWisdom ), this, m_menuWisExprt  ->GetId());
	m_menuTool->Bind(wxEVT_COMMAND_MENU_SELECTED, wxCommandEventHandler( IndexingFrame::OnMp2Sht     ), this, m_menuMp2Sht    ->GetId());
	m_menuTool->Bind(wxEVT_COMMAND_MENU_SELECTED, wxCommandEventHandler( IndexingFrame::OnSht2Im     ), this, m_menuSht2Im    ->GetId());
	m_menuHelp->Bind(wxEVT_COMMAND_MENU_SELECTED, wxCommandEventHandler( IndexingFrame::OnHelpAbout  ), this, wxID_ABOUT);
	m_menuHelp->Bind(wxEVT_COMMAND_MENU_SELECTED, wxCommandEventHandler( IndexingFrame::OnHelpRefs   ), this, m_menuHelpRefs  ->GetId());
	m_menuHelp->Bind(wxEVT_COMMAND_MENU_SELECTED, wxCommandEventHandler( IndexingFrame::OnHelpHelp   ), this, wxID_HELP);
}

IndexingFrame::~IndexingFrame() {
	if(idxThd.joinable()) {
		stopRequested = true;
		idxThd.join();
	}
	m_btn->Disconnect( wxEVT_COMMAND_BUTTON_CLICKED, wxCommandEventHandler( IndexingFrame::OnBtn ), NULL, this );
}

#endif//_IDX_FRAME_H

