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

#ifndef _EBSD_WIZARD_H
#define _EBSD_WIZARD_H

#include <wx/artprov.h>
#include <wx/xrc/xmlres.h>
#include <wx/gdicmn.h>
#include <wx/font.h>
#include <wx/colour.h>
#include <wx/settings.h>
#include <wx/string.h>
#include <wx/sizer.h>
#include <wx/bitmap.h>
#include <wx/image.h>
#include <wx/icon.h>
#include <wx/wizard.h>
#include <wx/dynarray.h>
#include <wx/fileconf.h>
#include <wx/msgdlg.h>
#include <wx/filedlg.h>

#include "PatternLoadPanel.h"
#include "MasterPatternSelectPanel.h"
#include "PatternCenterPanel.h"
#include "PatternCenterFitDialog.h"
#include "ScanDimsPanel.h"
#include "IdxParamPanel.h"
#include "EbsdSummaryPanel.h"

#include "ValidityWizard.h"

///////////////////////////////////////////////////////////////////////////

#include "util/sysnames.hpp" // could also use wxStandardPaths

#include "xtal/orientation_map.hpp"
#include "modality/ebsd/pattern.hpp"
#include "modality/ebsd/nml.hpp"

///////////////////////////////////////////////////////////////////////////////
/// Class EbsdNamelistWizard
///////////////////////////////////////////////////////////////////////////////
class EbsdNamelistWizard : public ValidityWizard
{
	private:
		emsphinx::ebsd::Namelist nml;
		int fittedBandwidth = 0;
		int declinedBandwidth = 0;

		void readGeometry(emsphinx::ebsd::Namelist& settings) const {
			m_patCenPan->getPatternCenter(settings.pctr[0], settings.pctr[1], settings.pctr[2], settings.ven);
			settings.thetac = m_patCenPan->getDetTlt();
			settings.delta = m_patCenPan->getDelta();
		}

		bool fitCenter() {
			// The pattern and master pages have already populated nml. Keep the
			// temporary scan layout and the fitter's bandwidth local to this fit.
			auto settings = nml;
			readGeometry(settings);
			settings.clearOutputs();
			if(settings.scanDims[0] <= 0 || settings.scanDims[1] <= 0) {
				settings.scanDims[0] = m_patLoadPan->getNum();
				settings.scanDims[1] = 1;
				settings.roi.clear();
			}
			try {
				PatternCenterFitDialog dialog(this, std::move(settings));
				const auto fit = dialog.run();
				if(!fit) return false;
				m_patCenPan->setCenterValues(fit->center[0], fit->center[1], fit->center[2]);
				readGeometry(nml);
				nml.namelistFile.clear();
				fittedBandwidth = fit->bandwidth;
				declinedBandwidth = 0;
				return true;
			} catch(const std::exception& e) {
				wxMessageBox(wxString::FromUTF8(e.what()), "Pattern center fit failed", wxOK | wxICON_ERROR, this);
				return false;
			}
		}

		bool offerRefit() {
			if(!fittedBandwidth || nml.bw <= fittedBandwidth || nml.bw == declinedBandwidth) return true;
			wxMessageDialog prompt(this, wxString::Format(
				"The pattern center was fitted at bandwidth %d. Fit it again at bandwidth %d?",
				fittedBandwidth, nml.bw), "Higher indexing bandwidth", wxYES_NO | wxICON_QUESTION);
			prompt.SetYesNoLabels("Fit again", "Keep current center");
			if(prompt.ShowModal() == wxID_YES) return fitCenter();
			declinedBandwidth = nml.bw;
			return true;
		}

	protected:
		PatternLoadPanel        * m_patLoadPan   ;
		MasterPatternSelectPanel* m_mastPatSelPan;
		PatternCenterPanel      * m_patCenPan    ;
		ScanDimsPanel           * m_scnDimPan    ;
		IdxParamPanel           * m_idxPrmPan    ;
		EbsdSummaryPanel        * m_ebsdSumPan   ;

		virtual void PageChanging( wxBookCtrlEvent& event ) {
			switch(event.GetOldSelection()) {//what page are we leaving
				case 0://pattern load
					if(!m_patLoadPan->LoadImages()) event.Veto();//make sure patterns are valid before allowing page turn
					nml.patFile = m_patLoadPan->getFile().ToStdString(wxConvUTF8);
					nml.patName = m_patLoadPan->getAux();
					nml.patDims[0] = m_patLoadPan->getW();
					nml.patDims[1] = m_patLoadPan->getH();

					nml.circRad  = m_patLoadPan->getCirc();
					nml.gausBckg = m_patLoadPan->getBckg();
					nml.nRegions = m_patLoadPan->getNreg();

					m_patCenPan->setBinnedPix(m_patLoadPan->getW(), m_patLoadPan->getH());//save binned detector size
					m_scnDimPan->setCalcIq(m_patLoadPan->GetIQ());//set iq map (null for no map)
				break;

				case 1: {//master pattern
					auto masters = m_mastPatSelPan->getSelected();
					if(masters != nml.masterFiles) fittedBandwidth = 0;
					nml.masterFiles = std::move(masters);
				}
				break;

				case 2: {//pattern center
					const auto previous = nml;
					readGeometry(nml);
					if(previous.ven != nml.ven || previous.delta != nml.delta || previous.thetac != nml.thetac ||
					   !std::equal(nml.pctr, nml.pctr + 3, previous.pctr)) fittedBandwidth = 0;
				}
				break;

				case 3://scan dimensions
					// Back is available before the scan layout is complete. A numeric
					// validator may have clamped a blank field to one on focus loss.
					if(!m_scnDimPan->isValid()) {
						nml.clearDims();
						break;
					}
					nml.scanDims[0] = m_scnDimPan->getW();
					nml.scanDims[1] = m_scnDimPan->getH();
					nml.scanSteps[0] = m_scnDimPan->getX();
					nml.scanSteps[1] = m_scnDimPan->getY();
					nml.roi = m_scnDimPan->getRoi();
				break;

				case 4://indexing paramters
					nml.bw     = m_idxPrmPan->getBw  ();
					nml.normed = m_idxPrmPan->getNorm();
					nml.refine = m_idxPrmPan->getRef ();
					nml.dataFile   = m_idxPrmPan->getDataFile  ().ToStdString(wxConvUTF8);
					nml.vendorFile = m_idxPrmPan->getVendorFile().ToStdString(wxConvUTF8);
					nml.ipfName    = m_idxPrmPan->getIpfFile   ().ToStdString(wxConvUTF8);
					nml.qualName   = m_idxPrmPan->getCiFile    ().ToStdString(wxConvUTF8);
				break;

				case 5://ebsd summary
				break;

			}

			if(5 == event.GetSelection()) {
				if(!offerRefit()) return event.Veto();
				m_ebsdSumPan->setNamelist(nml);
			}
		}

		void PatternFileChanged(wxFileDirPickerEvent& event) {
			//search for associated scan file and use to populate subsequent pages
			fittedBandwidth = 0;
			nml.clearDims();
			m_scnDimPan->setRoi(nml.roi);
			nml.patFile = m_patLoadPan->getFile().ToStdString(wxConvUTF8);
			nml.patName = m_patLoadPan->getAux();
			std::shared_ptr< std::vector<float> > ciMap = std::make_shared< std::vector<float> >();
			std::shared_ptr< std::vector<float> > iqMap = std::make_shared< std::vector<float> >();
			if(nml.findScanFile(iqMap.get(), ciMap.get())) {
				m_patCenPan->setPatternCenter(nml.pctr[0], nml.pctr[1], nml.pctr[2], nml.ven);
				m_patCenPan->setDetTlt(nml.thetac);
				m_scnDimPan->setW(nml.scanDims[0]);
				m_scnDimPan->setH(nml.scanDims[1]);
				m_scnDimPan->setX(nml.scanSteps[0]);
				m_scnDimPan->setY(nml.scanSteps[1]);
			} else {
				m_patCenPan->clear();//clear any stored pattern center
			}

			m_scnDimPan->setMaps(iqMap, ciMap, m_patLoadPan->getNum());//set maps (empty or not) + pattern count
		}

		void setNamelist(const emsphinx::ebsd::Namelist& n);

	public:

		wxImage getMap() const {return m_scnDimPan->getMap();}
		emsphinx::ebsd::Namelist const & getNamelist() const {return nml;}

		EbsdNamelistWizard( wxWindow* parent, const emsphinx::ebsd::Namelist& initial, wxWindowID id = wxID_ANY, const wxString& title = wxT("EBSD Indexing Wizard"), const wxBitmap& bitmap = wxNullBitmap, const wxPoint& pos = wxDefaultPosition, long style = wxDEFAULT_DIALOG_STYLE );
		~EbsdNamelistWizard();
};

///////////////////////////////////////////////////////////////////////////
// C++ code generated with wxFormBuilder (version Oct 26 2018)
// http://www.wxformbuilder.org/
//
// PLEASE DO *NOT* EDIT THIS FILE!
///////////////////////////////////////////////////////////////////////////

///////////////////////////////////////////////////////////////////////////

EbsdNamelistWizard::EbsdNamelistWizard( wxWindow* parent, const emsphinx::ebsd::Namelist& initial, wxWindowID id, const wxString& title, const wxBitmap& bitmap, const wxPoint& pos, long style ) :
ValidityWizard( parent, id, title, pos )
{
	m_patLoadPan    = new PatternLoadPanel        (m_book);
	m_mastPatSelPan = new MasterPatternSelectPanel(m_book);
	m_patCenPan     = new PatternCenterPanel      (m_book);
	m_patCenPan->setFitHandler([this] { fitCenter(); });
	m_scnDimPan     = new ScanDimsPanel           (m_book);
	m_idxPrmPan     = new IdxParamPanel           (m_book);
	m_ebsdSumPan    = new EbsdSummaryPanel        (m_book);
	m_ebsdSumPan->EnableEditing(false);//editin shoulw be done through wizard

	AddPage(m_patLoadPan   );
	AddPage(m_mastPatSelPan);
	AddPage(m_patCenPan    );
	AddPage(m_scnDimPan    );
	AddPage(m_idxPrmPan    );
	AddPage(m_ebsdSumPan   );
	m_book->SetSelection(0);
	this->SetClientSize(m_book->GetBestSize());

	//read known master patterns from file
	std::vector<wxString> masterLib;
	wxFileConfig config( wxEmptyString, wxEmptyString, getUserAppDataDir() + "MasterLib.ini");
	size_t numEtr = config.GetNumberOfEntries();
	for(size_t i = 0; i < numEtr; i++) {
		std::ostringstream ss;
		ss << i;
		wxString str;
		config.Read(ss.str(), &str);
		masterLib.push_back(str);
	}
	m_mastPatSelPan->setLibrary(masterLib, initial.masterFiles);

	m_patLoadPan->Connect( wxEVT_COMMAND_FILEPICKER_CHANGED, wxFileDirPickerEventHandler( EbsdNamelistWizard::PatternFileChanged ), NULL, this );
	setNamelist(initial);
}

EbsdNamelistWizard::~EbsdNamelistWizard() {
	m_patLoadPan->Disconnect( wxEVT_COMMAND_FILEPICKER_CHANGED, wxFileDirPickerEventHandler( EbsdNamelistWizard::PatternFileChanged ), NULL, this );

	//save known master patterns to config file
	std::vector<wxString> masterLib = m_mastPatSelPan->getLibrary();
	wxFileConfig config( wxEmptyString, wxEmptyString, getUserAppDataDir() + "MasterLib.ini");
	config.DeleteAll();
	for(size_t i = 0; i < masterLib.size(); i++) {
		std::ostringstream ss;
		ss << i;
		config.Write(ss.str(), masterLib[i]);
	}
	config.Flush();
}

void EbsdNamelistWizard::setNamelist(const emsphinx::ebsd::Namelist& n) {
	//set pattern file
	wxFileName fn(wxString::FromUTF8(n.patFile));
	m_patLoadPan->setAux(n.patName);
	m_patLoadPan->SetFile(fn);
	if(!m_patLoadPan->hasW()) m_patLoadPan->setW(n.patDims[0]);
	if(!m_patLoadPan->hasH()) m_patLoadPan->setH(n.patDims[1]);
	m_patLoadPan->setCirc(n.circRad );
	m_patLoadPan->setBckg(n.gausBckg);
	m_patLoadPan->setNreg(n.nRegions);

	m_patCenPan->setPatternCenter(n.pctr[0], n.pctr[1], n.pctr[2], n.ven);//this needs to be first (clears everything else)
	m_patCenPan->setBinnedPix(n.patDims[0], n.patDims[1]);//this needs to be before delta
	m_patCenPan->setDelta(n.delta);
	m_patCenPan->setDetTlt(n.thetac);

	m_scnDimPan->setW(n.scanDims[0]);
	m_scnDimPan->setH(n.scanDims[1]);
	m_scnDimPan->setX(n.scanSteps[0]);
	m_scnDimPan->setY(n.scanSteps[1]);
	m_scnDimPan->setRoi(n.roi);

	std::shared_ptr< std::vector<float> > ciMap = std::make_shared< std::vector<float> >();
	std::shared_ptr< std::vector<float> > iqMap = std::make_shared< std::vector<float> >();
	nml.findScanFile(iqMap.get(), ciMap.get());
	m_scnDimPan->setMaps(iqMap, ciMap, m_patLoadPan->getNum());//set maps (empty or not) + pattern count

	m_idxPrmPan->setBw        (n.bw                  );
	m_idxPrmPan->setNorm      (n.normed              );
	m_idxPrmPan->setRef       (n.refine              );
	m_idxPrmPan->setDataFile  (wxString::FromUTF8(n.opath + n.dataFile));
	m_idxPrmPan->setVendorFile(wxString::FromUTF8(n.opath + n.vendorFile));
	m_idxPrmPan->setIpfFile   (wxString::FromUTF8(n.opath + n.ipfName));
	m_idxPrmPan->setCiFile    (wxString::FromUTF8(n.opath + n.qualName));

	nml = n;
}

#endif//_EBSD_WIZARD_H
