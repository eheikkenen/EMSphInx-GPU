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

#ifdef __CUDACC__
// nvcc's host pass needs these declarations before wx/longlong.h.
class wxTextInputStream;
class wxTextOutputStream;
#endif

#include <wx/app.h>

#include <optional>

#include "portability/runtime.hpp"
#include "wx/IndexingFrame.h"

class MyApp: public wxApp {
	IndexingFrame* frame;
	std::optional<emsphinx::Runtime> runtime;

	bool OnInit() override;

	public:
		DECLARE_EVENT_TABLE()

		//@brief: event handle for OSX about menu
		void OnAbout(wxCommandEvent& evt) {frame->showAbout();}
};

IMPLEMENT_APP(MyApp)

BEGIN_EVENT_TABLE(MyApp, wxApp)
	EVT_MENU(wxID_ABOUT, MyApp::OnAbout)
END_EVENT_TABLE()

#ifndef __APPLE__
#include "sphinx.xpm"
#endif

bool MyApp::OnInit() {
	// wxWidgets has already parsed the GUI command line.
	char programName[] = "EMSphInxEBSD";
#ifdef __WXMAC__
	// Keep the bundle's capitalization in the native Hide and Quit commands.
	SetAppDisplayName(programName);
	// wxWidgets starts Finder launches in the bundle's parent. When the app
	// lives in Documents, even getcwd() in a native Open panel can then wait
	// for permission. Set a stable directory once, before starting workers.
	if(!wxSetWorkingDirectory(wxString::FromUTF8(getUserAppDataDir()))) return false;
#endif
	char* runtimeArgs[] = {programName, nullptr};
	char** runtimeArgv = runtimeArgs;
	int runtimeArgc = 1;
#if defined(EMSPHINX_USE_METAL) || (defined(EMSPHINX_DESKTOP_PACKAGE) && defined(EMSPHINX_USE_CUFFT))
	ex_set_default_env("EMSPHINX_GPU_COMPUTE", "1");
#endif
	runtime.emplace(runtimeArgc, runtimeArgv);

	frame = new IndexingFrame(nullptr);
#ifdef EMSPHINX_DESKTOP_PACKAGE
	frame->SetTitle("EMSphInx (" EMSPHINX_DESKTOP_PACKAGE ")");
#endif
#ifndef __APPLE__
	frame->SetIcon(wxICON(sphinx));
#endif
	frame->Show();

	return true;
}
