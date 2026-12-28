#pragma once

#include <atomic>
#include <optional>
#include <thread>
#include <utility>

#include <wx/button.h>
#include <wx/dialog.h>
#include <wx/gauge.h>
#include <wx/msgdlg.h>
#include <wx/sizer.h>
#include <wx/stattext.h>

#include "modality/ebsd/fit.hpp"

// Keep the input snapshot and the worker alive until cancellation has finished.
// Only the UI thread touches the controls or applies a result to the wizard.
class PatternCenterFitDialog final : public wxDialog {
	using Fit = emsphinx::ebsd::PatternCenterFit;
	const emsphinx::ebsd::Namelist settings;
	std::thread worker;
	std::atomic<bool> stop{false};
	std::optional<Fit> result;
	std::string error;
	wxStaticText* status;
	wxGauge* progress;
	wxStaticText* center[3];
	wxStaticText* errors[3];
	wxStaticText* startScore;
	wxStaticText* score;
	wxButton* accept;
	wxButton* cancel;

	void requestCancel() {
		if(!worker.joinable()) return EndModal(wxID_CANCEL);
		stop = true;
		cancel->Disable();
		status->SetLabel("Stopping fit...");
	}

	void finished() {
		worker.join();
		if(stop || !result) return EndModal(wxID_CANCEL);
		const auto& fit = *result;
		for(int i = 0; i < 3; ++i) {
			center[i]->SetLabel(wxString::Format("%.8g", fit.center[i]));
			errors[i]->SetLabel(wxString::Format("%.4g", fit.error[i]));
		}
		startScore->SetLabel(fit.startScore ? wxString::Format("%.5f", *fit.startScore) : wxString("N/A"));
		score->SetLabel(wxString::Format("%.5f", fit.score));
		progress->Hide();
		auto summary = wxString::Format("Fitted %u patterns at bandwidth %d.", unsigned(fit.patterns), fit.bandwidth);
		if(!fit.startScore) summary += "\nNone of the fitted patterns matched at the start.";
		else if(fit.compared < fit.patterns)
			summary += wxString::Format("\nBoth mean scores use the same %u patterns.", unsigned(fit.compared));
		status->SetLabel(summary);
		accept->Enable();
		GetSizer()->Fit(this);
		Layout();
		if(fit.score < emsphinx::ebsd::poorFit)
			wxMessageBox("The mean score is low. The fitted pattern center may be wrong. "
			             "Make sure masterfile includes every phase in the selected area.",
			             "Poor pattern center fit", wxOK | wxICON_WARNING, this);
	}

public:
	PatternCenterFitDialog(wxWindow* parent, emsphinx::ebsd::Namelist input)
		: wxDialog(parent, wxID_ANY, "Fit Pattern Center"), settings(std::move(input)) {
		const int gap = FromDIP(12);
		auto* layout = new wxBoxSizer(wxVERTICAL);
		auto* table = new wxFlexGridSizer(4, gap, 2 * gap);
		auto cell = [&](const wxString& value, int alignment = wxALIGN_RIGHT) {
			auto* text = new wxStaticText(this, wxID_ANY, value);
			table->Add(text, 0, alignment | wxALIGN_CENTER_VERTICAL);
			return text;
		};
		cell(wxString::FromUTF8(settings.ven), wxALIGN_LEFT);
		cell("Start");
		cell("Fit");
		cell("Standard error");
		const char* emsoft[] = {"pcx (pixels)", "pcy (pixels)", "L (microns)"};
		const char* vendor[] = {"x*", "y*", "z*"};
		for(int i = 0; i < 3; ++i) {
			cell(settings.ven == "EMsoft" ? emsoft[i] : vendor[i], wxALIGN_LEFT);
			cell(wxString::Format("%.8g", settings.pctr[i]));
			center[i] = cell("");
			errors[i] = cell("");
		}
		cell("Mean score", wxALIGN_LEFT);
		startScore = cell("");
		score = cell("");
		layout->Add(table, 0, wxALL | wxALIGN_CENTER_HORIZONTAL, gap);
		status = new wxStaticText(this, wxID_ANY, wxString::Format("Preparing patterns at bandwidth %d...",
			std::max(settings.bw, emsphinx::ebsd::minFitBandwidth)));
		layout->Add(status, 0, wxALL, gap);
		progress = new wxGauge(this, wxID_ANY, 100, wxDefaultPosition, FromDIP(wxSize(400, -1)));
		layout->Add(progress, 0, wxEXPAND | wxLEFT | wxRIGHT, gap);
		auto* buttons = new wxStdDialogButtonSizer;
		accept = new wxButton(this, wxID_OK, "Accept");
		cancel = new wxButton(this, wxID_CANCEL);
		accept->Disable();
		buttons->AddButton(accept);
		buttons->AddButton(cancel);
		buttons->Realize();
		layout->Add(buttons, 0, wxEXPAND | wxALL, gap);
		SetSizerAndFit(layout);
		CentreOnParent();
		Bind(wxEVT_BUTTON, [this](wxCommandEvent&) { requestCancel(); }, wxID_CANCEL);
		Bind(wxEVT_CLOSE_WINDOW, [this](wxCloseEvent&) { requestCancel(); });
	}

	~PatternCenterFitDialog() override {
		stop = true;
		if(worker.joinable()) worker.join();
	}

	std::optional<Fit> run() {
		worker = std::thread([this] {
			try {
				emsphinx::ebsd::FitOptions options;
				options.stop = &stop;
				options.progress = [this, last = -1](double fraction) mutable {
					const int percent = int(100 * fraction);
					if(percent == last) return;
					last = percent;
					CallAfter([this, percent] {
						if(stop || !worker.joinable()) return;
						progress->SetValue(percent);
						status->SetLabel(wxString::Format("Fitting pattern center... %d%%", percent));
					});
				};
				result = emsphinx::ebsd::fitPatternCenter(settings, options);
			} catch(const emsphinx::ebsd::SetupCancelled&) {
				// Cancellation leaves the starting center intact.
			} catch(const H5::Exception& e) {
				error = e.getDetailMsg();
			} catch(const std::exception& e) {
				error = e.what();
			} catch(...) {
				error = "Unexpected failure fitting the pattern center.";
			}
			CallAfter(&PatternCenterFitDialog::finished);
		});
		const int choice = ShowModal();
		if(worker.joinable()) return std::nullopt; // Unexpected dismissal. The destructor stops and joins the worker.
		if(!error.empty()) wxMessageBox(wxString::FromUTF8(error), "Pattern center fit failed", wxOK | wxICON_ERROR, GetParent());
		return choice == wxID_OK ? result : std::nullopt;
	}
};
