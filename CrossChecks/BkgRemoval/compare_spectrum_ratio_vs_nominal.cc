// Spectrum-ratio comparison plots, modelled after FinalSpectra/c_spectrum_ratio_dijet_*.pdf,
// but with:
//   - "nominal" leg = nominal dijet1_ptrecoweight0 final spectrum
//   - "new"     leg = this cross-check's bkg-removed dijet0_ptrecoweight0 final spectrum
//   - ratio = Dijet (nominal) / No dijet (bkg-removed)
//   - stat error only (no systematics band)
// One plot per centrality: all + cent0..cent3.

#include <iostream>
#include <string>

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TLine.h"
#include "TPad.h"
#include "TStyle.h"

#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"

#include "../../Headers/basicplotutils.h"
#include "../../Headers/analysiscuts.h"

void compare_spectrum_ratio_vs_nominal()
{
  gStyle->SetOptStat(0);
  gStyle->SetEndErrorSize(0);

  const char* f_nom_path = "../../FinalSpectra/final_spectra_OO_dijet1_ptrecoweight0.root";
  const char* f_new_path = "final_spectra_OO_dijet0_ptrecoweight0_bkgremoved.root";

  TFile* f_nom = TFile::Open(f_nom_path, "READ");
  TFile* f_new = TFile::Open(f_new_path, "READ");
  if (!f_nom || f_nom->IsZombie() || !f_new || f_new->IsZombie()) {
    std::cerr << "compare_spectrum_ratio_vs_nominal: cannot open inputs" << std::endl;
    return;
  }

  TFile* fout = TFile::Open("spectrum_ratio_vs_nominal_dijet0_ptrecoweight0_bkgremoved.root", "RECREATE");

  const int nSelections = nCentBins + 1;
  const char* sel_labels[nSelections] = {"0-100%", "0-20%", "20-40%", "40-60%", "60-80%"};

  for (int isel = 0; isel < nSelections; ++isel) {
    const std::string suffix = (isel == 0) ? "" : Form("_cent%d", isel - 1);
    const std::string hname  = Form("h_taa_normalized_spectrum%s", suffix.c_str());

    TH1D* hno = static_cast<TH1D*>(f_new->Get(hname.c_str()));
    TH1D* hw  = static_cast<TH1D*>(f_nom->Get(hname.c_str()));
    if (!hno || !hw) {
      std::cerr << "compare_spectrum_ratio_vs_nominal: missing " << hname << std::endl;
      continue;
    }
    hno = static_cast<TH1D*>(hno->Clone(Form("hspec_nodijet_bkgremoved%s", suffix.c_str())));
    hw  = static_cast<TH1D*>(hw->Clone(Form("hspec_dijet_nominal%s", suffix.c_str())));
    hno->SetDirectory(nullptr);
    hw->SetDirectory(nullptr);

    TH1D* hratio = static_cast<TH1D*>(hw->Clone(Form("hratio_dijet_over_nodijet%s", suffix.c_str())));
    hratio->SetDirectory(nullptr);
    hratio->Divide(hno);

    hno->SetMarkerColor(kBlack); hno->SetLineColor(kBlack); hno->SetLineWidth(2);
    hno->SetMarkerStyle(kFullCircle);
    hw->SetMarkerColor(kRed+1); hw->SetLineColor(kRed+1); hw->SetLineWidth(2);
    hw->SetMarkerStyle(kFullSquare);
    hratio->SetMarkerColor(kRed+1); hratio->SetLineColor(kRed+1); hratio->SetLineWidth(2);
    hratio->SetMarkerStyle(kFullSquare);

    constexpr double xmin = 19.0;
    constexpr double xmax = 60.0;

    const std::string cname = Form("c_spectrum_ratio_dijet%s_dijet0_ptrecoweight0_bkgremoved",
                                    suffix.c_str());
    TCanvas* c = new TCanvas(cname.c_str(), "", 700, 750);
    c->cd();

    TPad* pad_top = new TPad("pad_top", "", 0.0, 0.30, 1.0, 1.0);
    pad_top->SetTicks(1, 1);
    pad_top->SetLeftMargin(0.15);
    pad_top->SetRightMargin(0.05);
    pad_top->SetTopMargin(0.07);
    pad_top->SetBottomMargin(0.03);
    pad_top->SetLogy();
    pad_top->Draw();
    pad_top->cd();

    hno->GetXaxis()->SetRangeUser(xmin, xmax);
    hno->GetYaxis()->SetTitle("#frac{1}{T_{AA}} #frac{dN}{dp_{T}d#eta} [pb/GeV]");
    hno->GetYaxis()->CenterTitle();
    hno->GetXaxis()->SetLabelSize(0);
    hno->GetYaxis()->SetTitleSize(0.055);
    hno->GetYaxis()->SetTitleOffset(1.1);
    hno->SetMinimum(1e-5);
    hno->SetMaximum(1e9);
    hno->Draw("e p");
    hw->Draw("e p same");

    TLegend* leg = new TLegend(0.28, 0.62, 0.56, 0.84);
    SetLegendStyle(leg);
    leg->SetTextSize(0.035);
    leg->AddEntry(hno, "No dijet cut (bkg removed)", "pl");
    leg->AddEntry(hw,  "Dijet cut", "pl");
    leg->Draw("same");

    const double sphenixposx = 0.65;
    const double sphenixposy = 0.86;
    const double sphenix_ydiff = 0.08;
    drawText("#bf{#it{sPHENIX}} Internal", sphenixposx, sphenixposy, 1, 21);
    drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx, sphenixposy - sphenix_ydiff, 1, 21);
    drawText(Form("%s", sel_labels[isel]), sphenixposx, sphenixposy - sphenix_ydiff*2, 1, 18);
    drawText("|#eta^{jet}| < 0.7, anti-k_{t} R=0.4", sphenixposx, sphenixposy - sphenix_ydiff*3, 1, 18);

    c->cd();
    TPad* pad_bot = new TPad("pad_bot", "", 0.0, 0.0, 1.0, 0.30);
    pad_bot->SetTicks(1, 1);
    pad_bot->SetLeftMargin(0.15);
    pad_bot->SetRightMargin(0.05);
    pad_bot->SetTopMargin(0.03);
    pad_bot->SetBottomMargin(0.30);
    pad_bot->Draw();
    pad_bot->cd();

    hratio->GetXaxis()->SetRangeUser(xmin, xmax);
    hratio->GetXaxis()->SetTitle("p_{T}^{jet} [GeV]");
    hratio->GetYaxis()->SetTitle("Dijet / No dijet");
    hratio->GetXaxis()->CenterTitle();
    hratio->GetYaxis()->CenterTitle();
    hratio->GetYaxis()->SetRangeUser(0, 1.4);
    hratio->GetXaxis()->SetTitleSize(0.13);
    hratio->GetXaxis()->SetLabelSize(0.11);
    hratio->GetYaxis()->SetTitleSize(0.11);
    hratio->GetYaxis()->SetLabelSize(0.09);
    hratio->GetYaxis()->SetTitleOffset(0.55);
    hratio->GetYaxis()->SetNdivisions(504);
    hratio->Draw("e p");

    TLine* line_unity = new TLine(xmin, 1.0, xmax, 1.0);
    line_unity->SetLineStyle(2);
    line_unity->SetLineWidth(1);
    line_unity->SetLineColor(kGray+1);
    line_unity->Draw("same");

    c->SaveAs(Form("%s.pdf", cname.c_str()));

    if (fout && !fout->IsZombie()) {
      fout->cd();
      hno->Write();
      hw->Write();
      hratio->Write();
      c->Write();
    }
  }

  if (fout) fout->Close();
  f_nom->Close();
  f_new->Close();
}
