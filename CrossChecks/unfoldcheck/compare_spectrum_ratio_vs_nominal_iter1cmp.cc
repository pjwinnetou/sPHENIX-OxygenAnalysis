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

void compare_spectrum_ratio_vs_nominal_iter1cmp()
{
  gStyle->SetOptStat(0);
  gStyle->SetOptTitle(0);
  gStyle->SetEndErrorSize(0);

  const char* f_nom_path = "../../FinalSpectra/final_spectra_OO_dijet0_ptrecoweight0_iter1cmp.root";
  const char* f_new_path = "final_spectra_OO_dijet0_ptrecoweight0_fullresp_iter1cmp.root";

  TFile* f_nom = TFile::Open(f_nom_path, "READ");
  TFile* f_new = TFile::Open(f_new_path, "READ");
  if (!f_nom || f_nom->IsZombie() || !f_new || f_new->IsZombie()) {
    std::cerr << "compare_spectrum_ratio_vs_nominal_iter1cmp: cannot open inputs" << std::endl;
    return;
  }

  TFile* fout = TFile::Open("spectrum_ratio_vs_nominal_dijet0_ptrecoweight0_fullresp_iter1cmp.root", "RECREATE");

  const int nSelections = nCentBins + 1;
  const char* sel_labels[nSelections] = {"0-100%", "0-20%", "20-40%", "40-60%", "60-80%"};

  for (int isel = 0; isel < nSelections; ++isel) {
    const std::string suffix = (isel == 0) ? "" : Form("_cent%d", isel - 1);
    const std::string hname  = Form("h_taa_normalized_spectrum%s", suffix.c_str());

    TH1D* hfull = static_cast<TH1D*>(f_new->Get(hname.c_str()));
    TH1D* hnom  = static_cast<TH1D*>(f_nom->Get(hname.c_str()));
    if (!hfull || !hnom) {
      std::cerr << "compare_spectrum_ratio_vs_nominal_iter1cmp: missing " << hname << std::endl;
      continue;
    }
    hfull = static_cast<TH1D*>(hfull->Clone(Form("hspec_fullresp_iter1cmp%s", suffix.c_str())));
    hnom  = static_cast<TH1D*>(hnom->Clone(Form("hspec_nominal_iter1cmp%s", suffix.c_str())));
    hfull->SetDirectory(nullptr);
    hnom->SetDirectory(nullptr);
    hfull->SetTitle("");
    hnom->SetTitle("");

    TH1D* hratio = static_cast<TH1D*>(hfull->Clone(Form("hratio_fullresp_over_nominal_iter1cmp%s", suffix.c_str())));
    hratio->SetDirectory(nullptr);
    hratio->SetTitle("");
    hratio->Divide(hnom);

    hfull->SetMarkerColor(kBlack);
    hfull->SetLineColor(kBlack);
    hfull->SetLineWidth(2);
    hfull->SetMarkerStyle(kFullCircle);
    hnom->SetMarkerColor(kRed + 1);
    hnom->SetLineColor(kRed + 1);
    hnom->SetLineWidth(2);
    hnom->SetMarkerStyle(kFullSquare);
    hratio->SetMarkerColor(kRed + 1);
    hratio->SetLineColor(kRed + 1);
    hratio->SetLineWidth(2);
    hratio->SetMarkerStyle(kFullSquare);

    constexpr double xmin = 19.0;
    constexpr double xmax = 60.0;

    const std::string cname = Form("c_spectrum_ratio_fullresp%s_dijet0_ptrecoweight0_iter1cmp",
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

    hfull->GetXaxis()->SetRangeUser(xmin, xmax);
    hfull->GetYaxis()->SetTitle("#frac{1}{T_{AA}} #frac{dN}{dp_{T}d#eta} [pb/GeV]");
    hfull->GetYaxis()->CenterTitle();
    hfull->GetXaxis()->SetLabelSize(0);
    hfull->GetYaxis()->SetTitleSize(0.055);
    hfull->GetYaxis()->SetTitleOffset(1.1);
    hfull->SetMinimum(1e-5);
    hfull->SetMaximum(1e9);
    hfull->Draw("e p");
    hnom->Draw("e p same");

    TLegend* leg = new TLegend(0.20, 0.64, 0.60, 0.84);
    SetLegendStyle(leg);
    leg->SetTextSize(0.035);
    leg->AddEntry(hnom, "Purity -> Response -> Efficiency", "pl");
    leg->AddEntry(hfull, "Full response", "pl");
    leg->Draw("same");

    const double sphenixposx = 0.65;
    const double sphenixposy = 0.86;
    const double sphenix_ydiff = 0.08;
    drawText("#bf{#it{sPHENIX}} Internal", sphenixposx, sphenixposy, 1, 21);
    drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx, sphenixposy - sphenix_ydiff, 1, 21);
    drawText(Form("%s", sel_labels[isel]), sphenixposx, sphenixposy - sphenix_ydiff * 2, 1, 18);
    drawText("|#eta^{jet}| < 0.7", sphenixposx, sphenixposy - sphenix_ydiff * 3, 1, 18);
    drawText("anti-k_{t} R=0.4", sphenixposx, sphenixposy - sphenix_ydiff * 4, 1, 18);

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
    hratio->GetYaxis()->SetTitle("Ratio");
    hratio->GetXaxis()->CenterTitle();
    hratio->GetYaxis()->CenterTitle();
    hratio->GetYaxis()->SetRangeUser(0.999, 1.001);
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
    line_unity->SetLineColor(kGray + 1);
    line_unity->Draw("same");

    c->SaveAs(Form("%s.pdf", cname.c_str()));

    if (fout && !fout->IsZombie()) {
      fout->cd();
      hfull->Write();
      hnom->Write();
      hratio->Write();
      c->Write();
    }
  }

  if (fout) fout->Close();
  f_nom->Close();
  f_new->Close();
}
