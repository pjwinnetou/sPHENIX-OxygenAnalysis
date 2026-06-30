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

// Reproduces the pre-bkg-removal dijet0/dijet1 ratio plots from the snapshot
// in snapshot_nobkgremoved/. Forks FinalSpectra/compare_final_spectra.cc
// get_spectrum_ratio_dijet + get_spectrum_ratio_dijet_allcent for the
// nominal (ptrecoweight0, no emfraccut) configuration only. dijet1 is read
// live from ../../FinalSpectra since it is not affected by the bkg-removal flip.

namespace
{
  const char* kSnapshotDir = "snapshot_nobkgremoved";
  const char* kLiveDir     = "../../FinalSpectra";
  const char* kOutTag      = "ptrecoweight0_nobkgremoved";

  std::string snapshot_path(const char* iter_suffix)
  {
    if (iter_suffix[0] == '\0') {
      return std::string("final_spectra_OO_dijet0_ptrecoweight0_nobkgremoved.root");
    }
    return Form("%s/final_spectra_OO_dijet0_ptrecoweight0%s_nobkgremoved.root",
                kSnapshotDir, iter_suffix);
  }
  std::string live_dijet1_path(const char* iter_suffix)
  {
    return Form("%s/final_spectra_OO_dijet1_ptrecoweight0%s.root", kLiveDir, iter_suffix);
  }
}

void get_spectrum_ratio_dijet_nobkgremoved()
{
  gStyle->SetOptStat(0);
  gStyle->SetEndErrorSize(0);

  TFile* f_nodijet      = TFile::Open(snapshot_path("").c_str(),          "READ");
  TFile* f_withdijet    = TFile::Open(live_dijet1_path("").c_str(),       "READ");
  TFile* f_nodijet_i1   = TFile::Open(snapshot_path("_iter1case").c_str(), "READ");
  TFile* f_withdijet_i1 = TFile::Open(live_dijet1_path("_iter1case").c_str(), "READ");
  if (!f_nodijet || f_nodijet->IsZombie() || !f_withdijet || f_withdijet->IsZombie() ||
      !f_nodijet_i1 || f_nodijet_i1->IsZombie() || !f_withdijet_i1 || f_withdijet_i1->IsZombie()) {
    std::cerr << "get_spectrum_ratio_dijet_nobkgremoved: failed to open input files" << std::endl;
    return;
  }

  const int nSelections = nCentBins + 1;
  const char* sel_labels[nSelections] = {"0-100%", "0-20%", "20-40%", "40-60%", "60-80%"};

  TFile* fout = TFile::Open(Form("spectrum_ratio_dijet_%s.root", kOutTag), "RECREATE");

  for (int isel = 0; isel < nSelections; ++isel) {
    const std::string suffix = (isel == 0) ? "" : Form("_cent%d", isel - 1);
    const std::string hname  = Form("h_taa_normalized_spectrum%s", suffix.c_str());

    TFile* fsrc_no = (isel == 0) ? f_nodijet_i1   : f_nodijet;
    TFile* fsrc_w  = (isel == 0) ? f_withdijet_i1 : f_withdijet;

    TH1D* hno = static_cast<TH1D*>(fsrc_no->Get(hname.c_str()));
    TH1D* hw  = static_cast<TH1D*>(fsrc_w->Get(hname.c_str()));
    if (!hno || !hw) {
      std::cerr << "get_spectrum_ratio_dijet_nobkgremoved: missing " << hname << std::endl;
      continue;
    }
    hno = static_cast<TH1D*>(hno->Clone(Form("hspec_nodijet%s", suffix.c_str())));
    hw  = static_cast<TH1D*>(hw->Clone(Form("hspec_dijet%s",    suffix.c_str())));
    hno->SetDirectory(nullptr);
    hw->SetDirectory(nullptr);

    TH1D* hratio = static_cast<TH1D*>(hw->Clone(Form("hratio_dijet%s", suffix.c_str())));
    hratio->SetDirectory(nullptr);
    hratio->Divide(hno);

    hno->SetMarkerColor(kBlack);
    hno->SetLineColor(kBlack);
    hno->SetLineWidth(2);
    hno->SetMarkerStyle(kFullCircle);

    hw->SetMarkerColor(kRed+1);
    hw->SetLineColor(kRed+1);
    hw->SetLineWidth(2);
    hw->SetMarkerStyle(kFullSquare);

    hratio->SetMarkerColor(kRed+1);
    hratio->SetLineColor(kRed+1);
    hratio->SetLineWidth(2);
    hratio->SetMarkerStyle(kFullSquare);

    constexpr double xmin = 19.0;
    constexpr double xmax = 60.0;

    const std::string cname = Form("c_spectrum_ratio_dijet%s_%s", suffix.c_str(), kOutTag);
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

    TLegend* leg = new TLegend(0.2, 0.62, 0.55, 0.84);
    SetLegendStyle(leg);
    leg->SetTextSize(0.038);
    leg->AddEntry(hno, "No dijet cut (no bkg. removed)", "pl");
    leg->AddEntry(hw,  "Dijet cut",    "pl");
    leg->Draw("same");

    double sphenixposx = 0.65;
    double sphenixposy = 0.86;
    double sphenix_ydiff = 0.08;
    drawText("#bf{#it{sPHENIX}} Internal", sphenixposx, sphenixposy, 1, 21);
    drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx, sphenixposy - sphenix_ydiff, 1, 21);
    drawText(Form("%s", sel_labels[isel]), sphenixposx, sphenixposy - sphenix_ydiff*2, 1, 18);
    drawText("|#eta^{jet}| < 0.7, anti-k_{t} R=0.4", sphenixposx, sphenixposy - sphenix_ydiff*3, 1, 18);
    //drawText("no bkg removal (snapshot)", sphenixposx, sphenixposy - sphenix_ydiff*4, 1, 18);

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
    hratio->GetYaxis()->SetRangeUser(0.0, 1.4);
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
  f_nodijet->Close();
  f_withdijet->Close();
  f_nodijet_i1->Close();
  f_withdijet_i1->Close();
}

void get_spectrum_ratio_dijet_allcent_nobkgremoved()
{
  gStyle->SetOptStat(0);
  gStyle->SetEndErrorSize(0);

  TFile* fin = TFile::Open(Form("spectrum_ratio_dijet_%s.root", kOutTag), "READ");
  if (!fin || fin->IsZombie()) {
    std::cerr << "get_spectrum_ratio_dijet_allcent_nobkgremoved: cannot open spectrum_ratio_dijet_"
              << kOutTag << ".root — run get_spectrum_ratio_dijet_nobkgremoved() first\n";
    return;
  }

  TH1D* hno[nCentBins]    = {nullptr};
  TH1D* hw[nCentBins]     = {nullptr};
  TH1D* hratio[nCentBins] = {nullptr};
  for (int ic = 0; ic < nCentBins; ++ic) {
    hno[ic]    = static_cast<TH1D*>(fin->Get(Form("hspec_nodijet_cent%d", ic)));
    hw[ic]     = static_cast<TH1D*>(fin->Get(Form("hspec_dijet_cent%d",   ic)));
    hratio[ic] = static_cast<TH1D*>(fin->Get(Form("hratio_dijet_cent%d",  ic)));
    if (!hno[ic] || !hw[ic] || !hratio[ic]) {
      std::cerr << "get_spectrum_ratio_dijet_allcent_nobkgremoved: missing histograms for cent" << ic << "\n";
      fin->Close();
      return;
    }
    hno[ic]    = static_cast<TH1D*>(hno[ic]->Clone(Form("hno_cent%d_draw", ic)));
    hw[ic]     = static_cast<TH1D*>(hw[ic]->Clone(Form("hw_cent%d_draw", ic)));
    hratio[ic] = static_cast<TH1D*>(hratio[ic]->Clone(Form("hratio_cent%d_draw", ic)));
    hno[ic]->SetDirectory(nullptr);
    hw[ic]->SetDirectory(nullptr);
    hratio[ic]->SetDirectory(nullptr);
  }
  fin->Close();

  constexpr double xmin = 19.0;
  constexpr double xmax = 60.0;

  for (int ic = 0; ic < nCentBins; ++ic) {
    hno[ic]->SetMarkerColor(color[ic]);
    hno[ic]->SetLineColor(color[ic]);
    hno[ic]->SetLineWidth(2);
    hno[ic]->SetLineStyle(2);
    hno[ic]->SetMarkerStyle(kOpenCircle);
    hw[ic]->SetMarkerColor(color[ic]);
    hw[ic]->SetLineColor(color[ic]);
    hw[ic]->SetLineWidth(2);
    hw[ic]->SetMarkerStyle(kFullCircle);
    hratio[ic]->SetMarkerColor(color[ic]);
    hratio[ic]->SetLineColor(color[ic]);
    hratio[ic]->SetLineWidth(2);
    hratio[ic]->SetMarkerStyle(kFullCircle);
  }

  const std::string cname = Form("c_spectrum_ratio_dijet_allcent_%s", kOutTag);
  TCanvas* c = new TCanvas(cname.c_str(), "", 700, 750);
  c->cd();

  TPad* pad_top = new TPad("pad_top_ac", "", 0.0, 0.30, 1.0, 1.0);
  pad_top->SetTicks(1, 1);
  pad_top->SetLeftMargin(0.15);
  pad_top->SetRightMargin(0.05);
  pad_top->SetTopMargin(0.07);
  pad_top->SetBottomMargin(0.03);
  pad_top->SetLogy();
  pad_top->Draw();
  pad_top->cd();

  hno[0]->GetXaxis()->SetRangeUser(xmin, xmax);
  hno[0]->GetYaxis()->SetTitle("#frac{1}{T_{AA}} #frac{dN}{dp_{T}d#eta} [pb/GeV]");
  hno[0]->GetYaxis()->CenterTitle();
  hno[0]->GetXaxis()->SetLabelSize(0);
  hno[0]->GetYaxis()->SetTitleSize(0.055);
  hno[0]->GetYaxis()->SetTitleOffset(1.1);
  hno[0]->SetMinimum(1e-5);
  hno[0]->SetMaximum(1e9);
  hno[0]->Draw("e p");
  for (int ic = 1; ic < nCentBins; ++ic) hno[ic]->Draw("e p same");
  for (int ic = 0; ic < nCentBins; ++ic) hw[ic]->Draw("e p same");

  TLegend* leg_no = new TLegend(0.16, 0.44, 0.39, 0.87);
  SetLegendStyle(leg_no);
  leg_no->SetTextSize(0.036);
  leg_no->SetHeader("No dijet (no bkg. removed)", "C");
  for (int ic = 0; ic < nCentBins; ++ic)
    leg_no->AddEntry(hno[ic], cent_str[ic].c_str(), "pl");
  leg_no->Draw("same");

  TLegend* leg_dijet = new TLegend(0.39, 0.44, 0.62, 0.87);
  SetLegendStyle(leg_dijet);
  leg_dijet->SetTextSize(0.036);
  leg_dijet->SetHeader("Dijet cut", "C");
  for (int ic = 0; ic < nCentBins; ++ic)
    leg_dijet->AddEntry(hw[ic], cent_str[ic].c_str(), "pl");
  leg_dijet->Draw("same");

  double sphenixposx = 0.63;
  double sphenixposy = 0.86;
  double sphenix_ydiff = 0.08;
  drawText("#bf{#it{sPHENIX}} Internal", sphenixposx, sphenixposy, 1, 21);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx, sphenixposy - sphenix_ydiff, 1, 21);
  drawText("|#eta^{jet}| < 0.7, anti-k_{t} R=0.4", sphenixposx, sphenixposy - sphenix_ydiff*2, 1, 18);
//  drawText("no bkg removal ", sphenixposx, sphenixposy - sphenix_ydiff*3, 1, 18);

  c->cd();
  TPad* pad_bot = new TPad("pad_bot_ac", "", 0.0, 0.0, 1.0, 0.30);
  pad_bot->SetTicks(1, 1);
  pad_bot->SetLeftMargin(0.15);
  pad_bot->SetRightMargin(0.05);
  pad_bot->SetTopMargin(0.03);
  pad_bot->SetBottomMargin(0.30);
  pad_bot->Draw();
  pad_bot->cd();

  hratio[0]->GetXaxis()->SetRangeUser(xmin, xmax);
  hratio[0]->GetXaxis()->SetTitle("p_{T}^{jet} [GeV]");
  hratio[0]->GetYaxis()->SetTitle("Dijet / No dijet");
  hratio[0]->GetXaxis()->CenterTitle();
  hratio[0]->GetYaxis()->CenterTitle();
  hratio[0]->GetYaxis()->SetRangeUser(0.0, 1.4);
  hratio[0]->GetXaxis()->SetTitleSize(0.13);
  hratio[0]->GetXaxis()->SetLabelSize(0.11);
  hratio[0]->GetYaxis()->SetTitleSize(0.11);
  hratio[0]->GetYaxis()->SetLabelSize(0.09);
  hratio[0]->GetYaxis()->SetTitleOffset(0.55);
  hratio[0]->GetYaxis()->SetNdivisions(504);
  hratio[0]->Draw("e p");
  for (int ic = 1; ic < nCentBins; ++ic) hratio[ic]->Draw("e p same");

  TLine* line_unity = new TLine(xmin, 1.0, xmax, 1.0);
  line_unity->SetLineStyle(2);
  line_unity->SetLineWidth(1);
  line_unity->SetLineColor(kGray+1);
  line_unity->Draw("same");

  c->SaveAs(Form("%s.pdf", cname.c_str()));

  TFile* fout = TFile::Open(Form("spectrum_ratio_dijet_allcent_%s.root", kOutTag), "RECREATE");
  if (fout && !fout->IsZombie()) {
    for (int ic = 0; ic < nCentBins; ++ic) {
      hno[ic]->Write();
      hw[ic]->Write();
      hratio[ic]->Write();
    }
    c->Write();
    fout->Close();
  }
}

void reproduce_dijet_ratio_nobkgremoved()
{
  get_spectrum_ratio_dijet_nobkgremoved();
  get_spectrum_ratio_dijet_allcent_nobkgremoved();
}
