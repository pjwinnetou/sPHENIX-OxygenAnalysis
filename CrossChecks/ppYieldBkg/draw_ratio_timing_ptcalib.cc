#include <algorithm>
#include <iostream>

#include "TCanvas.h"
#include "TFile.h"
#include "TH1F.h"
#include "TLegend.h"
#include "TLine.h"
#include "TPad.h"
#include "TStyle.h"

#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "../../Headers/basicplotutils.h"

namespace
{
  void style_hist(TH1F* h, int color, int marker)
  {
    h->SetLineColor(color);
    h->SetMarkerColor(color);
    h->SetMarkerStyle(marker);
    h->SetMarkerSize(1.0);
    h->SetLineWidth(2);
  }
}

void draw_ratio_timing_ptcalib()
{
  gStyle->SetOptStat(0);

  TFile* fin = TFile::Open("hist_ppYieldBkg_controlled_merged.root", "READ");
  if (!fin || fin->IsZombie()) {
    std::cerr << "draw_ratio_timing_ptcalib: missing merged file" << std::endl;
    return;
  }

  TH1F* hDen_vzAll = static_cast<TH1F*>(fin->Get("h_etaDijet_vzAll_ptcalib"));
  TH1F* hNum_vzAll = static_cast<TH1F*>(fin->Get("h_etaDijetTime_vzAll_ptcalib"));
  TH1F* hDen_vz60  = static_cast<TH1F*>(fin->Get("h_etaDijet_vz60_ptcalib"));
  TH1F* hNum_vz60  = static_cast<TH1F*>(fin->Get("h_etaDijetTime_vz60_ptcalib"));
  if (!hDen_vzAll || !hNum_vzAll || !hDen_vz60 || !hNum_vz60) {
    std::cerr << "missing inputs" << std::endl;
    return;
  }
  for (TH1F* h : {hDen_vzAll, hNum_vzAll, hDen_vz60, hNum_vz60}) h->SetDirectory(nullptr);
  fin->Close();

  TH1F* rAll = static_cast<TH1F*>(hNum_vzAll->Clone("h_ratio_timing_over_dijet_vzAll"));
  TH1F* r60  = static_cast<TH1F*>(hNum_vz60 ->Clone("h_ratio_timing_over_dijet_vz60"));
  rAll->SetDirectory(nullptr);
  r60 ->SetDirectory(nullptr);
  rAll->Divide(hNum_vzAll, hDen_vzAll, 1.0, 1.0, "B");
  r60 ->Divide(hNum_vz60,  hDen_vz60,  1.0, 1.0, "B");

  style_hist(rAll, kBlack,  kFullCircle);
  style_hist(r60,  kRed+1,  kFullSquare);

  const double xlo = 20.0, xhi = 100.0;
  const double ylo = 0.0, yhi = 1.05;

  TCanvas* c = new TCanvas("c_ratio_timing_ptcalib", "", 760, 700);
  c->SetLeftMargin(0.14);
  c->SetRightMargin(0.05);
  c->SetTopMargin(0.07);
  c->SetBottomMargin(0.13);
  c->SetTicks(1, 1);
  c->SetGridy();

  rAll->SetTitle("");
  rAll->GetXaxis()->SetTitle("p_{T}^{calib} [GeV/c]");
  rAll->GetYaxis()->SetTitle("(Dijet + timing cut) / Dijet cut");
  rAll->GetXaxis()->CenterTitle();
  rAll->GetYaxis()->CenterTitle();
  rAll->GetXaxis()->SetRangeUser(xlo, xhi);
  rAll->GetYaxis()->SetRangeUser(ylo, yhi);
  rAll->GetYaxis()->SetNdivisions(510);
  rAll->Draw("EP");
  r60 ->Draw("EP SAME");

  TLine* line = new TLine(xlo, 1.0, xhi, 1.0);
  line->SetLineStyle(2);
  line->SetLineColor(kGray + 2);
  line->Draw("same");

  TLegend* leg = new TLegend(0.20, 0.22, 0.46, 0.38);
  SetLegendStyle(leg);
  leg->SetTextSize(0.032);
  leg->AddEntry(rAll, "no v_{z} cut",        "EP");
  leg->AddEntry(r60,  "|v_{z}| < 60 cm",     "EP");
  leg->Draw("same");

  drawText("#bf{#it{sPHENIX}} Internal",            0.20, 0.60, 1, 20);
  drawText("p+p #kern[-0.34]{#sqrt{s}} = 200 GeV", 0.20, 0.54, 1, 18);
  drawText("|#eta^{jet}| < 0.7, R=0.4",             0.20, 0.48, 1, 18);

  c->SaveAs("fig_ppYieldBkg_ratio_timing_ptcalib.pdf");

  delete line;
  delete leg;
  delete c;
}
