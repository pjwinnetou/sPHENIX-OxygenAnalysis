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

void draw_ratio_timing_ptcalib_vz60()
{
  gStyle->SetOptStat(0);

  TFile* fin = TFile::Open("hist_ppYieldBkg_controlled_merged.root", "READ");
  if (!fin || fin->IsZombie()) {
    std::cerr << "draw_ratio_timing_ptcalib_vz60: missing merged file" << std::endl;
    return;
  }

  TH1F* hDen = static_cast<TH1F*>(fin->Get("h_etaDijet_vz60_ptcalib"));
  TH1F* hNum = static_cast<TH1F*>(fin->Get("h_etaDijetTime_vz60_ptcalib"));
  if (!hDen || !hNum) { std::cerr << "missing inputs" << std::endl; return; }
  hDen->SetDirectory(nullptr);
  hNum->SetDirectory(nullptr);
  fin->Close();

  TH1F* r60 = static_cast<TH1F*>(hNum->Clone("h_ratio_timing_over_dijet_vz60"));
  r60->SetDirectory(nullptr);
  r60->Divide(hNum, hDen, 1.0, 1.0, "B");

  style_hist(r60, kRed+1, kFullSquare);

  const double xlo = 20.0, xhi = 100.0;
  const double ylo = 0.0,  yhi = 1.30;

  TCanvas* c = new TCanvas("c_ratio_timing_ptcalib_vz60", "", 760, 700);
  c->SetLeftMargin(0.14);
  c->SetRightMargin(0.05);
  c->SetTopMargin(0.07);
  c->SetBottomMargin(0.13);
  c->SetTicks(1, 1);

  r60->SetTitle("");
  r60->GetXaxis()->SetTitle("p_{T}^{calib} [GeV/c]");
  r60->GetYaxis()->SetTitle("(Dijet + timing cut) / Dijet cut");
  r60->GetXaxis()->CenterTitle();
  r60->GetYaxis()->CenterTitle();
  r60->GetXaxis()->SetRangeUser(xlo, xhi);
  r60->GetYaxis()->SetRangeUser(ylo, yhi);
  r60->GetYaxis()->SetNdivisions(510);
  r60->Draw("EP");

  TLine* line96 = new TLine(xlo, 0.96, xhi, 0.96);
  line96->SetLineStyle(2);
  line96->SetLineColor(kAzure + 2);
  line96->SetLineWidth(2);
  line96->Draw("same");

  TLine* line98 = new TLine(xlo, 0.98, xhi, 0.98);
  line98->SetLineStyle(2);
  line98->SetLineColor(kGreen + 2);
  line98->SetLineWidth(2);
  line98->Draw("same");

  TLegend* leg = new TLegend(0.18, 0.79, 0.45, 0.91);
  SetLegendStyle(leg);
  leg->SetTextSize(0.031);
  leg->AddEntry(r60,    "|v_{z}| < 60 cm", "EP");
  leg->AddEntry(line98, "y = 0.98",        "L");
  leg->Draw("same");

  TLegend* leg2 = new TLegend(0.18, 0.755, 0.45, 0.79);
  SetLegendStyle(leg2);
  leg2->SetTextSize(0.031);
  leg2->AddEntry(line96, "y = 0.96", "L");
  leg2->Draw("same");

  drawText("#bf{#it{sPHENIX}} Internal",            0.60, 0.88, 1, 22);
  drawText("p+p #kern[-0.34]{#sqrt{s}} = 200 GeV", 0.60, 0.83, 1, 18);
  drawText("|#eta^{jet}| < 0.7, R=0.4",             0.60, 0.78, 1, 18);

  c->SaveAs("fig_ppYieldBkg_ratio_timing_ptcalib_vz60.pdf");

  delete line96;
  delete line98;
  delete leg;
  delete leg2;
  delete c;
}
