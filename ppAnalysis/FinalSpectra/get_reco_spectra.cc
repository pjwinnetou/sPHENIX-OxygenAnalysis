#include <iostream>
#include <string>

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TSystem.h"

#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "/sphenix/user/jpark4/Utility/commonUtility.h"

#include "../Headers/basicplotutils.h"
#include "../Unfolding/pp_unfolding_utils.h"

namespace
{
constexpr const char* kDataFile   = "../HistMaker/inputdatarecohist_pp.root";
constexpr const char* kOutputRoot = "reco_spectrum_pp.root";
constexpr const char* kOutputPlot = "c_pp_cross_section_reco.pdf";

void draw_reco_cross_section(TH1D* hxs)
{
   gStyle->SetOptStat(0);
   gStyle->SetEndErrorSize(0);

   const double xmin = 19.0;
   const double xmax = 60.0;

   TCanvas* c = new TCanvas("c_pp_cross_section_reco", "", 700, 600);
   c->cd();
   c->SetTicks(1, 1);
   c->SetLeftMargin(0.15);
   c->SetRightMargin(0.05);
   c->SetTopMargin(0.06);
   c->SetBottomMargin(0.12);
   c->SetLogy();

   hxs->SetTitle("");
   hxs->SetMarkerColor(kBlack);
   hxs->SetLineColor(kBlack);
   hxs->SetLineWidth(2);
   hxs->SetMarkerStyle(kFullCircle);
   hxs->SetMarkerSize(1.3);
   hxs->GetXaxis()->CenterTitle();
   hxs->GetYaxis()->CenterTitle();
   hxs->GetXaxis()->SetTitle("p_{T}^{reco} [GeV]");
   hxs->GetYaxis()->SetTitle("Normalized counts");
   hxs->GetXaxis()->SetTitleSize(0.045);
   hxs->GetYaxis()->SetTitleSize(0.045);
   hxs->GetXaxis()->SetLabelSize(0.040);
   hxs->GetYaxis()->SetLabelSize(0.040);
   hxs->GetYaxis()->SetTitleOffset(1.55);
   hxs->GetXaxis()->SetRangeUser(xmin, xmax);
   hxs->SetMinimum(1e-4);
   hxs->SetMaximum(std::max(1e-1, hxs->GetMaximum() * 120.0));
   hxs->Draw("PE");

   TLegend* leg = new TLegend(0.42, 0.80, 0.58, 0.88);
   SetLegendStyle(leg);
   leg->SetTextSize(0.030);
   leg->AddEntry(hxs, "Data (pre-unfolding)", "pel");
   leg->Draw();

   const double xpos = 0.68, ypos = 0.88, ydiff = 0.05;
   drawText("#bf{#it{sPHENIX}} Internal",         xpos, ypos,             1, 22);
   drawText("p+p #sqrt{s} = 200 GeV",             xpos, ypos -     ydiff, 1, 21);
   drawText("|#eta^{jet}| < 0.7",                 xpos, ypos - 2 * ydiff, 1, 18);
   drawText("anti-k_{t} #it{R}=0.4",              xpos, ypos - 3 * ydiff, 1, 18);

   c->SaveAs(kOutputPlot);
   delete leg;
   delete c;
}
}  // namespace

void get_reco_spectra()
{
   TFile* fdata = TFile::Open(kDataFile, "READ");
   if (!fdata || fdata->IsZombie()) {
      std::cerr << "Failed to open " << kDataFile << std::endl;
      return;
   }

   TH1D* hdata = static_cast<TH1D*>(fdata->Get(PPUnfolding::data_hist_name()));
   if (!hdata) {
      std::cerr << "Missing " << PPUnfolding::data_hist_name() << " in " << kDataFile << std::endl;
      fdata->Close();
      return;
   }

   TH1D* hxs = static_cast<TH1D*>(hdata->Clone("h_reco_normalized_pp"));
   hxs->SetDirectory(nullptr);
   TH1ScaleByWidth(hxs);                  // -> dN/dpT (per-GeV counts)

   TFile* fout = TFile::Open(kOutputRoot, "RECREATE");
   if (fout && !fout->IsZombie()) {
      hxs->Write("h_reco_normalized_pp");
      fout->Close();
   }

   draw_reco_cross_section(hxs);

   delete hxs;
   fdata->Close();
}
