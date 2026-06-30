#include <cmath>
#include <iostream>
#include <string>

#include "TCanvas.h"
#include "TFile.h"
#include "TGraphAsymmErrors.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TPad.h"
#include "TStyle.h"
#include "TSystem.h"

#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "/sphenix/user/jpark4/Utility/commonUtility.h"

#include "../Headers/basicplotutils.h"

// QA: pp cross section from this analysis vs the hanpuj PPG09 reference,
// with a my/hanpuj ratio panel. Limited to [16, 70] GeV where both exist.

namespace
{
constexpr const char* kMineFile = "final_spectrum_pp.root";
constexpr const char* kMineHist = "h_cross_section_pp";
constexpr const char* kRefFile  =
    "/sphenix/user/hanpuj/CaloDataAna24_ppg09/offline/analysis_unfold_test/backup/backup_59/output_final_spectrum.root";
constexpr const char* kRefGraph = "g_r04_sphenix_result";
constexpr const char* kOutPdf   = "c_compare_pp_reference.pdf";
constexpr const char* kOutRoot  = "compare_pp_reference.root";

constexpr double kRangeMin = 19.0;  // skip my [16,19] bin (no hanpuj counterpart)
constexpr double kRangeMax = 70.0;

int find_hist_bin(TH1D* h, double x)
{
   const int b = h->FindBin(x);
   if (b < 1 || b > h->GetNbinsX()) return -1;
   return b;
}

double sym_div_err(double a, double sa, double b, double sb)
{
   if (!(a > 0.0) || !(b > 0.0)) return 0.0;
   const double r = a / b;
   const double term_a = sa / a;
   const double term_b = sb / b;
   return std::fabs(r) * std::sqrt(term_a * term_a + term_b * term_b);
}
}  // namespace

void compare_pp_reference()
{
   gStyle->SetOptStat(0);
   gStyle->SetEndErrorSize(0);

   TFile* fmine = TFile::Open(kMineFile, "READ");
   if (!fmine || fmine->IsZombie()) {
      std::cerr << "cannot open " << kMineFile << std::endl;
      return;
   }
   TH1D* hmine = static_cast<TH1D*>(fmine->Get(kMineHist));
   if (!hmine) { std::cerr << "missing " << kMineHist << std::endl; fmine->Close(); return; }
   hmine = static_cast<TH1D*>(hmine->Clone("h_xs_mine"));
   hmine->SetDirectory(nullptr);
   fmine->Close();

   TFile* fref = TFile::Open(kRefFile, "READ");
   if (!fref || fref->IsZombie()) {
      std::cerr << "cannot open " << kRefFile << std::endl;
      delete hmine;
      return;
   }
   TGraphAsymmErrors* gref = static_cast<TGraphAsymmErrors*>(fref->Get(kRefGraph));
   if (!gref) { std::cerr << "missing " << kRefGraph << std::endl; fref->Close(); delete hmine; return; }
   gref = static_cast<TGraphAsymmErrors*>(gref->Clone("g_xs_ref"));
   fref->Close();

   // Build the ratio graph: at each hanpuj x in [16, 70], use the matching bin of hmine.
   TGraphAsymmErrors* gratio = new TGraphAsymmErrors();
   gratio->SetName("g_ratio_mine_over_ref");
   int ip = 0;
   for (int i = 0; i < gref->GetN(); ++i) {
      const double xref = gref->GetPointX(i);
      if (xref < kRangeMin || xref > kRangeMax) continue;
      const int b = find_hist_bin(hmine, xref);
      if (b < 0) continue;
      const double ymine    = hmine->GetBinContent(b);
      const double ymine_e  = hmine->GetBinError(b);
      const double yref     = gref->GetPointY(i);
      const double yref_eh  = gref->GetErrorYhigh(i);
      const double yref_el  = gref->GetErrorYlow(i);
      if (!(ymine > 0.0) || !(yref > 0.0)) continue;

      const double r = ymine / yref;
      // Asymmetric error: propagate independently for high/low side of ref.
      const double rerr_h = sym_div_err(ymine, ymine_e, yref, yref_el);
      const double rerr_l = sym_div_err(ymine, ymine_e, yref, yref_eh);
      const double xbinw  = hmine->GetBinWidth(b);

      gratio->SetPoint(ip, xref, r);
      gratio->SetPointError(ip, xbinw * 0.5, xbinw * 0.5, rerr_l, rerr_h);
      ++ip;
   }
   std::cout << "Ratio points (mine/hanpuj) in [" << kRangeMin << ", " << kRangeMax
             << "] GeV: " << gratio->GetN() << std::endl;
   for (int i = 0; i < gratio->GetN(); ++i) {
      std::cout << "  pT=" << gratio->GetPointX(i) << "  ratio=" << gratio->GetPointY(i)
                << "  -" << gratio->GetErrorYlow(i) << " +" << gratio->GetErrorYhigh(i) << std::endl;
   }

   // ---- Plot ----
   TCanvas* c = new TCanvas("c_compare_pp_reference", "", 700, 800);
   TPad* p1 = new TPad("p1", "", 0.0, 0.32, 1.0, 1.0);
   TPad* p2 = new TPad("p2", "", 0.0, 0.0, 1.0, 0.32);
   p1->SetLeftMargin(0.15);
   p1->SetRightMargin(0.05);
   p1->SetTopMargin(0.07);
   p1->SetBottomMargin(0.0);
   p1->SetTicks(1, 1);
   p1->SetLogy();
   p1->Draw();
   p2->SetLeftMargin(0.15);
   p2->SetRightMargin(0.05);
   p2->SetTopMargin(0.0);
   p2->SetBottomMargin(0.32);
   p2->SetTicks(1, 1);
   p2->SetGridy();
   p2->Draw();

   // top: spectra
   p1->cd();
   hmine->SetTitle("");
   hmine->SetMarkerColor(kBlack);
   hmine->SetLineColor(kBlack);
   hmine->SetLineWidth(2);
   hmine->SetMarkerStyle(kFullCircle);
   hmine->SetMarkerSize(1.3);
   hmine->GetXaxis()->SetRangeUser(kRangeMin, kRangeMax);
   hmine->GetYaxis()->SetTitle("#frac{d#sigma}{dp_{T}d#eta} [pb/GeV]");
   hmine->GetYaxis()->CenterTitle();
   hmine->GetYaxis()->SetTitleSize(0.055);
   hmine->GetYaxis()->SetLabelSize(0.05);
   hmine->GetYaxis()->SetTitleOffset(1.25);
   hmine->SetMinimum(1e-3);
   hmine->SetMaximum(1e+8);
   hmine->Draw("PE");

   gref->SetMarkerColor(kRed + 1);
   gref->SetLineColor(kRed + 1);
   gref->SetLineWidth(2);
   gref->SetMarkerStyle(kFullSquare);
   gref->SetMarkerSize(1.2);
   gref->Draw("P SAME");

   TLegend* leg = new TLegend(0.55, 0.72, 0.93, 0.88);
   SetLegendStyle(leg);
   leg->SetTextSize(0.038);
   leg->AddEntry(hmine, "This analysis", "pel");
   leg->AddEntry(gref,  "PPG09 (hanpuj backup_59)", "pel");
   leg->Draw();

   const double xpos = 0.20, ypos = 0.86, ydiff = 0.07;
   drawText("#bf{#it{sPHENIX}} Internal",       xpos, ypos,             1, 22);
   drawText("p+p #sqrt{s} = 200 GeV",           xpos, ypos -     ydiff, 1, 21);
   drawText("|#eta^{jet}| < 0.7, anti-k_{t} #it{R}=0.4", xpos, ypos - 2 * ydiff, 1, 18);

   // bottom: ratio
   p2->cd();
   TH1D* hframe = new TH1D("h_ratio_frame", "", 1, kRangeMin, kRangeMax);
   hframe->SetDirectory(nullptr);
   hframe->SetMinimum(0.0);
   hframe->SetMaximum(2.0);
   hframe->GetXaxis()->SetTitle("p_{T}^{jet} [GeV]");
   hframe->GetYaxis()->SetTitle("This / PPG09");
   hframe->GetXaxis()->CenterTitle();
   hframe->GetYaxis()->CenterTitle();
   hframe->GetXaxis()->SetTitleSize(0.115);
   hframe->GetYaxis()->SetTitleSize(0.105);
   hframe->GetXaxis()->SetLabelSize(0.095);
   hframe->GetYaxis()->SetLabelSize(0.095);
   hframe->GetXaxis()->SetTitleOffset(1.10);
   hframe->GetYaxis()->SetTitleOffset(0.65);
   hframe->GetXaxis()->SetNdivisions(508);
   hframe->GetYaxis()->SetNdivisions(505);
   hframe->Draw("AXIS");

   dashedLine(kRangeMin, 1.0, kRangeMax, 1.0, 1, 1);

   gratio->SetMarkerColor(kBlack);
   gratio->SetLineColor(kBlack);
   gratio->SetLineWidth(2);
   gratio->SetMarkerStyle(kFullCircle);
   gratio->SetMarkerSize(1.3);
   gratio->Draw("P SAME");

   c->SaveAs(kOutPdf);

   TFile* fout = TFile::Open(kOutRoot, "RECREATE");
   if (fout && !fout->IsZombie()) {
      hmine ->Write("h_xs_mine");
      gref  ->Write("g_xs_ref");
      gratio->Write("g_ratio_mine_over_ref");
      fout->Close();
   }

   delete leg;
   delete hframe;
   delete c;
   delete hmine;
   delete gref;
   delete gratio;
}
