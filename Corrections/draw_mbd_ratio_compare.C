// A/B comparison of the MBD-weight ratio with vs without the calo-ET truth-smear
// weight applied during derivation.
//
// Inputs:
//   plots_jet_centrality/ratio_mbd_charge_sum_no_caloet.root   (vz weight only)
//   plots_jet_centrality/ratio_mbd_charge_sum_with_caloet.root (calo-ET + vz)
//
// Output: plots_jet_centrality/c_mbd_ratio_compare_caloet_ab.pdf

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TLine.h"
#include "TPad.h"
#include "TStyle.h"
#include <iostream>

#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"

void draw_mbd_ratio_compare()
{
   gStyle->SetOptStat(0);

   TFile *fa = TFile::Open("plots_jet_centrality/ratio_mbd_charge_sum_no_caloet.root",   "READ");
   TFile *fb = TFile::Open("plots_jet_centrality/ratio_mbd_charge_sum_with_caloet.root", "READ");
   if (!fa || fa->IsZombie() || !fb || fb->IsZombie()) {
      std::cerr << "Cannot open one of the input ratio files." << std::endl;
      return;
   }
   TH1D *hA = (TH1D *)fa->Get("h_ratio_mbd_charge_sum");
   TH1D *hB = (TH1D *)fb->Get("h_ratio_mbd_charge_sum");
   if (!hA || !hB) { std::cerr << "Missing h_ratio_mbd_charge_sum in one of the files." << std::endl; return; }
   hA = (TH1D *)hA->Clone("hA"); hA->SetDirectory(nullptr);
   hB = (TH1D *)hB->Clone("hB"); hB->SetDirectory(nullptr);

   hA->SetMarkerStyle(kFullCircle); hA->SetMarkerColor(kBlack);   hA->SetLineColor(kBlack);   hA->SetLineWidth(2);
   hB->SetMarkerStyle(kOpenSquare); hB->SetMarkerColor(kRed + 1); hB->SetLineColor(kRed + 1); hB->SetLineWidth(2);

   TH1D *r = (TH1D *)hB->Clone("hB_over_hA");
   r->SetDirectory(nullptr);
   r->Divide(hA);
   r->SetMarkerStyle(kFullCircle); r->SetMarkerColor(kBlack); r->SetLineColor(kBlack); r->SetLineWidth(2);

   TCanvas *c = new TCanvas("c_mbd_ratio_compare", "", 600, 700);
   TPad *p1 = new TPad("p1", "", 0., 0.30, 1., 1.);
   TPad *p2 = new TPad("p2", "", 0., 0.,   1., 0.30);
   p1->SetBottomMargin(0.02); p1->SetTopMargin(0.06); p1->SetLeftMargin(0.13); p1->SetRightMargin(0.05);
   p2->SetTopMargin(0.02);    p2->SetBottomMargin(0.30); p2->SetLeftMargin(0.13); p2->SetRightMargin(0.05);
   p1->SetTicks(1, 1); p2->SetTicks(1, 1);
   p1->Draw(); p2->Draw();

   p1->cd();
   hA->GetXaxis()->SetLabelSize(0);
   hA->GetYaxis()->SetTitle("Data / MC (MBD charge sum)");
   hA->GetYaxis()->CenterTitle();
   hA->SetTitle("");
   const double ymax = std::max(hA->GetMaximum(), hB->GetMaximum()) * 1.15;
   hA->GetYaxis()->SetRangeUser(0., ymax);
   hA->Draw("Hist E");
   hB->Draw("Hist E same");

   TLegend *leg = new TLegend(0.18, 0.70, 0.55, 0.85);
   leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.038);
   leg->AddEntry(hA, "MBD ratio (no calo-ET wt)", "pl");
   leg->AddEntry(hB, "MBD ratio (with calo-ET wt)", "pl");
   leg->Draw();

   drawText("#bf{#it{sPHENIX}} Internal", 0.55, 0.87, 1, 21);
   drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", 0.55, 0.80, 1, 21);
   drawText("Jet events", 0.55, 0.73, 1, 16);

   p2->cd();
   r->SetTitle("");
   r->GetXaxis()->SetTitle("MBD charge sum");
   r->GetYaxis()->SetTitle("with / no calo-ET");
   r->GetXaxis()->CenterTitle(); r->GetYaxis()->CenterTitle();
   r->GetXaxis()->SetTitleSize(0.11); r->GetXaxis()->SetLabelSize(0.09);
   r->GetYaxis()->SetTitleSize(0.10); r->GetYaxis()->SetLabelSize(0.09);
   r->GetYaxis()->SetTitleOffset(0.55); r->GetYaxis()->SetNdivisions(504);
   r->GetYaxis()->SetRangeUser(0., 2.);
   r->Draw("Hist E");
   TLine *line = new TLine(r->GetXaxis()->GetXmin(), 1., r->GetXaxis()->GetXmax(), 1.);
   line->SetLineStyle(2); line->SetLineColor(kGray + 1); line->Draw();

   const char *out_pdf = "plots_jet_centrality/c_mbd_ratio_compare_caloet_ab.pdf";
   c->SaveAs(out_pdf);
   std::cout << "Saved " << out_pdf << std::endl;
}
