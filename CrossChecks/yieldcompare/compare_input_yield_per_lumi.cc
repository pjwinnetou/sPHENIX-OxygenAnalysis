#include <iostream>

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

namespace
{
   constexpr const char* kOOFile  = "../../HistMaker/inputdatarecohist_jet_isMB0_dijet0.root";
   constexpr const char* kOOHist  = "h_sub_jet_pt_calib_cent_all";
   constexpr const char* kPpFile  = "../../ppAnalysis/HistMaker/inputdatarecohist_pp.root";
   constexpr const char* kPpHist  = "h_sub_jet_pt_calib";

   // Mirrors ppAnalysis/Headers/basicplotutils.h (can't include alongside the OO
   // header — overlapping symbols).
   constexpr double kPpTotalLumiPbInvLocal = 21.27728;

   // Visible-MB cross sections used to convert luminosity -> # of events.
   //   L_pp (pb^-1) * 42 mb = N_pp_MB_visible
   //   L_OO (pb^-1) * 1.15 b = N_OO_MB_visible
   // 1 mb = 1e9 pb, 1 b = 1e12 pb.
   constexpr double kSigmaPpMbVisible_pb = 42e9;   // 42 mb
   constexpr double kSigmaOOMbVisible_pb = 1.15e12; // 1.15 b

   void style_overlay(TH1D* hOO, TH1D* hpp)
   {
      hOO->SetMarkerColor(kRed + 1);
      hOO->SetLineColor(kRed + 1);
      hOO->SetLineWidth(2);
      hOO->SetMarkerStyle(kFullSquare);
      hOO->SetMarkerSize(1.3);

      hpp->SetMarkerColor(kBlack);
      hpp->SetLineColor(kBlack);
      hpp->SetLineWidth(2);
      hpp->SetMarkerStyle(kFullCircle);
      hpp->SetMarkerSize(1.3);
   }

   void make_overlay_with_ratio(TH1D* hOO, TH1D* hpp,
                                double ref_line,
                                const char* ref_label,
                                const char* y_title,
                                const char* leg_OO,
                                const char* leg_pp,
                                const char* pdf_out,
                                const char* root_out)
   {
      gStyle->SetOptStat(0);
      gStyle->SetEndErrorSize(0);

      const double xmin = 19.0;
      const double xmax = 60.0;

      style_overlay(hOO, hpp);

      TH1D* hratio = static_cast<TH1D*>(hOO->Clone(Form("%s_ratio", hOO->GetName())));
      hratio->SetDirectory(nullptr);
      hratio->Divide(hpp);
      hratio->SetMarkerColor(kBlack);
      hratio->SetLineColor(kBlack);
      hratio->SetLineWidth(2);
      hratio->SetMarkerStyle(kFullCircle);
      hratio->SetMarkerSize(1.3);

      TCanvas* c = new TCanvas(Form("c_%s", hOO->GetName()), "", 700, 800);
      TPad* pTop = new TPad("pTop", "", 0.0, 0.32, 1.0, 1.0);
      TPad* pBot = new TPad("pBot", "", 0.0, 0.00, 1.0, 0.32);
      pTop->SetLeftMargin(0.15);
      pTop->SetRightMargin(0.05);
      pTop->SetTopMargin(0.06);
      pTop->SetBottomMargin(0.02);
      pTop->SetTicks(1, 1);
      pTop->SetLogy();
      pBot->SetLeftMargin(0.15);
      pBot->SetRightMargin(0.05);
      pBot->SetTopMargin(0.02);
      pBot->SetBottomMargin(0.30);
      pBot->SetTicks(1, 1);
      pTop->Draw();
      pBot->Draw();

      pTop->cd();
      hpp->SetTitle("");
      hpp->GetXaxis()->SetRangeUser(xmin, xmax);
      hpp->GetXaxis()->SetLabelSize(0.0);
      hpp->GetXaxis()->SetTitleSize(0.0);
      hpp->GetYaxis()->CenterTitle();
      hpp->GetYaxis()->SetTitle(y_title);
      hpp->GetYaxis()->SetTitleSize(0.060);
      hpp->GetYaxis()->SetTitleOffset(1.15);
      hpp->GetYaxis()->SetLabelSize(0.050);
      const double ymax = std::max(hOO->GetMaximum(), hpp->GetMaximum()) * 1e+03;
      const double ymin = std::min(hOO->GetMinimum(0), hpp->GetMinimum(0)) * 1e-02;
      hpp->SetMinimum(ymin);
      hpp->SetMaximum(ymax);
      hpp->Draw("PE");
      hOO->Draw("PE same");

      TLegend* leg = new TLegend(0.28, 0.74, 0.48, 0.88);
      SetLegendStyle(leg);
      leg->SetTextSize(0.035);
      leg->AddEntry(hOO, leg_OO, "pel");
      leg->AddEntry(hpp, leg_pp, "pel");
      leg->Draw();

      const double xpos = 0.66, ypos = 0.88, ydiff = 0.058;
      drawText("#bf{#it{sPHENIX}} Internal",         xpos, ypos,             1, 22);
      drawText("#sqrt{s_{NN}} = 200 GeV",            xpos, ypos -     ydiff, 1, 21);
      drawText("|#eta^{jet}| < 0.7",                 xpos, ypos - 2 * ydiff, 1, 18);
      drawText("anti-k_{t} R=0.4",                   xpos, ypos - 3 * ydiff, 1, 18);
      drawText("Pre-unfolding reco data",            xpos, ypos - 4 * ydiff, 1, 18);

      pBot->cd();
      hratio->SetTitle("");
      hratio->GetXaxis()->SetRangeUser(xmin, xmax);
      hratio->GetXaxis()->SetTitle("p_{T}^{jet} [GeV]");
      hratio->GetXaxis()->CenterTitle();
      hratio->GetXaxis()->SetTitleSize(0.115);
      hratio->GetXaxis()->SetTitleOffset(1.10);
      hratio->GetXaxis()->SetLabelSize(0.095);
      hratio->GetYaxis()->SetTitle("O+O / p+p");
      hratio->GetYaxis()->CenterTitle();
      hratio->GetYaxis()->SetTitleSize(0.115);
      hratio->GetYaxis()->SetTitleOffset(0.55);
      hratio->GetYaxis()->SetLabelSize(0.090);
      hratio->GetYaxis()->SetNdivisions(505);
      const double rmax = std::max(hratio->GetMaximum(), ref_line) * 1.4;
      hratio->GetYaxis()->SetRangeUser(0.0, rmax);
      hratio->Draw("PE");

      TLine* l_ref = new TLine(xmin, ref_line, xmax, ref_line);
      l_ref->SetLineColor(kBlue + 1);
      l_ref->SetLineStyle(2);
      l_ref->SetLineWidth(2);
      l_ref->Draw();
      drawText(ref_label, 0.66, 0.78, kBlue + 1, 18);

      c->SaveAs(pdf_out);

      TFile* fout = TFile::Open(root_out, "RECREATE");
      if (fout && !fout->IsZombie()) {
         hOO->Write();
         hpp->Write();
         hratio->Write();
         c->Write();
         fout->Close();
      }

      std::cout << "  bin    pT_lo   pT_hi      OO            pp           OO/pp\n";
      for (int b = 1; b <= hOO->GetNbinsX(); ++b) {
         const double yOO = hOO->GetBinContent(b);
         const double ypp = hpp->GetBinContent(b);
         std::cout << "  " << b
                   << "   " << hOO->GetBinLowEdge(b)
                   << "   " << hOO->GetBinLowEdge(b + 1)
                   << "   " << yOO
                   << "   " << ypp
                   << "   " << ((ypp > 0) ? yOO / ypp : 0.0) << std::endl;
      }
   }
}  // namespace

void compare_input_yield_per_lumi()
{
   TFile* fOO = TFile::Open(kOOFile, "READ");
   TFile* fpp = TFile::Open(kPpFile, "READ");
   if (!fOO || fOO->IsZombie() || !fpp || fpp->IsZombie()) {
      std::cerr << "Failed to open input files" << std::endl;
      return;
   }

   TH1D* hOO_in = static_cast<TH1D*>(fOO->Get(kOOHist));
   TH1D* hpp_in = static_cast<TH1D*>(fpp->Get(kPpHist));
   if (!hOO_in || !hpp_in) {
      std::cerr << "Missing input histograms" << std::endl;
      return;
   }

   // ---------- Plot 1: yield / L_int  [pb/GeV]
   {
      TH1D* hOO = static_cast<TH1D*>(hOO_in->Clone("h_yield_per_lumi_OO"));
      TH1D* hpp = static_cast<TH1D*>(hpp_in->Clone("h_yield_per_lumi_pp"));
      hOO->SetDirectory(nullptr);
      hpp->SetDirectory(nullptr);

      hOO->Scale(1.0 / kOOTotalLumiPbInv);
      hpp->Scale(1.0 / kPpTotalLumiPbInvLocal);
      TH1ScaleByWidth(hOO);
      TH1ScaleByWidth(hpp);

      std::cout << "\n=== Plot 1: yield / L_int [pb/GeV] ===" << std::endl;
      make_overlay_with_ratio(
          hOO, hpp,
          /*ref_line=*/256.0, /*ref_label=*/"A^{2} = 256",
          /*y_title=*/"#frac{1}{L_{int}} #frac{dN}{dp_{T}} [pb/GeV]",
          /*leg_OO=*/Form("O+O, L = %.4g pb^{-1}", kOOTotalLumiPbInv),
          /*leg_pp=*/Form("p+p, L = %.4g pb^{-1}", kPpTotalLumiPbInvLocal),
          /*pdf_out=*/"c_input_yield_per_lumi_OO_vs_pp.pdf",
          /*root_out=*/"input_yield_per_lumi_OO_vs_pp.root");
   }

   // ---------- Plot 2: yield / N_events  [1/GeV]
   //   N_pp_MB = L_pp [pb^-1] * sigma_pp_MB_visible [pb]   (= 42 mb in pb)
   //   N_OO_MB = L_OO [pb^-1] * sigma_OO_MB_visible [pb]   (= 1.15 b in pb)
   {
      TH1D* hOO = static_cast<TH1D*>(hOO_in->Clone("h_yield_per_event_OO"));
      TH1D* hpp = static_cast<TH1D*>(hpp_in->Clone("h_yield_per_event_pp"));
      hOO->SetDirectory(nullptr);
      hpp->SetDirectory(nullptr);

      const double N_pp = kPpTotalLumiPbInvLocal * kSigmaPpMbVisible_pb;
      const double N_OO = kOOTotalLumiPbInv      * kSigmaOOMbVisible_pb;
      std::cout << "\n=== Plot 2: yield / N_events  ===" << std::endl;
      std::cout << "  N_pp = L_pp * 42 mb = " << N_pp << std::endl;
      std::cout << "  N_OO = L_OO * 1.15 b = " << N_OO
                << "   (header kOOEventsMB = " << kOOEventsMB << ")" << std::endl;

      hOO->Scale(1.0 / N_OO);
      hpp->Scale(1.0 / N_pp);
      TH1ScaleByWidth(hOO);
      TH1ScaleByWidth(hpp);

      make_overlay_with_ratio(
          hOO, hpp,
          /*ref_line=*/kNcollInclusive,
          /*ref_label=*/Form("#LTN_{coll}#GT_{0-100%%} = %.2f", kNcollInclusive),
          /*y_title=*/"#frac{1}{N_{evt}} #frac{dN}{dp_{T}} [1/GeV]",
          /*leg_OO=*/Form("O+O, N_{evt} = %.3g", N_OO),
          /*leg_pp=*/Form("p+p, N_{evt} = %.3g", N_pp),
          /*pdf_out=*/"c_input_yield_per_event_OO_vs_pp.pdf",
          /*root_out=*/"input_yield_per_event_OO_vs_pp.root");
   }

   fOO->Close();
   fpp->Close();
}
