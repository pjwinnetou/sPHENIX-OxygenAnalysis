#include <iostream>

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TLine.h"
#include "TPad.h"
#include "TStyle.h"
#include "TTree.h"

#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "../../Headers/basicplotutils.h"

namespace
{
   constexpr const char* kMainFile = "../../Skimmer/outree_skimppjet_runinpp_merged.root";
   constexpr const char* kPpFile   = "../../ppAnalysis/Skimmer/outtree_skimjetpp_data_trigger_jet10_merged.root";

   constexpr float kVzCut     = 60.0f;
   constexpr float kJetEtaCut = 0.7f;
   constexpr int   kMaxJets   = 10000;

   TH1D* fill_main(const char* path, const char* hname)
   {
      TFile* f = TFile::Open(path, "READ");
      if (!f || f->IsZombie()) { std::cerr << "Failed to open " << path << std::endl; return nullptr; }
      TTree* t = static_cast<TTree*>(f->Get("tree"));
      if (!t) { std::cerr << "No tree in " << path << std::endl; return nullptr; }

      Float_t vz;
      Short_t nJets;
      Float_t jet_pt_calib[kMaxJets];
      Float_t jet_eta[kMaxJets];

      t->SetBranchStatus("*", 0);
      t->SetBranchStatus("vz", 1);
      t->SetBranchStatus("nJets", 1);
      t->SetBranchStatus("jet_pt_calib", 1);
      t->SetBranchStatus("jet_eta", 1);
      t->SetBranchAddress("vz", &vz);
      t->SetBranchAddress("nJets", &nJets);
      t->SetBranchAddress("jet_pt_calib", jet_pt_calib);
      t->SetBranchAddress("jet_eta", jet_eta);

      TH1D* h = new TH1D(hname, ";p_{T,calib}^{jet} [GeV];Raw counts",
                         n_ptbinjet_jettrig_calib, ptbinjet_calib_jettrig);
      h->SetDirectory(nullptr);
      h->Sumw2();

      const Long64_t n = t->GetEntries();
      std::cout << "[main] entries=" << n << std::endl;
      for (Long64_t i = 0; i < n; ++i) {
         t->GetEntry(i);
         if (std::fabs(vz) >= kVzCut) continue;
         for (int j = 0; j < nJets; ++j) {
            if (std::fabs(jet_eta[j]) > kJetEtaCut) continue;
            h->Fill(jet_pt_calib[j]);
         }
      }
      f->Close();
      return h;
   }

   TH1D* fill_pp(const char* path, const char* hname)
   {
      TFile* f = TFile::Open(path, "READ");
      if (!f || f->IsZombie()) { std::cerr << "Failed to open " << path << std::endl; return nullptr; }
      TTree* t = static_cast<TTree*>(f->Get("tree"));
      if (!t) { std::cerr << "No tree in " << path << std::endl; return nullptr; }

      Float_t vz;
      Short_t nJets;
      Float_t jet_calib_pt[kMaxJets];
      Float_t jet_eta[kMaxJets];

      t->SetBranchStatus("*", 0);
      t->SetBranchStatus("vz", 1);
      t->SetBranchStatus("nJets", 1);
      t->SetBranchStatus("jet_calib_pt", 1);
      t->SetBranchStatus("jet_eta", 1);
      t->SetBranchAddress("vz", &vz);
      t->SetBranchAddress("nJets", &nJets);
      t->SetBranchAddress("jet_calib_pt", jet_calib_pt);
      t->SetBranchAddress("jet_eta", jet_eta);

      TH1D* h = new TH1D(hname, ";p_{T,calib}^{jet} [GeV];Raw counts",
                         n_ptbinjet_jettrig_calib, ptbinjet_calib_jettrig);
      h->SetDirectory(nullptr);
      h->Sumw2();

      const Long64_t n = t->GetEntries();
      std::cout << "[pp]   entries=" << n << std::endl;
      for (Long64_t i = 0; i < n; ++i) {
         t->GetEntry(i);
         if (std::fabs(vz) >= kVzCut) continue;
         for (int j = 0; j < nJets; ++j) {
            if (std::fabs(jet_eta[j]) > kJetEtaCut) continue;
            h->Fill(jet_calib_pt[j]);
         }
      }
      f->Close();
      return h;
   }
}  // namespace

void compare_jet_calib_pt_main_vs_pp()
{
   TH1D* hMain = fill_main(kMainFile, "h_jet_calib_pt_main");
   TH1D* hPp   = fill_pp  (kPpFile,   "h_jet_calib_pt_pp");
   if (!hMain || !hPp) return;

   gStyle->SetOptStat(0);
   gStyle->SetEndErrorSize(0);

   const double xmin = 16.0;
   const double xmax = 60.0;

   hMain->SetMarkerColor(kRed + 1);
   hMain->SetLineColor(kRed + 1);
   hMain->SetLineWidth(2);
   hMain->SetMarkerStyle(kFullSquare);
   hMain->SetMarkerSize(1.3);

   hPp->SetMarkerColor(kBlack);
   hPp->SetLineColor(kBlack);
   hPp->SetLineWidth(2);
   hPp->SetMarkerStyle(kFullCircle);
   hPp->SetMarkerSize(1.3);

   TH1D* hratio = static_cast<TH1D*>(hMain->Clone("h_jet_calib_pt_ratio"));
   hratio->SetDirectory(nullptr);
   hratio->Divide(hPp);
   hratio->SetMarkerColor(kBlack);
   hratio->SetLineColor(kBlack);
   hratio->SetLineWidth(2);
   hratio->SetMarkerStyle(kFullCircle);

   TCanvas* c = new TCanvas("c_jet_calib_pt_main_vs_pp", "", 700, 800);
   TPad* pTop = new TPad("pTop", "", 0.0, 0.32, 1.0, 1.0);
   TPad* pBot = new TPad("pBot", "", 0.0, 0.00, 1.0, 0.32);
   pTop->SetLeftMargin(0.15); pTop->SetRightMargin(0.05);
   pTop->SetTopMargin(0.06);  pTop->SetBottomMargin(0.02);
   pTop->SetTicks(1, 1); pTop->SetLogy();
   pBot->SetLeftMargin(0.15); pBot->SetRightMargin(0.05);
   pBot->SetTopMargin(0.02);  pBot->SetBottomMargin(0.30);
   pBot->SetTicks(1, 1);
   pTop->Draw(); pBot->Draw();

   pTop->cd();
   hMain->SetTitle("");
   hMain->GetXaxis()->SetRangeUser(xmin, xmax);
   hMain->GetXaxis()->SetLabelSize(0.0);
   hMain->GetXaxis()->SetTitleSize(0.0);
   hMain->GetYaxis()->CenterTitle();
   hMain->GetYaxis()->SetTitle("Raw counts");
   hMain->GetYaxis()->SetTitleSize(0.060);
   hMain->GetYaxis()->SetTitleOffset(1.15);
   hMain->GetYaxis()->SetLabelSize(0.050);
   const double ymax = std::max(hMain->GetMaximum(), hPp->GetMaximum()) * 1e+02;
   const double ymin = std::max(0.5,
                                std::min(hMain->GetMinimum(0), hPp->GetMinimum(0)) * 1e-02);
   hMain->SetMinimum(ymin);
   hMain->SetMaximum(ymax);
   hMain->Draw("PE");
   hPp->Draw("PE same");

   TLegend* leg = new TLegend(0.28, 0.74, 0.55, 0.88);
   SetLegendStyle(leg);
   leg->SetTextSize(0.035);
   leg->AddEntry(hMain, Form("Main analysis (runs matched in pp-old), N=%.3g", hMain->GetEntries()), "pel");
   leg->AddEntry(hPp,   Form("ppAnalysis skim, N=%.3g",                hPp->GetEntries()),   "pel");
   leg->Draw();

   const double xpos = 0.66, ypos = 0.88, ydiff = 0.058;
   drawText("#bf{#it{sPHENIX}} Internal",         xpos, ypos,             1, 22);
   drawText("p+p #sqrt{s} = 200 GeV",             xpos, ypos -     ydiff, 1, 21);
   drawText("|#eta^{jet}| < 0.7",                 xpos, ypos - 2 * ydiff, 1, 18);
   drawText("anti-k_{t} R=0.4, unsubtracted",     xpos, ypos - 3 * ydiff, 1, 18);
   drawText("|v_{z}| < 60 cm",                    xpos, ypos - 4 * ydiff, 1, 18);

   pBot->cd();
   hratio->SetTitle("");
   hratio->GetXaxis()->SetRangeUser(xmin, xmax);
   hratio->GetXaxis()->SetTitle("p_{T,calib}^{jet} [GeV]");
   hratio->GetXaxis()->CenterTitle();
   hratio->GetXaxis()->SetTitleSize(0.115);
   hratio->GetXaxis()->SetTitleOffset(1.10);
   hratio->GetXaxis()->SetLabelSize(0.095);
   hratio->GetYaxis()->SetTitle("Main / pp");
   hratio->GetYaxis()->CenterTitle();
   hratio->GetYaxis()->SetTitleSize(0.115);
   hratio->GetYaxis()->SetTitleOffset(0.55);
   hratio->GetYaxis()->SetLabelSize(0.090);
   hratio->GetYaxis()->SetNdivisions(505);
   const double rmax = hratio->GetMaximum() * 1.4;
   hratio->GetYaxis()->SetRangeUser(0.0, rmax);
   hratio->Draw("PE");

   c->SaveAs("c_jet_calib_pt_main_vs_pp.pdf");

   TFile* fout = TFile::Open("jet_calib_pt_main_vs_pp.root", "RECREATE");
   if (fout && !fout->IsZombie()) {
      hMain->Write();
      hPp->Write();
      hratio->Write();
      c->Write();
      fout->Close();
   }

   std::cout << "\n  bin    pT_lo    pT_hi      Main          pp        Main/pp\n";
   for (int b = 1; b <= hMain->GetNbinsX(); ++b) {
      const double yM = hMain->GetBinContent(b);
      const double yP = hPp->GetBinContent(b);
      std::cout << "  " << b
                << "   " << hMain->GetBinLowEdge(b)
                << "   " << hMain->GetBinLowEdge(b + 1)
                << "   " << yM
                << "   " << yP
                << "   " << ((yP > 0) ? yM / yP : 0.0) << std::endl;
   }
}
