#include <iostream>

#include "TCanvas.h"
#include "TChain.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TPad.h"
#include "TStyle.h"
#include "TTree.h"

#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "../../Headers/basicplotutils.h"

namespace
{
   constexpr const char* kMainFile     = "../../Skimmer/outree_skimppjet_run53831only.root";
   constexpr const char* kPpOldPattern = "../../TTrees/Data/ppData/Ana521_2025p007_v001_VtxCut60_dst_jet-00053831-*/outtree_*.root";

   constexpr float kVzCut     = 60.0f;
   constexpr float kJetEtaCut = 0.7f;
   constexpr int   kMaxJets   = 10000;

   constexpr double kXmin = 19.0;
   constexpr double kXmax = 70.0;
   constexpr int    kNbin = 51;  // 1 GeV bins

   void fill_main(TH1D* h)
   {
      TFile* f = TFile::Open(kMainFile, "READ");
      if (!f || f->IsZombie()) { std::cerr << "Cannot open " << kMainFile << std::endl; return; }
      TTree* t = static_cast<TTree*>(f->Get("tree"));
      if (!t) { std::cerr << "No tree in " << kMainFile << std::endl; return; }

      Float_t vz;
      Short_t nJets;
      Float_t jet_pt[kMaxJets];
      Float_t jet_eta[kMaxJets];

      t->SetBranchStatus("*", 0);
      t->SetBranchStatus("vz", 1);
      t->SetBranchStatus("nJets", 1);
      t->SetBranchStatus("jet_pt", 1);
      t->SetBranchStatus("jet_eta", 1);
      t->SetBranchAddress("vz", &vz);
      t->SetBranchAddress("nJets", &nJets);
      t->SetBranchAddress("jet_pt", jet_pt);
      t->SetBranchAddress("jet_eta", jet_eta);

      const Long64_t n = t->GetEntries();
      std::cout << "[main]   entries=" << n << std::endl;
      for (Long64_t i = 0; i < n; ++i) {
         t->GetEntry(i);
         if (std::fabs(vz) >= kVzCut) continue;
         for (int j = 0; j < nJets; ++j) {
            if (std::fabs(jet_eta[j]) > kJetEtaCut) continue;
            h->Fill(jet_pt[j]);
         }
      }
      f->Close();
   }

   void fill_pp(const char* pattern, TH1D* h, const char* tag)
   {
      TChain* c = new TChain("towerntup");
      const int nadded = c->Add(pattern);
      if (nadded == 0 || c->GetEntries() == 0) {
         std::cerr << "[" << tag << "] no entries from pattern: " << pattern << std::endl;
         delete c;
         return;
      }

      Float_t vz;
      Short_t nJets;
      Float_t jet_pt[kMaxJets];
      Float_t jet_eta[kMaxJets];

      c->SetBranchStatus("*", 0);
      c->SetBranchStatus("vz", 1);
      c->SetBranchStatus("nJets", 1);
      c->SetBranchStatus("jet_pt", 1);
      c->SetBranchStatus("jet_eta", 1);
      c->SetBranchAddress("vz", &vz);
      c->SetBranchAddress("nJets", &nJets);
      c->SetBranchAddress("jet_pt", jet_pt);
      c->SetBranchAddress("jet_eta", jet_eta);

      const Long64_t n = c->GetEntries();
      std::cout << "[" << tag << "] entries=" << n << "  trees=" << c->GetNtrees() << std::endl;
      for (Long64_t i = 0; i < n; ++i) {
         c->GetEntry(i);
         if (std::fabs(vz) >= kVzCut) continue;
         for (int j = 0; j < nJets; ++j) {
            if (std::fabs(jet_eta[j]) > kJetEtaCut) continue;
            h->Fill(jet_pt[j]);
         }
      }
      delete c;
   }
}  // namespace

void compare_jet_pt_uncalib_run53831()
{
   gStyle->SetOptStat(0);
   gStyle->SetEndErrorSize(0);

   TH1D* hMain  = new TH1D("h_jet_pt_main",   ";p_{T}^{jet,raw} [GeV];Raw counts", kNbin, kXmin, kXmax);
   TH1D* hPpOld = new TH1D("h_jet_pt_pp_old", ";p_{T}^{jet,raw} [GeV];Raw counts", kNbin, kXmin, kXmax);
   hMain->Sumw2();  hPpOld->Sumw2();
   hMain->SetDirectory(nullptr); hPpOld->SetDirectory(nullptr);

   fill_main(hMain);
   fill_pp(kPpOldPattern, hPpOld, "pp-old");

   hMain ->SetMarkerColor(kRed + 1);  hMain ->SetLineColor(kRed + 1);  hMain ->SetLineWidth(2); hMain ->SetMarkerStyle(kFullSquare); hMain ->SetMarkerSize(1.0);
   hPpOld->SetMarkerColor(kBlack);    hPpOld->SetLineColor(kBlack);    hPpOld->SetLineWidth(2); hPpOld->SetMarkerStyle(kFullCircle); hPpOld->SetMarkerSize(1.0);

   TH1D* hRatio = static_cast<TH1D*>(hPpOld->Clone("h_ratio_old_over_main"));
   hRatio->SetDirectory(nullptr);
   hRatio->Divide(hMain);

   TCanvas* c = new TCanvas("c_jet_pt_uncalib_run53831", "", 700, 800);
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
   hMain->GetXaxis()->SetRangeUser(kXmin, kXmax);
   hMain->GetXaxis()->SetLabelSize(0.0);
   hMain->GetXaxis()->SetTitleSize(0.0);
   hMain->GetYaxis()->CenterTitle();
   hMain->GetYaxis()->SetTitle("Raw counts");
   hMain->GetYaxis()->SetTitleSize(0.060);
   hMain->GetYaxis()->SetTitleOffset(1.15);
   hMain->GetYaxis()->SetLabelSize(0.050);
   const double ymax = std::max(hMain->GetMaximum(), hPpOld->GetMaximum()) * 1e+02;
   hMain->SetMinimum(0.5);
   hMain->SetMaximum(ymax);
   hMain->Draw("PE");
   hPpOld->Draw("PE same");

   TLegend* leg = new TLegend(0.32, 0.74, 0.62, 0.88);
   SetLegendStyle(leg);
   leg->SetTextSize(0.033);
   leg->AddEntry(hMain,  Form("main (run 53831, hanpuj), N=%.3g", hMain ->GetEntries()), "pel");
   leg->AddEntry(hPpOld, Form("pp Ana521 (dijet on sub), N=%.3g", hPpOld->GetEntries()), "pel");
   leg->Draw();

   const double xpos = 0.66, ypos = 0.88, ydiff = 0.058;
   drawText("#bf{#it{sPHENIX}} Internal",        xpos, ypos,             1, 22);
   drawText("p+p #sqrt{s} = 200 GeV, run 53831", xpos, ypos -     ydiff, 1, 21);
   drawText("anti-k_{t} R=0.4, unsub raw p_{T}", xpos, ypos - 2 * ydiff, 1, 18);
   drawText("|#eta^{jet}| < 0.7",                xpos, ypos - 3 * ydiff, 1, 18);
   drawText("|v_{z}| < 60 cm",                   xpos, ypos - 4 * ydiff, 1, 18);

   pBot->cd();
   hRatio->SetTitle("");
   hRatio->GetXaxis()->SetRangeUser(kXmin, kXmax);
   hRatio->GetXaxis()->SetTitle("p_{T}^{jet,raw} [GeV]");
   hRatio->GetXaxis()->CenterTitle();
   hRatio->GetXaxis()->SetTitleSize(0.115);
   hRatio->GetXaxis()->SetTitleOffset(1.10);
   hRatio->GetXaxis()->SetLabelSize(0.095);
   hRatio->GetYaxis()->SetTitle("pp-old / main");
   hRatio->GetYaxis()->CenterTitle();
   hRatio->GetYaxis()->SetTitleSize(0.115);
   hRatio->GetYaxis()->SetTitleOffset(0.55);
   hRatio->GetYaxis()->SetLabelSize(0.090);
   hRatio->GetYaxis()->SetNdivisions(505);
   const double rmax = hRatio->GetMaximum() * 1.3;
   hRatio->GetYaxis()->SetRangeUser(0.0, (rmax > 0 ? rmax : 2.0));
   hRatio->Draw("PE");

   c->SaveAs("c_jet_pt_uncalib_run53831.pdf");

   TFile* fout = TFile::Open("jet_pt_uncalib_run53831.root", "RECREATE");
   if (fout && !fout->IsZombie()) {
      hMain->Write();
      hPpOld->Write();
      hRatio->Write();
      c->Write();
      fout->Close();
   }

   std::cout << "\n  bin   pT_lo  pT_hi       main        pp-old    old/main" << std::endl;
   for (int b = 1; b <= hMain->GetNbinsX(); ++b) {
      const double yM = hMain ->GetBinContent(b);
      const double yO = hPpOld->GetBinContent(b);
      std::cout << "  " << b
                << "    " << hMain->GetBinLowEdge(b)
                << "    " << hMain->GetBinLowEdge(b + 1)
                << "    " << yM
                << "    " << yO
                << "    " << ((yM > 0) ? yO / yM : 0.0)
                << std::endl;
   }
}
