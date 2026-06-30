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
   constexpr const char* kMainFile      = "../../Skimmer/outree_skimppjet_run51093only.root";
   constexpr const char* kPpOldPattern  = "../../TTrees/Data/ppData/Ana521_2025p007_v001_VtxCut60_dst_jet-00051093-*/outtree_*.root";
   constexpr const char* kPpNewPattern  = "../../TTrees/Data/ppData/Test_Ana521_2025p007_v001_VtxCut60_dst_jet-00051093-*/outtree_*.root";
   constexpr const char* kPpNewV2Pattern = "../../TTrees/Data/ppData/Test2_Ana521_2025p007_v001_VtxCut60_dst_jet-00051093-*/outtree_*.root";

   constexpr float kVzCut     = 60.0f;
   constexpr float kJetEtaCut = 0.7f;
   constexpr int   kMaxJets   = 10000;

   constexpr double kXmin = 5.0;
   constexpr double kXmax = 70.0;
   constexpr int    kNbin = 65;  // 1 GeV bins

   TH1D* fill_main(TH1D* h)
   {
      TFile* f = TFile::Open(kMainFile, "READ");
      if (!f || f->IsZombie()) { std::cerr << "Cannot open " << kMainFile << std::endl; return h; }
      TTree* t = static_cast<TTree*>(f->Get("tree"));
      if (!t) { std::cerr << "No tree in " << kMainFile << std::endl; return h; }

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
      std::cout << "[main]  entries=" << n << std::endl;
      for (Long64_t i = 0; i < n; ++i) {
         t->GetEntry(i);
         if (std::fabs(vz) >= kVzCut) continue;
         for (int j = 0; j < nJets; ++j) {
            if (std::fabs(jet_eta[j]) > kJetEtaCut) continue;
            h->Fill(jet_pt[j]);
         }
      }
      f->Close();
      return h;
   }

   TH1D* fill_pp(const char* pattern, TH1D* h, const char* tag)
   {
      TChain* c = new TChain("towerntup");
      const int nadded = c->Add(pattern);
      if (nadded == 0 || c->GetEntries() == 0) {
         std::cerr << "[" << tag << "] no entries from pattern: " << pattern << " (added " << nadded << " files)" << std::endl;
         return h;
      }

      Float_t vz;
      Short_t nJets;                       // pp upstream stores nJets/S
      Float_t jet_pt[kMaxJets];            // stored as Float16_t (/f); reads back as float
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
      return h;
   }
}  // namespace

void compare_jet_pt_uncalib_run51093()
{
   gStyle->SetOptStat(0);
   gStyle->SetEndErrorSize(0);

   TH1D* hMain    = new TH1D("h_jet_pt_main",      ";p_{T}^{jet,raw} [GeV];Raw counts", kNbin, kXmin, kXmax);
   TH1D* hPpOld   = new TH1D("h_jet_pt_pp_old",    ";p_{T}^{jet,raw} [GeV];Raw counts", kNbin, kXmin, kXmax);
   TH1D* hPpNew   = new TH1D("h_jet_pt_pp_new",    ";p_{T}^{jet,raw} [GeV];Raw counts", kNbin, kXmin, kXmax);
   TH1D* hPpNewV2 = new TH1D("h_jet_pt_pp_new_v2", ";p_{T}^{jet,raw} [GeV];Raw counts", kNbin, kXmin, kXmax);
   hMain->Sumw2();  hPpOld->Sumw2();  hPpNew->Sumw2();  hPpNewV2->Sumw2();
   hMain->SetDirectory(nullptr); hPpOld->SetDirectory(nullptr); hPpNew->SetDirectory(nullptr); hPpNewV2->SetDirectory(nullptr);

   fill_main(hMain);
   fill_pp(kPpOldPattern,   hPpOld,   "pp-old");
   fill_pp(kPpNewPattern,   hPpNew,   "pp-new");
   fill_pp(kPpNewV2Pattern, hPpNewV2, "pp-new-v2");

   hMain   ->SetMarkerColor(kRed + 1);   hMain   ->SetLineColor(kRed + 1);   hMain   ->SetLineWidth(2); hMain   ->SetMarkerStyle(kFullSquare); hMain   ->SetMarkerSize(1.0);
   hPpOld  ->SetMarkerColor(kBlack);     hPpOld  ->SetLineColor(kBlack);     hPpOld  ->SetLineWidth(2); hPpOld  ->SetMarkerStyle(kFullCircle); hPpOld  ->SetMarkerSize(1.0);
   hPpNew  ->SetMarkerColor(kBlue + 1);  hPpNew  ->SetLineColor(kBlue + 1);  hPpNew  ->SetLineWidth(2); hPpNew  ->SetMarkerStyle(kFullCircle); hPpNew  ->SetMarkerSize(1.0);
   hPpNewV2->SetMarkerColor(kGreen + 2); hPpNewV2->SetLineColor(kGreen + 2); hPpNewV2->SetLineWidth(2); hPpNewV2->SetMarkerStyle(kFullCircle); hPpNewV2->SetMarkerSize(1.0);

   TH1D* hRatioOld   = static_cast<TH1D*>(hPpOld  ->Clone("h_ratio_old_over_main"));
   TH1D* hRatioNew   = static_cast<TH1D*>(hPpNew  ->Clone("h_ratio_new_over_main"));
   TH1D* hRatioNewV2 = static_cast<TH1D*>(hPpNewV2->Clone("h_ratio_new_v2_over_main"));
   hRatioOld->SetDirectory(nullptr);  hRatioNew->SetDirectory(nullptr);  hRatioNewV2->SetDirectory(nullptr);
   hRatioOld->Divide(hMain);          hRatioNew->Divide(hMain);          hRatioNewV2->Divide(hMain);

   TCanvas* c = new TCanvas("c_jet_pt_uncalib_run51093", "", 700, 800);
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
   const double ymax = std::max({hMain->GetMaximum(), hPpOld->GetMaximum(), hPpNew->GetMaximum(), hPpNewV2->GetMaximum()}) * 1e+02;
   const double ymin = 0.5;
   hMain->SetMinimum(ymin);
   hMain->SetMaximum(ymax);
   hMain->Draw("PE");
   hPpOld->Draw("PE same");
   hPpNew->Draw("PE same");
   hPpNewV2->Draw("PE same");

   TLegend* leg = new TLegend(0.30, 0.62, 0.62, 0.88);
   SetLegendStyle(leg);
   leg->SetTextSize(0.030);
   leg->AddEntry(hMain,    Form("main (run 51093, hanpuj), N=%.3g",          hMain   ->GetEntries()), "pel");
   leg->AddEntry(hPpOld,   Form("pp Ana521 (dijet on sub), N=%.3g",          hPpOld  ->GetEntries()), "pel");
   leg->AddEntry(hPpNew,   Form("pp Test_Ana521 (dijet on unsub), N=%.3g",   hPpNew  ->GetEntries()), "pel");
   leg->AddEntry(hPpNewV2, Form("pp Test2_Ana521, N=%.3g",                   hPpNewV2->GetEntries()), "pel");
   leg->Draw();

   const double xpos = 0.66, ypos = 0.88, ydiff = 0.058;
   drawText("#bf{#it{sPHENIX}} Internal",       xpos, ypos,             1, 22);
   drawText("p+p #sqrt{s} = 200 GeV, run 51093", xpos, ypos -     ydiff, 1, 21);
   drawText("anti-k_{t} R=0.4, unsub raw p_{T}", xpos, ypos - 2 * ydiff, 1, 18);
   drawText("|#eta^{jet}| < 0.7",                xpos, ypos - 3 * ydiff, 1, 18);
   drawText("|v_{z}| < 60 cm",                   xpos, ypos - 4 * ydiff, 1, 18);

   pBot->cd();
   hRatioOld  ->SetMarkerColor(kBlack);     hRatioOld  ->SetLineColor(kBlack);     hRatioOld  ->SetMarkerStyle(kFullCircle); hRatioOld  ->SetMarkerSize(1.0); hRatioOld  ->SetLineWidth(2);
   hRatioNew  ->SetMarkerColor(kBlue + 1);  hRatioNew  ->SetLineColor(kBlue + 1);  hRatioNew  ->SetMarkerStyle(kFullCircle); hRatioNew  ->SetMarkerSize(1.0); hRatioNew  ->SetLineWidth(2);
   hRatioNewV2->SetMarkerColor(kGreen + 2); hRatioNewV2->SetLineColor(kGreen + 2); hRatioNewV2->SetMarkerStyle(kFullCircle); hRatioNewV2->SetMarkerSize(1.0); hRatioNewV2->SetLineWidth(2);
   hRatioOld->SetTitle("");
   hRatioOld->GetXaxis()->SetRangeUser(kXmin, kXmax);
   hRatioOld->GetXaxis()->SetTitle("p_{T}^{jet,raw} [GeV]");
   hRatioOld->GetXaxis()->CenterTitle();
   hRatioOld->GetXaxis()->SetTitleSize(0.115);
   hRatioOld->GetXaxis()->SetTitleOffset(1.10);
   hRatioOld->GetXaxis()->SetLabelSize(0.095);
   hRatioOld->GetYaxis()->SetTitle("pp / main");
   hRatioOld->GetYaxis()->CenterTitle();
   hRatioOld->GetYaxis()->SetTitleSize(0.115);
   hRatioOld->GetYaxis()->SetTitleOffset(0.55);
   hRatioOld->GetYaxis()->SetLabelSize(0.090);
   hRatioOld->GetYaxis()->SetNdivisions(505);
   const double rmax = std::max({hRatioOld->GetMaximum(), hRatioNew->GetMaximum(), hRatioNewV2->GetMaximum()}) * 1.3;
   hRatioOld->GetYaxis()->SetRangeUser(0.0, (rmax > 0 ? rmax : 2.0));
   hRatioOld->Draw("PE");
   hRatioNew->Draw("PE same");
   hRatioNewV2->Draw("PE same");

   c->SaveAs("c_jet_pt_uncalib_run51093.pdf");

   TFile* fout = TFile::Open("jet_pt_uncalib_run51093.root", "RECREATE");
   if (fout && !fout->IsZombie()) {
      hMain->Write();
      hPpOld->Write();
      hPpNew->Write();
      hPpNewV2->Write();
      hRatioOld->Write();
      hRatioNew->Write();
      hRatioNewV2->Write();
      c->Write();
      fout->Close();
   }

   std::cout << "\n  bin   pT_lo  pT_hi       main        pp-old      pp-new   old/main  new/main" << std::endl;
   for (int b = 1; b <= hMain->GetNbinsX(); ++b) {
      const double yM = hMain ->GetBinContent(b);
      const double yO = hPpOld->GetBinContent(b);
      const double yN = hPpNew->GetBinContent(b);
      std::cout << "  " << b
                << "    " << hMain->GetBinLowEdge(b)
                << "    " << hMain->GetBinLowEdge(b + 1)
                << "    " << yM
                << "    " << yO
                << "    " << yN
                << "    " << ((yM > 0) ? yO / yM : 0.0)
                << "    " << ((yM > 0) ? yN / yM : 0.0)
                << std::endl;
   }
}
