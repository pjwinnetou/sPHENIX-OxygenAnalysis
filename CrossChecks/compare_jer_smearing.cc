
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TLine.h"
#include "TPad.h"
#include "TRandom3.h"
#include "TTree.h"

#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "../Headers/analysiscuts.h"
#include "../Headers/basicplotutils.h"
#include "../Headers/jersmear.h"
#include "../Headers/jettreesetup.h"
#include "../Headers/truth_sumet_weight.h"

static const int kNBins = 51;
static const double kPtLo = 19.0;
static const double kPtHi = 70.0;

void compare_jer_smearing()
{
  TFile* fmc = TFile::Open("../TTrees/MC/outree_skimjet_inclusive_merged.root", "READ");
  if (!fmc || fmc->IsZombie()) { std::cerr << "Cannot open MC file\n"; return; }
  TTree* tree = static_cast<TTree*>(fmc->Get("tree"));
  if (!tree) { std::cerr << "No tree\n"; return; }

  TH1D* h_jer[kNR] = {nullptr};
  for (int r = 0; r < kNR; ++r) {
    h_jer[r] = load_jer_lookup_r(kJetRSuffix[r], "../JER/jer_lookup.root");
    if (!h_jer[r]) {
      std::cerr << "compare_jer_smearing: failed to load JER lookup for " << kJetRSuffix[r] << std::endl;
      return;
    }
  }

  // Load vz + MBD ratio histograms (nominal dijet0)
  TH1D* h_vz_ratio  = nullptr;
  TH1D* h_mbd_ratio = nullptr;
  {
    TFile* fvz = TFile::Open("../Corrections/weightoutput/out_weights_datamc_vzweight_dijet0.root", "READ");
    if (fvz && !fvz->IsZombie()) {
      if (TH1D* tmp = dynamic_cast<TH1D*>(fvz->Get("h_vz_ratio"))) {
        h_vz_ratio = static_cast<TH1D*>(tmp->Clone("h_vz_ratio_jersm"));
        h_vz_ratio->SetDirectory(nullptr);
      }
      fvz->Close();
    }
    if (!h_vz_ratio) std::cerr << "WARNING: no vz weight loaded; vz weight = 1\n";

    TFile* fmbd = TFile::Open("../Corrections/plots_jet_centrality/ratio_mbd_charge_sum.root", "READ");
    if (fmbd && !fmbd->IsZombie()) {
      if (TH1D* tmp = dynamic_cast<TH1D*>(fmbd->Get("h_ratio_cent"))) {   // centbin data/MC ratio
        h_mbd_ratio = static_cast<TH1D*>(tmp->Clone("h_mbd_ratio_jersm"));
        h_mbd_ratio->SetDirectory(nullptr);
      }
      fmbd->Close();
    }
    if (!h_mbd_ratio) std::cerr << "WARNING: no centbin weight loaded; centbin weight = 1\n";
  }
  auto lookup_weight = [](TH1D* h, double x) -> double {
    if (!h) return 1.;
    const double w = h->GetBinContent(h->FindBin(x));
    return (w > 0.) ? w : 1.;
  };

  TRandom3 rng(1234);

  // Set up multi-R MC branches
  jettreesetup(tree, true);

  const int nSel = nCentBins + 1;
  TH1D* h_raw [kNR][nSel];
  TH1D* h_res [kNR][nSel];   // residual scaling
  TH1D* h_gaus[kNR][nSel];   // direct Gaussian

  auto cent_tag = [](int ic) -> std::string {
    if (ic == 0) return "inclusive";
    return std::string("cent") + std::to_string(ic - 1);
  };

  for (int r = 0; r < kNR; ++r) {
    const char* rs = kJetRSuffix[r];
    for (int ic = 0; ic < nSel; ++ic) {
      std::string t = cent_tag(ic);
      h_raw [r][ic] = new TH1D(Form("h_raw_%s_%s",  t.c_str(), rs), "", kNBins, kPtLo, kPtHi);
      h_res [r][ic] = new TH1D(Form("h_res_%s_%s",  t.c_str(), rs), "", kNBins, kPtLo, kPtHi);
      h_gaus[r][ic] = new TH1D(Form("h_gaus_%s_%s", t.c_str(), rs), "", kNBins, kPtLo, kPtHi);
      h_raw [r][ic]->Sumw2(); h_res[r][ic]->Sumw2(); h_gaus[r][ic]->Sumw2();
      h_raw [r][ic]->SetDirectory(nullptr);
      h_res [r][ic]->SetDirectory(nullptr);
      h_gaus[r][ic]->SetDirectory(nullptr);
    }
  }

  // Per-event per-R smeared pT buffers (reused per R)
  float pt_res_buf [kMaxJetTreeBranch] = {0.};
  float pt_gaus_buf[kMaxJetTreeBranch] = {0.};

  const Long64_t nentries = tree->GetEntries();
  for (Long64_t iev = 0; iev < nentries; ++iev) {
    tree->GetEntry(iev);
    if (iev % 100000 == 0) {
      std::cout << "compare_jer_smearing: " << iev << " / " << nentries
                << " (" << Form("%.1f", 100.0 * iev / nentries) << "%)" << std::endl;
    }
    if (!PassAnalysisEventCut(vz, mbd_nhits_south, mbd_nhits_north, mbd_charge_sum)) continue;
    const double w_calo = GetTruthSumETSmearWeight(static_cast<double>(totaltruth_et));
    const double w_vz   = lookup_weight(h_vz_ratio,  vz);
    const double w_mbd  = lookup_weight(h_mbd_ratio, centbin + 0.5);
    const double w = weight * w_calo * w_vz * w_mbd;
    if (w <= 0.0) continue;

    const int icent_mc = FindCentBinMC(centbin);

    for (int r = 0; r < kNR; ++r) {
      jer_smear_event(nJetsReco[r], jet_reco_pt_calib[r], jet_reco_eta[r], jet_reco_phi[r],
                      nJetsTruth[r], jet_truth_pt[r], jet_truth_eta[r], jet_truth_phi[r],
                      h_jer[r], pt_res_buf);

      for (int ir = 0; ir < nJetsReco[r]; ++ir)
        pt_gaus_buf[ir] = jet_reco_pt_calib[r][ir] * (1.0 + rng.Gaus(0.0, jer_smear_frac(jet_reco_pt_calib[r][ir], 0)));

      for (int ir = 0; ir < nJetsReco[r]; ++ir) {
        const double pt0 = jet_reco_pt_calib[r][ir];
        const double pr  = pt_res_buf [ir];
        const double pg  = pt_gaus_buf[ir];

        // inclusive
        h_raw [r][0]->Fill(pt0, w);
        h_res [r][0]->Fill(pr,  w);
        h_gaus[r][0]->Fill(pg,  w);

        // per centrality
        if (icent_mc >= 0) {
          h_raw [r][icent_mc + 1]->Fill(pt0, w);
          h_res [r][icent_mc + 1]->Fill(pr,  w);
          h_gaus[r][icent_mc + 1]->Fill(pg,  w);
        }
      }
    }
  }
  fmc->Close();

  // save root file
  TFile* fout = TFile::Open("jer_smear_comparison.root", "RECREATE");
  for (int r = 0; r < kNR; ++r) {
    for (int ic = 0; ic < nSel; ++ic) {
      h_raw [r][ic]->Write();
      h_res [r][ic]->Write();
      h_gaus[r][ic]->Write();
    }
  }
  fout->Close();

  // draw
  gStyle->SetOptStat(0);
  gSystem->mkdir("plots_jer_smear", kTRUE);

  const char* sel_label[nSel] = {"Inclusive","0-20%","20-40%","40-60%","60-80%"};

  for (int r = 0; r < kNR; ++r) {
    const char* rs = kJetRSuffix[r];
    const float r_val = kJetR[r];
    for (int ic = 0; ic < nSel; ++ic) {
      TH1D* hr  = h_raw [r][ic];
      TH1D* hre = h_res [r][ic];
      TH1D* hg  = h_gaus[r][ic];

      // ratio hists
      TH1D* rat_res  = static_cast<TH1D*>(hre->Clone(Form("rat_res_%d_%s",  ic, rs)));
      TH1D* rat_gaus = static_cast<TH1D*>(hg ->Clone(Form("rat_gaus_%d_%s", ic, rs)));
      rat_res ->SetDirectory(nullptr);
      rat_gaus->SetDirectory(nullptr);
      rat_res ->Divide(hr);
      rat_gaus->Divide(hr);

      TCanvas* c = new TCanvas(Form("c_jer_%d_%s", ic, rs), "", 800, 900);
      TPad* pad1 = new TPad("pad1","",0,0.35,1,1);
      TPad* pad2 = new TPad("pad2","",0,0,1,0.35);
      pad1->SetTopMargin(0.08); pad1->SetBottomMargin(0.0);
      pad1->SetLeftMargin(0.14); pad1->SetRightMargin(0.04);
      pad1->SetTicks(1,1); pad1->SetLogy();
      pad2->SetTopMargin(0.0);  pad2->SetBottomMargin(0.30);
      pad2->SetLeftMargin(0.14); pad2->SetRightMargin(0.04);
      pad2->SetTicks(1,1); pad2->SetGridy();
      c->cd(); pad1->Draw(); pad2->Draw();

      pad1->cd();
      hr->SetLineColor(kBlack);  hr->SetMarkerColor(kBlack);  hr->SetMarkerStyle(20); hr->SetLineWidth(2);
      hre->SetLineColor(kRed+1); hre->SetMarkerColor(kRed+1); hre->SetMarkerStyle(21); hre->SetLineWidth(2);
      hg->SetLineColor(kBlue+1); hg->SetMarkerColor(kBlue+1); hg->SetMarkerStyle(22); hg->SetLineWidth(2);

      hr->GetYaxis()->SetTitle("Weighted counts / GeV");
      hr->GetYaxis()->SetTitleSize(0.05);
      hr->GetYaxis()->SetTitleOffset(1.3);
      hr->GetYaxis()->SetLabelSize(0.04);
      hr->GetXaxis()->SetLabelSize(0);
      hr->SetTitle(Form("JER smearing comparison - %s (R=%.1f)", sel_label[ic], r_val));
      hr->DrawCopy("e");
      hre->DrawCopy("e same");
      hg->DrawCopy("e same");

      TLegend* leg = new TLegend(0.55, 0.55, 0.92, 0.88);
      leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.040);
      leg->AddEntry(hr,  "No smearing",                 "pl");
      leg->AddEntry(hre, "Template f(p_{T}^{truth}), matched", "pl");
      leg->AddEntry(hg,  "Template f(p_{T}^{reco}), no match",  "pl");
      leg->Draw();

      pad2->cd();
      rat_res->SetLineColor(kRed+1);  rat_res->SetMarkerColor(kRed+1);  rat_res->SetMarkerStyle(21); rat_res->SetLineWidth(2);
      rat_gaus->SetLineColor(kBlue+1); rat_gaus->SetMarkerColor(kBlue+1); rat_gaus->SetMarkerStyle(22); rat_gaus->SetLineWidth(2);

      rat_res->GetYaxis()->SetTitle("Smeared / Unsmeared");
      rat_res->GetYaxis()->SetTitleSize(0.08);
      rat_res->GetYaxis()->SetTitleOffset(0.75);
      rat_res->GetYaxis()->SetLabelSize(0.07);
      rat_res->GetYaxis()->SetRangeUser(0.50, 3.00);
      rat_res->GetXaxis()->SetTitle("p_{T}^{reco,calib} [GeV]");
      rat_res->GetXaxis()->SetTitleSize(0.09);
      rat_res->GetXaxis()->SetTitleOffset(1.0);
      rat_res->GetXaxis()->SetLabelSize(0.07);
      rat_res->DrawCopy("e");
      rat_gaus->DrawCopy("e same");

      TLine* line = new TLine(kPtLo, 1.0, kPtHi, 1.0);
      line->SetLineStyle(2); line->SetLineWidth(1); line->Draw();

      c->SaveAs(Form("plots_jer_smear/c_jer_smear_%s_%s.pdf", cent_tag(ic).c_str(), rs));
      delete c;
      delete rat_res; delete rat_gaus;
    }
  }

  std::cout << "Done. Plots in CrossChecks/plots_jer_smear/\n";
}
