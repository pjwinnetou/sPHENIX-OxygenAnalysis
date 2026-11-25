
#include <algorithm>
#include <cmath>
#include <iostream>
#include <vector>

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TTree.h"

#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "../Headers/analysiscuts.h"
#include "../Headers/basicplotutils.h"
#include "../Headers/jettreesetup.h"
#include "../Headers/truth_sumet_weight.h"

static const int kMaxJets = kMaxJetTreeBranch;

namespace {

const float kMatchDR   = 0.3;
const double kTruthPtLo = 11.0;
const double kTruthPtHi = 81.0;

struct MatchPair { int ireco, itruth; float dr; };

const int    kNFineBins = 51;   // 19–70 GeV, 1 GeV each
const double kFineLo    = 19.0;
const double kFineHi    = 70.0;

} // namespace

void check_truth_match_efficiency()
{
  TFile* fmc = TFile::Open("../TTrees/MC/outree_skimjet_inclusive_merged.root", "READ");
  if (!fmc || fmc->IsZombie()) {
    std::cerr << "Cannot open MC file" << std::endl;
    return;
  }
  TTree* tree = static_cast<TTree*>(fmc->Get("tree"));
  if (!tree) { std::cerr << "No tree" << std::endl; return; }

  TH1D* h_vz_ratio  = nullptr;
  TH1D* h_mbd_ratio = nullptr;
  {
    TFile* fvz = TFile::Open("../Corrections/weightoutput/out_weights_datamc_vzweight_dijet0.root", "READ");
    if (fvz && !fvz->IsZombie()) {
      if (TH1D* tmp = dynamic_cast<TH1D*>(fvz->Get("h_vz_ratio"))) {
        h_vz_ratio = static_cast<TH1D*>(tmp->Clone("h_vz_ratio_local"));
        h_vz_ratio->SetDirectory(nullptr);
      }
      fvz->Close();
    }
    if (!h_vz_ratio) std::cerr << "WARNING: no vz weight loaded; vz weight = 1" << std::endl;

    TFile* fmbd = TFile::Open("../Corrections/plots_jet_centrality/ratio_mbd_charge_sum.root", "READ");
    if (fmbd && !fmbd->IsZombie()) {
      if (TH1D* tmp = dynamic_cast<TH1D*>(fmbd->Get("h_ratio_mbd_charge_sum"))) {
        h_mbd_ratio = static_cast<TH1D*>(tmp->Clone("h_mbd_ratio_local"));
        h_mbd_ratio->SetDirectory(nullptr);
      }
      fmbd->Close();
    }
    if (!h_mbd_ratio) std::cerr << "WARNING: no MBD weight loaded; MBD weight = 1" << std::endl;
  }
  auto lookup_weight = [](TH1D* h, double x) -> double {
    if (!h) return 1.;
    const double w = h->GetBinContent(h->FindBin(x));
    return (w > 0.) ? w : 1.;
  };

  // branch setup — use jettreesetup for MC (multi-R)
  tree->SetBranchStatus("*", 0);
  for (const char* b : {"vz","mbd_charge_sum","mbd_nhits_south","mbd_nhits_north",
                         "weight","totaltruth_et"})
    tree->SetBranchStatus(b, 1);
  for (int r = 0; r < kNR; ++r) {
    const char* rs = kJetRSuffix[r];
    tree->SetBranchStatus(Form("nJetsReco_%s", rs), 1);
    tree->SetBranchStatus(Form("jet_reco_%s_e", rs), 1);
    tree->SetBranchStatus(Form("jet_reco_%s_pt_calib", rs), 1);
    tree->SetBranchStatus(Form("jet_reco_%s_eta", rs), 1);
    tree->SetBranchStatus(Form("jet_reco_%s_phi", rs), 1);
    tree->SetBranchStatus(Form("nJetsTruth_%s", rs), 1);
    tree->SetBranchStatus(Form("jet_truth_%s_pt", rs), 1);
    tree->SetBranchStatus(Form("jet_truth_%s_eta", rs), 1);
    tree->SetBranchStatus(Form("jet_truth_%s_phi", rs), 1);
  }

  tree->SetBranchAddress("vz",              &vz);
  tree->SetBranchAddress("mbd_charge_sum",  &mbd_charge_sum);
  tree->SetBranchAddress("mbd_nhits_south", &mbd_nhits_south);
  tree->SetBranchAddress("mbd_nhits_north", &mbd_nhits_north);
  tree->SetBranchAddress("weight",          &weight);
  tree->SetBranchAddress("totaltruth_et",   &totaltruth_et);
  for (int r = 0; r < kNR; ++r) {
    const char* rs = kJetRSuffix[r];
    tree->SetBranchAddress(Form("nJetsReco_%s", rs),         &nJetsReco[r]);
    tree->SetBranchAddress(Form("jet_reco_%s_e", rs),         jet_reco_e[r]);
    tree->SetBranchAddress(Form("jet_reco_%s_pt_calib", rs),  jet_reco_pt_calib[r]);
    tree->SetBranchAddress(Form("jet_reco_%s_eta", rs),       jet_reco_eta[r]);
    tree->SetBranchAddress(Form("jet_reco_%s_phi", rs),       jet_reco_phi[r]);
    tree->SetBranchAddress(Form("nJetsTruth_%s", rs),        &nJetsTruth[r]);
    tree->SetBranchAddress(Form("jet_truth_%s_pt", rs),       jet_truth_pt[r]);
    tree->SetBranchAddress(Form("jet_truth_%s_eta", rs),      jet_truth_eta[r]);
    tree->SetBranchAddress(Form("jet_truth_%s_phi", rs),      jet_truth_phi[r]);
  }

  // histograms (per-R)
  TH1D* h_total  [kNR];
  TH1D* h_matched[kNR];
  for (int r = 0; r < kNR; ++r) {
    const char* rs = kJetRSuffix[r];
    h_total[r]   = new TH1D(Form("h_total_%s", rs),   ";p_{T}^{reco,calib} [GeV];Counts", kNFineBins, kFineLo, kFineHi);
    h_matched[r] = new TH1D(Form("h_matched_%s", rs), ";p_{T}^{reco,calib} [GeV];Counts", kNFineBins, kFineLo, kFineHi);
    h_total[r]->Sumw2();
    h_matched[r]->Sumw2();
    h_total[r]->SetDirectory(nullptr);
    h_matched[r]->SetDirectory(nullptr);
  }

  const Long64_t nEntries = tree->GetEntries();
  std::cout << "Processing " << nEntries << " events..." << std::endl;

  for (Long64_t iev = 0; iev < nEntries; ++iev) {
    tree->GetEntry(iev);

    if (!PassAnalysisEventCut(vz, mbd_nhits_south, mbd_nhits_north, mbd_charge_sum)) continue;
    const double w_calo = GetTruthSumETSmearWeight(static_cast<double>(totaltruth_et));
    const double w_vz   = lookup_weight(h_vz_ratio, vz);
    const double w_mbd  = lookup_weight(h_mbd_ratio, mbd_charge_sum * GetMbdChargeSumScaleMC());
    const double w = weight * w_calo * w_vz * w_mbd;
    if (w <= 0.0) continue;

    for (int r = 0; r < kNR; ++r) {
      // reco jets passing standard cuts
      std::vector<int> reco_ok;
      reco_ok.reserve(nJetsReco[r]);
      for (int ir = 0; ir < nJetsReco[r]; ++ir) {
        if (jet_reco_e[r][ir] < 0) continue;
        if (std::abs(jet_reco_eta[r][ir]) >= jet_eta_cut_r[r]) continue;
        if (jet_reco_pt_calib[r][ir] < kFineLo) continue;
        if (jet_reco_pt_calib[r][ir] >= kFineHi) continue;
        reco_ok.push_back(ir);
      }

      // truth jets — NO eta cut, only pT range
      std::vector<int> truth_ok;
      truth_ok.reserve(nJetsTruth[r]);
      for (int it = 0; it < nJetsTruth[r]; ++it) {
        if (jet_truth_pt[r][it] < kTruthPtLo) continue;
        if (jet_truth_pt[r][it] >= kTruthPtHi) continue;
        truth_ok.push_back(it);
      }

      // greedy dR matching
      std::vector<MatchPair> pairs;
      pairs.reserve(reco_ok.size() * truth_ok.size());
      for (int ir : reco_ok) {
        for (int it : truth_ok) {
          double dphi = jet_reco_phi[r][ir] - jet_truth_phi[r][it];
          while (dphi >  M_PI) dphi -= 2.0 * M_PI;
          while (dphi < -M_PI) dphi += 2.0 * M_PI;
          const double deta = jet_reco_eta[r][ir] - jet_truth_eta[r][it];
          const float  dr   = static_cast<float>(std::sqrt(dphi*dphi + deta*deta));
          if (dr < kMatchDR) pairs.push_back({ir, it, dr});
        }
      }
      std::sort(pairs.begin(), pairs.end(), [](const MatchPair& a, const MatchPair& b){ return a.dr < b.dr; });

      std::vector<bool> reco_used(nJetsReco[r], false);
      std::vector<bool> truth_used(nJetsTruth[r], false);
      std::vector<bool> reco_matched(nJetsReco[r], false);
      for (const MatchPair& p : pairs) {
        if (reco_used[p.ireco] || truth_used[p.itruth]) continue;
        reco_used[p.ireco]   = true;
        truth_used[p.itruth] = true;
        reco_matched[p.ireco] = true;
      }

      for (int ir : reco_ok) {
        h_total[r]->Fill(jet_reco_pt_calib[r][ir], w);
        if (reco_matched[ir]) h_matched[r]->Fill(jet_reco_pt_calib[r][ir], w);
      }
    }
  }

  fmc->Close();

  // efficiency (per-R)
  TH1D* h_eff[kNR];
  for (int r = 0; r < kNR; ++r) {
    const char* rs = kJetRSuffix[r];
    h_eff[r] = static_cast<TH1D*>(h_matched[r]->Clone(Form("h_eff_%s", rs)));
    h_eff[r]->SetTitle(";p_{T}^{reco,calib} [GeV];Matching efficiency (no truth #eta cut)");
    h_eff[r]->Divide(h_total[r]);
  }

  // draw (one canvas per R)
  gSystem->mkdir("plots_truth_match", true);
  for (int r = 0; r < kNR; ++r) {
    const char* rs = kJetRSuffix[r];
    TCanvas* c = new TCanvas(Form("c_truth_match_eff_%s", rs), "", 800, 650);
    c->SetTopMargin(0.08);
    c->SetBottomMargin(0.13);
    c->SetLeftMargin(0.14);
    c->SetRightMargin(0.05);
    c->SetTicks(1, 1);

    h_eff[r]->SetLineColor(kBlue + 1);
    h_eff[r]->SetMarkerColor(kBlue + 1);
    h_eff[r]->SetMarkerStyle(20);
    h_eff[r]->SetMarkerSize(0.9);
    h_eff[r]->SetLineWidth(2);
    h_eff[r]->GetYaxis()->SetRangeUser(0.0, 1.05);
    h_eff[r]->GetXaxis()->SetTitleSize(0.05);
    h_eff[r]->GetYaxis()->SetTitleSize(0.05);
    h_eff[r]->GetXaxis()->CenterTitle();
    h_eff[r]->GetYaxis()->CenterTitle();
    h_eff[r]->GetYaxis()->SetTitleOffset(1.3);
    h_eff[r]->Draw("E");

    double xpos = 0.55, ypos = 0.40, ydiff = 0.06;
    drawText("#bf{#it{sPHENIX}} Internal",         xpos, ypos,           1, 22);
    drawText("O+O #sqrt{#it{s}_{NN}} = 200 GeV",   xpos, ypos - ydiff,   1, 20);
    drawText("Pythia8 + Hijing (all cent.)",         xpos, ypos - 2*ydiff, 1, 18);
    drawText("No truth |#eta| cut, dR < 0.3",        xpos, ypos - 3*ydiff, 1, 18);
    drawText(Form("R = %.1f", kJetR[r]),             xpos, ypos - 4*ydiff, 1, 18);

    c->SaveAs(Form("plots_truth_match/c_truth_match_eff_noetacut_%s.pdf", rs));
    delete c;
  }

  // save histograms
  TFile* fout = TFile::Open("truth_match_eff_noetacut.root", "RECREATE");
  for (int r = 0; r < kNR; ++r) {
    h_total[r]->Write();
    h_matched[r]->Write();
    h_eff[r]->Write();
  }
  fout->Close();

  std::cout << "Done. Output: plots_truth_match/c_truth_match_eff_noetacut_r0X.pdf" << std::endl;
}
