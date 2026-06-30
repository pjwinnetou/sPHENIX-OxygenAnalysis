// Check matching efficiency vs reco pT when truth eta cut is removed.
// Fills h_reco_total and h_reco_matched (no truth |eta| cut) in fine 1-GeV bins,
// then draws efficiency = matched / total.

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
#include "../Headers/truth_sumet_weight.h"

static const int kMaxJets = 10000;

namespace {

const float kMatchDR   = 0.3f;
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

  // ── Load vz + MBD ratio histograms (nominal: dijet0, no emfrac cut) ──────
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

  // ── branch setup ─────────────────────────────────────────────────────────
  tree->SetBranchStatus("*", 0);
  for (const char* b : {"vz","mbd_charge_sum","mbd_nhits_south","mbd_nhits_north",
                         "weight","totaltruth_et","nJetsReco","jet_reco_e","jet_reco_pt_calib",
                         "jet_reco_eta","jet_reco_phi",
                         "nJetsTruth","jet_truth_pt","jet_truth_eta","jet_truth_phi"})
    tree->SetBranchStatus(b, 1);

  float    vz_val  = 0.f;    tree->SetBranchAddress("vz",               &vz_val);
  float    mbd_charge = 0.f; tree->SetBranchAddress("mbd_charge_sum",   &mbd_charge);
  short    nhits_s = 0, nhits_n = 0;
  tree->SetBranchAddress("mbd_nhits_south", &nhits_s);
  tree->SetBranchAddress("mbd_nhits_north", &nhits_n);
  double   weight_val = 0.;  tree->SetBranchAddress("weight",           &weight_val);
  float    totaltruth_et = 0.f; tree->SetBranchAddress("totaltruth_et", &totaltruth_et);
  int      nJetsReco  = 0;   tree->SetBranchAddress("nJetsReco",        &nJetsReco);
  float    jet_reco_e[kMaxJets]        = {};
  float    jet_reco_pt_calib[kMaxJets] = {};
  float    jet_reco_eta[kMaxJets]      = {};
  float    jet_reco_phi[kMaxJets]      = {};
  tree->SetBranchAddress("jet_reco_e",        jet_reco_e);
  tree->SetBranchAddress("jet_reco_pt_calib", jet_reco_pt_calib);
  tree->SetBranchAddress("jet_reco_eta",      jet_reco_eta);
  tree->SetBranchAddress("jet_reco_phi",      jet_reco_phi);
  int      nJetsTruth = 0;   tree->SetBranchAddress("nJetsTruth",       &nJetsTruth);
  float    jet_truth_pt[kMaxJets]  = {};
  float    jet_truth_eta[kMaxJets] = {};
  float    jet_truth_phi[kMaxJets] = {};
  tree->SetBranchAddress("jet_truth_pt",  jet_truth_pt);
  tree->SetBranchAddress("jet_truth_eta", jet_truth_eta);
  tree->SetBranchAddress("jet_truth_phi", jet_truth_phi);

  // ── histograms ────────────────────────────────────────────────────────────
  TH1D* h_total   = new TH1D("h_total",   ";p_{T}^{reco,calib} [GeV];Counts", kNFineBins, kFineLo, kFineHi);
  TH1D* h_matched = new TH1D("h_matched", ";p_{T}^{reco,calib} [GeV];Counts", kNFineBins, kFineLo, kFineHi);
  h_total->Sumw2();
  h_matched->Sumw2();
  h_total->SetDirectory(nullptr);
  h_matched->SetDirectory(nullptr);

  const Long64_t nEntries = tree->GetEntries();
  std::cout << "Processing " << nEntries << " events..." << std::endl;

  for (Long64_t iev = 0; iev < nEntries; ++iev) {
    tree->GetEntry(iev);

    if (!PassAnalysisEventCut(vz_val, nhits_s, nhits_n, mbd_charge)) continue;
    // Weight #1: calo-ET truth-smear. Then vz and MBD data/MC ratios.
    const double w_calo = GetTruthSumETSmearWeight(static_cast<double>(totaltruth_et));
    const double w_vz   = lookup_weight(h_vz_ratio, vz_val);
    const double w_mbd  = lookup_weight(h_mbd_ratio, mbd_charge * GetMbdChargeSumScaleMC());
    const double w = weight_val * w_calo * w_vz * w_mbd;
    if (w <= 0.0) continue;

    // reco jets passing standard cuts
    std::vector<int> reco_ok;
    reco_ok.reserve(nJetsReco);
    for (int ir = 0; ir < nJetsReco; ++ir) {
      if (jet_reco_e[ir] < 0) continue;
      if (std::abs(jet_reco_eta[ir]) >= jet_eta_cut) continue;
      if (jet_reco_pt_calib[ir] < kFineLo) continue;
      if (jet_reco_pt_calib[ir] >= kFineHi) continue;
      reco_ok.push_back(ir);
    }

    // truth jets — NO eta cut, only pT range
    std::vector<int> truth_ok;
    truth_ok.reserve(nJetsTruth);
    for (int it = 0; it < nJetsTruth; ++it) {
      if (jet_truth_pt[it] < kTruthPtLo) continue;
      if (jet_truth_pt[it] >= kTruthPtHi) continue;
      truth_ok.push_back(it);
    }

    // greedy dR matching
    std::vector<MatchPair> pairs;
    pairs.reserve(reco_ok.size() * truth_ok.size());
    for (int ir : reco_ok) {
      for (int it : truth_ok) {
        double dphi = jet_reco_phi[ir] - jet_truth_phi[it];
        while (dphi >  M_PI) dphi -= 2.0 * M_PI;
        while (dphi < -M_PI) dphi += 2.0 * M_PI;
        const double deta = jet_reco_eta[ir] - jet_truth_eta[it];
        const float  dr   = static_cast<float>(std::sqrt(dphi*dphi + deta*deta));
        if (dr < kMatchDR) pairs.push_back({ir, it, dr});
      }
    }
    std::sort(pairs.begin(), pairs.end(), [](const MatchPair& a, const MatchPair& b){ return a.dr < b.dr; });

    std::vector<bool> reco_used(nJetsReco, false);
    std::vector<bool> truth_used(nJetsTruth, false);
    std::vector<bool> reco_matched(nJetsReco, false);
    for (const MatchPair& p : pairs) {
      if (reco_used[p.ireco] || truth_used[p.itruth]) continue;
      reco_used[p.ireco]   = true;
      truth_used[p.itruth] = true;
      reco_matched[p.ireco] = true;
    }

    for (int ir : reco_ok) {
      h_total->Fill(jet_reco_pt_calib[ir], w);
      if (reco_matched[ir]) h_matched->Fill(jet_reco_pt_calib[ir], w);
    }
  }

  fmc->Close();

  // ── efficiency ────────────────────────────────────────────────────────────
  TH1D* h_eff = static_cast<TH1D*>(h_matched->Clone("h_eff"));
  h_eff->SetTitle(";p_{T}^{reco,calib} [GeV];Matching efficiency (no truth #eta cut)");
  h_eff->Divide(h_total);

  // ── draw ─────────────────────────────────────────────────────────────────
  TCanvas* c = new TCanvas("c_truth_match_eff", "", 800, 650);
  c->SetTopMargin(0.08);
  c->SetBottomMargin(0.13);
  c->SetLeftMargin(0.14);
  c->SetRightMargin(0.05);
  c->SetTicks(1, 1);

  h_eff->SetLineColor(kBlue + 1);
  h_eff->SetMarkerColor(kBlue + 1);
  h_eff->SetMarkerStyle(20);
  h_eff->SetMarkerSize(0.9);
  h_eff->SetLineWidth(2);
  h_eff->GetYaxis()->SetRangeUser(0.0, 1.05);
  h_eff->GetXaxis()->SetTitleSize(0.05);
  h_eff->GetYaxis()->SetTitleSize(0.05);
  h_eff->GetXaxis()->CenterTitle();
  h_eff->GetYaxis()->CenterTitle();
  h_eff->GetYaxis()->SetTitleOffset(1.3);
  h_eff->Draw("E");

  double xpos = 0.55, ypos = 0.40, ydiff = 0.06;
  drawText("#bf{#it{sPHENIX}} Internal",         xpos, ypos,           1, 22);
  drawText("O+O #sqrt{#it{s}_{NN}} = 200 GeV",   xpos, ypos - ydiff,   1, 20);
  drawText("Pythia8 + Hijing (all cent.)",         xpos, ypos - 2*ydiff, 1, 18);
  drawText("No truth |#eta| cut, dR < 0.3",        xpos, ypos - 3*ydiff, 1, 18);

  gSystem->mkdir("plots_truth_match", true);
  c->SaveAs("plots_truth_match/c_truth_match_eff_noetacut.pdf");

  // save histograms
  TFile* fout = TFile::Open("truth_match_eff_noetacut.root", "RECREATE");
  h_total->Write();
  h_matched->Write();
  h_eff->Write();
  fout->Close();

  std::cout << "Done. Output: plots_truth_match/c_truth_match_eff_noetacut.pdf" << std::endl;
}
