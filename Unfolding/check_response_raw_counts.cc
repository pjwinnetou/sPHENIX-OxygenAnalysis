// check_response_raw_counts.cc
// Reads the MC tree and fills UNWEIGHTED response matrices (one count per
// matched jet pair, regardless of event weight).  Reports any (reco, truth)
// bin with fewer than 10 raw entries for the response matrices that go into
// makeunfolding_baseline and makeunfolding (nominal).
//
// Usage (from the Unfolding/ directory):
//   root -l -b -q check_response_raw_counts.cc

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "TFile.h"
#include "TH2D.h"
#include "TTree.h"

#include "../Headers/analysiscuts.h"
#include "../Headers/jettreesetup.h"

const float kMatchDR   = 0.3;
const int   kNSel      = nCentBins + 1;
const int   kRawThresh = 10;

struct MatchPair {
  int   ireco  = -1;
  int   itruth = -1;
  float dr     = 999.;
};

namespace {
  std::string cent_suffix(int icent)
  {
    return (icent == 0) ? "" : Form("_cent%d", icent - 1);
  }
  const char* centrality_label(int icent)
  {
    return (icent == 0) ? "all" : Form("cent%d", icent - 1);
  }
}

void check_response_raw_counts()
{
  // ── raw-count response matrices (created BEFORE opening any file) ─────────
  // "full"          → all events        (baseline + nominal)
  // "half_response" → even events (i%2==0)
  // "half_test"     → odd  events (i%2==1)
  TH2D* h_raw_full[kNSel]          = {};
  TH2D* h_raw_half_response[kNSel] = {};
  TH2D* h_raw_half_test[kNSel]     = {};

  for (int ic = 0; ic < kNSel; ++ic) {
    const std::string s = cent_suffix(ic);
    h_raw_full[ic] = new TH2D(
      Form("h_raw_full%s", s.c_str()),
      ";p_{T}^{reco} [GeV];p_{T}^{truth} [GeV]",
      n_ptbinjet_jettrig_calib, ptbinjet_calib_jettrig,
      n_ptbinjet_truth,         ptbinjet_truth);
    h_raw_half_response[ic] = new TH2D(
      Form("h_raw_half_response%s", s.c_str()),
      ";p_{T}^{reco} [GeV];p_{T}^{truth} [GeV]",
      n_ptbinjet_jettrig_calib, ptbinjet_calib_jettrig,
      n_ptbinjet_truth,         ptbinjet_truth);
    h_raw_half_test[ic] = new TH2D(
      Form("h_raw_half_test%s", s.c_str()),
      ";p_{T}^{reco} [GeV];p_{T}^{truth} [GeV]",
      n_ptbinjet_jettrig_calib, ptbinjet_calib_jettrig,
      n_ptbinjet_truth,         ptbinjet_truth);
    // Detach from gDirectory so closing fmc doesn't delete them
    h_raw_full[ic]->SetDirectory(nullptr);
    h_raw_half_response[ic]->SetDirectory(nullptr);
    h_raw_half_test[ic]->SetDirectory(nullptr);
  }

  // ── MBD charge sum reweight ───────────────────────────────────────────────
  TH1D* h_mbd_ratio = nullptr;
  {
    TFile* fmbd = TFile::Open("../Corrections/plots_jet_centrality/ratio_mbd_charge_sum.root", "READ");
    if (fmbd && !fmbd->IsZombie()) {
      TH1D* htmp = static_cast<TH1D*>(fmbd->Get("h_ratio_mbd_charge_sum"));
      if (htmp) { h_mbd_ratio = static_cast<TH1D*>(htmp->Clone("h_mbd_ratio_rawcount")); h_mbd_ratio->SetDirectory(nullptr); }
      fmbd->Close();
    }
    if (!h_mbd_ratio) std::cerr << "WARNING: cannot load h_ratio_mbd_charge_sum; MBD weight = 1\n";
  }

  // ── open MC tree ─────────────────────────────────────────────────────────
  TFile* fmc = TFile::Open("../TTrees/MC/outree_skimjet_inclusive_merged.root", "READ");
  if (!fmc || fmc->IsZombie()) { std::cerr << "Cannot open MC file\n"; return; }
  TTree* tree = static_cast<TTree*>(fmc->Get("tree"));
  if (!tree)                   { std::cerr << "Cannot get tree\n";     return; }

  Float_t jet_reco_e[kMaxJetTreeBranch] = {};
  tree->SetBranchStatus("*", 0);
  for (const char* b : {"vz","mbd_charge_sum","mbd_nhits_south","mbd_nhits_north",
                         "totalcalo_et","weight",
                         "nJetsReco","jet_reco_e","jet_reco_pt_calib",
                         "jet_reco_eta","jet_reco_phi",
                         "nJetsTruth","jet_truth_pt","jet_truth_eta","jet_truth_phi"})
    tree->SetBranchStatus(b, 1);

  tree->SetBranchAddress("vz",               &vz);
  tree->SetBranchAddress("mbd_charge_sum",   &mbd_charge_sum);
  tree->SetBranchAddress("mbd_nhits_south",  &mbd_nhits_south);
  tree->SetBranchAddress("mbd_nhits_north",  &mbd_nhits_north);
  tree->SetBranchAddress("totalcalo_et",     &totalcalo_et);
  tree->SetBranchAddress("weight",           &weight);
  tree->SetBranchAddress("nJetsReco",        &nJetsReco);
  tree->SetBranchAddress("jet_reco_e",        jet_reco_e);
  tree->SetBranchAddress("jet_reco_pt_calib", jet_reco_pt_calib);
  tree->SetBranchAddress("jet_reco_eta",      jet_reco_eta);
  tree->SetBranchAddress("jet_reco_phi",      jet_reco_phi);
  tree->SetBranchAddress("nJetsTruth",       &nJetsTruth);
  tree->SetBranchAddress("jet_truth_pt",      jet_truth_pt);
  tree->SetBranchAddress("jet_truth_eta",     jet_truth_eta);
  tree->SetBranchAddress("jet_truth_phi",     jet_truth_phi);

  // ── event loop ───────────────────────────────────────────────────────────
  const Long64_t nentries = tree->GetEntries();
  for (Long64_t i = 0; i < nentries; ++i) {
    tree->GetEntry(i);
    if (i % 1000000 == 0)
      std::cout << "  " << i << " / " << nentries << "\n";

    if (!PassAnalysisEventCut(vz,mbd_nhits_south,mbd_nhits_north,mbd_charge_sum)) continue;

    // Skip events with zero/negative weight (same guard as makeunfolding)
    const double w_mbd   = h_mbd_ratio ? h_mbd_ratio->GetBinContent(h_mbd_ratio->FindBin(mbd_charge_sum * GetMbdChargeSumScaleMC())) : 1.0;
    const double w_event = weight * (w_mbd > 0. ? w_mbd : 1.);
    if (w_event <= 0.0) continue;

    const int centbin = FindCentBinMC(mbd_charge_sum);
    std::vector<int> cats = {0};
    if (centbin >= 0) cats.push_back(centbin + 1);

    // Reco jets passing kinematic cuts
    std::vector<int> reco_ok;
    for (int ir = 0; ir < nJetsReco; ++ir) {
      if (jet_reco_e[ir] < 0)                                                      continue;
      if (std::abs(jet_reco_eta[ir]) >= jet_eta_cut)                               continue;
      if (jet_reco_pt_calib[ir] < ptbinjet_calib_jettrig[0])                      continue;
      if (jet_reco_pt_calib[ir] >= ptbinjet_calib_jettrig[n_ptbinjet_jettrig_calib]) continue;
      reco_ok.push_back(ir);
    }

    // Truth jets passing kinematic cuts
    std::vector<int> truth_ok;
    for (int it = 0; it < nJetsTruth; ++it) {
      if (std::abs(jet_truth_eta[it]) >= jet_eta_cut)               continue;
      if (jet_truth_pt[it] < ptbinjet_truth[0])                     continue;
      if (jet_truth_pt[it] >= ptbinjet_truth[n_ptbinjet_truth])     continue;
      truth_ok.push_back(it);
    }

    // Greedy closest-first matching
    std::vector<MatchPair> pairs;
    for (int ir : reco_ok) {
      for (int it : truth_ok) {
        double dphi = jet_reco_phi[ir] - jet_truth_phi[it];
        while (dphi >  M_PI) dphi -= 2.0 * M_PI;
        while (dphi < -M_PI) dphi += 2.0 * M_PI;
        const double deta = jet_reco_eta[ir] - jet_truth_eta[it];
        const double dr   = std::sqrt(dphi*dphi + deta*deta);
        if (dr >= kMatchDR) continue;
        pairs.push_back({ir, it, static_cast<float>(dr)});
      }
    }
    std::sort(pairs.begin(), pairs.end(),
              [](const MatchPair& a, const MatchPair& b){ return a.dr < b.dr; });

    std::vector<bool> reco_used(nJetsReco,   false);
    std::vector<bool> truth_used(nJetsTruth, false);
    const bool use_half_response = (i % 2 == 0);

    for (const MatchPair& p : pairs) {
      if (reco_used[p.ireco] || truth_used[p.itruth]) continue;
      reco_used[p.ireco]   = true;
      truth_used[p.itruth] = true;

      const double rpt = jet_reco_pt_calib[p.ireco];
      const double tpt = jet_truth_pt[p.itruth];

      for (int ic : cats) {
        h_raw_full[ic]->Fill(rpt, tpt);   // unweighted: raw count
        if (use_half_response)
          h_raw_half_response[ic]->Fill(rpt, tpt);
        else
          h_raw_half_test[ic]->Fill(rpt, tpt);
      }
    }
  }
  fmc->Close();

  // ── report bins with < kRawThresh raw entries ─────────────────────────────
  struct LowBin {
    std::string tag;
    int    ix, iy;
    double reco_lo, reco_hi, truth_lo, truth_hi;
    int    raw;
  };
  std::vector<LowBin> low_bins;

  auto check = [&](TH2D* h, const std::string& tag) {
    for (int ix = 1; ix <= h->GetNbinsX(); ++ix) {
      for (int iy = 1; iy <= h->GetNbinsY(); ++iy) {
        const int raw = static_cast<int>(h->GetBinContent(ix, iy));
        if (raw > 0 && raw < kRawThresh) {
          low_bins.push_back({tag, ix, iy,
            h->GetXaxis()->GetBinLowEdge(ix), h->GetXaxis()->GetBinUpEdge(ix),
            h->GetYaxis()->GetBinLowEdge(iy), h->GetYaxis()->GetBinUpEdge(iy),
            raw});
        }
      }
    }
  };

  for (int ic = 0; ic < kNSel; ++ic) {
    const std::string cl = centrality_label(ic);
    check(h_raw_full[ic],          "full_"          + cl);
    check(h_raw_half_response[ic], "half_response_" + cl);
    check(h_raw_half_test[ic],     "half_test_"     + cl);
  }

  // ── print summary of low-statistics bins ──────────────────────────────────
  std::cout << "\n========================================\n";
  std::cout << "Raw-count check: threshold = " << kRawThresh << " entries\n";
  std::cout << "========================================\n";

  if (low_bins.empty()) {
    std::cout << "All occupied response matrix bins have >= " << kRawThresh
              << " raw entries.\n";
  } else {
    std::cout << Form("%-30s  %5s  %5s  %8s  %8s  %8s  %8s  %5s\n",
                      "matrix", "ix", "iy",
                      "reco_lo","reco_hi","truth_lo","truth_hi","raw");
    std::cout << std::string(85, '-') << "\n";
    for (const auto& b : low_bins) {
      std::cout << Form("%-30s  %5d  %5d  %8.1f  %8.1f  %8.1f  %8.1f  %5d\n",
                        b.tag.c_str(), b.ix, b.iy,
                        b.reco_lo, b.reco_hi,
                        b.truth_lo, b.truth_hi,
                        b.raw);
    }
  }
  std::cout << "========================================\n\n";

  // ── print full raw-count tables ───────────────────────────────────────────
  for (int ic = 0; ic < kNSel; ++ic) {
    const std::string cl = centrality_label(ic);
    std::cout << "\n--- FULL response matrix raw counts [" << cl << "] ---\n";
    std::cout << Form("  %-12s", "truth\\reco");
    for (int ix = 1; ix <= h_raw_full[ic]->GetNbinsX(); ++ix)
      std::cout << Form("  [%4.0f,%4.0f)",
                        h_raw_full[ic]->GetXaxis()->GetBinLowEdge(ix),
                        h_raw_full[ic]->GetXaxis()->GetBinUpEdge(ix));
    std::cout << "\n";
    for (int iy = 1; iy <= h_raw_full[ic]->GetNbinsY(); ++iy) {
      std::cout << Form("  [%4.0f,%4.0f) ",
                        h_raw_full[ic]->GetYaxis()->GetBinLowEdge(iy),
                        h_raw_full[ic]->GetYaxis()->GetBinUpEdge(iy));
      for (int ix = 1; ix <= h_raw_full[ic]->GetNbinsX(); ++ix)
        std::cout << Form("  %10.0f", h_raw_full[ic]->GetBinContent(ix, iy));
      std::cout << "\n";
    }

    std::cout << "\n--- HALF_RESPONSE matrix raw counts [" << cl << "] ---\n";
    std::cout << Form("  %-12s", "truth\\reco");
    for (int ix = 1; ix <= h_raw_half_response[ic]->GetNbinsX(); ++ix)
      std::cout << Form("  [%4.0f,%4.0f)",
                        h_raw_half_response[ic]->GetXaxis()->GetBinLowEdge(ix),
                        h_raw_half_response[ic]->GetXaxis()->GetBinUpEdge(ix));
    std::cout << "\n";
    for (int iy = 1; iy <= h_raw_half_response[ic]->GetNbinsY(); ++iy) {
      std::cout << Form("  [%4.0f,%4.0f) ",
                        h_raw_half_response[ic]->GetYaxis()->GetBinLowEdge(iy),
                        h_raw_half_response[ic]->GetYaxis()->GetBinUpEdge(iy));
      for (int ix = 1; ix <= h_raw_half_response[ic]->GetNbinsX(); ++ix)
        std::cout << Form("  %10.0f", h_raw_half_response[ic]->GetBinContent(ix, iy));
      std::cout << "\n";
    }
  }
}
