// Numerators:
//   1) matched jets in events that pass the dijet selection
//   2) matched jets in the inclusive sample (no dijet selection)
// Denominator: ALL jets in acceptance (every event that passes basic cuts).
// Stored efficiencies:
//   h_efficiency_truth_dijet     = (matched truth, dijet)     / (all truth, inclusive)
//   h_efficiency_truth_inclusive = (matched truth, inclusive) / (all truth, inclusive)
//   h_efficiency_reco_dijet      = (matched reco, dijet)      / (all reco, inclusive)
//   h_efficiency_reco_inclusive  = (matched reco, inclusive)  / (all reco, inclusive)
// Weight: w_event = MC weight * vz data/MC * MBD data/MC.

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "TFile.h"
#include "TH1D.h"
#include "TTree.h"

#include "../Headers/analysiscuts.h"
#include "../Headers/basicplotutils.h"
#include "../Headers/caloetreweight.h"
#include "../Headers/jersmear.h"
#include "../Headers/jettreesetup.h"
#include "../Headers/truth_sumet_weight.h"

const float kMatchDR = 0.3;
const int kNSelections = nCentBins + 1;

struct MatchPair
{
  int ireco = -1;
  int itruth = -1;
  float dr = 999.F;
};

namespace
{
  std::string cent_suffix(const int icent)
  {
    return (icent == 0) ? "" : Form("_cent%d", icent - 1);
  }

  double get_hist_weight(TH1D* h, const double x)
  {
    if (!h) return 1.0;
    const int bin = h->FindBin(x);
    const double y = h->GetBinContent(bin);
    return (y > 0.0) ? y : 1.0;
  }

}

void comparison_dijet_eff(bool applyEmcalFracCut = false)
{
  const std::string emfrac_tag = applyEmcalFracCut ? "_emfraccut" : "";
  TFile* fweightvz = TFile::Open(Form("weightoutput/out_weights_datamc_vzweight_dijet1%s.root", emfrac_tag.c_str()), "READ");
  if (!fweightvz || fweightvz->IsZombie()) {
    std::cerr << "Failed to open vz weight file\n";
    return;
  }
  TH1D* h_vz_ratio = static_cast<TH1D*>(fweightvz->Get("h_vz_ratio"));

  TH1D* h_mbd_ratio = nullptr;
  {
    TFile* fmbd = TFile::Open("plots_jet_centrality/ratio_mbd_charge_sum.root", "READ");
    if (fmbd && !fmbd->IsZombie()) {
      TH1D* htmp = static_cast<TH1D*>(fmbd->Get("h_ratio_mbd_charge_sum"));
      if (htmp) { h_mbd_ratio = static_cast<TH1D*>(htmp->Clone("h_mbd_ratio_eff")); h_mbd_ratio->SetDirectory(nullptr); }
      fmbd->Close();
    }
    if (!h_mbd_ratio) std::cerr << "WARNING: cannot load h_ratio_mbd_charge_sum; MBD weight = 1\n";
  }

  TH1D* h_truth_total[kNSelections] = {nullptr};
  TH1D* h_truth_matched_dijet[kNSelections] = {nullptr};
  TH1D* h_truth_matched_inclusive[kNSelections] = {nullptr};
  TH1D* h_truth_sumw2[kNSelections] = {nullptr};
  TH1D* h_reco_total[kNSelections] = {nullptr};
  TH1D* h_reco_matched_dijet[kNSelections] = {nullptr};
  TH1D* h_reco_matched_inclusive[kNSelections] = {nullptr};
  TH1D* h_reco_sumw2[kNSelections] = {nullptr};
  TH1D* h_eff_truth_dijet[kNSelections] = {nullptr};
  TH1D* h_eff_truth_inclusive[kNSelections] = {nullptr};
  TH1D* h_eff_reco_dijet[kNSelections] = {nullptr};
  TH1D* h_eff_reco_inclusive[kNSelections] = {nullptr};

  for (int icent = 0; icent < kNSelections; ++icent) {
    const std::string cent = cent_suffix(icent);
    h_truth_total[icent] = new TH1D(Form("h_truth_total%s", cent.c_str()), "", n_ptbinjet_truth, ptbinjet_truth);
    h_truth_matched_dijet[icent] = new TH1D(Form("h_truth_matched_dijet%s", cent.c_str()), "", n_ptbinjet_truth, ptbinjet_truth);
    h_truth_matched_inclusive[icent] = new TH1D(Form("h_truth_matched_inclusive%s", cent.c_str()), "", n_ptbinjet_truth, ptbinjet_truth);
    h_truth_sumw2[icent] = new TH1D(Form("h_truth_sumw2%s", cent.c_str()), "", n_ptbinjet_truth, ptbinjet_truth);
    h_reco_total[icent] = new TH1D(Form("h_reco_total%s", cent.c_str()), "", n_ptbinjet_jettrig_calib, ptbinjet_calib_jettrig);
    h_reco_matched_dijet[icent] = new TH1D(Form("h_reco_matched_dijet%s", cent.c_str()), "", n_ptbinjet_jettrig_calib, ptbinjet_calib_jettrig);
    h_reco_matched_inclusive[icent] = new TH1D(Form("h_reco_matched_inclusive%s", cent.c_str()), "", n_ptbinjet_jettrig_calib, ptbinjet_calib_jettrig);
    h_reco_sumw2[icent] = new TH1D(Form("h_reco_sumw2%s", cent.c_str()), "", n_ptbinjet_jettrig_calib, ptbinjet_calib_jettrig);
    for (TH1D* h : {h_truth_total[icent], h_truth_matched_dijet[icent], h_truth_matched_inclusive[icent],
                    h_truth_sumw2[icent], h_reco_total[icent], h_reco_matched_dijet[icent],
                    h_reco_matched_inclusive[icent], h_reco_sumw2[icent]}) {
      h->Sumw2();
    }
  }

  TFile* fmc = TFile::Open("../TTrees/MC/outree_skimjet_inclusive_merged.root", "READ");
  if (!fmc || fmc->IsZombie()) {
    std::cerr << "Failed to open MC tree\n";
    fweightvz->Close();
    return;
  }
  TH1D* h_jer = load_jer_lookup("../JER/jer_lookup.root");
  if (!h_jer) {
    std::cerr << "comparison_dijet_eff: failed to load JER lookup\n";
    fmc->Close();
    fweightvz->Close();
    return;
  }
  TTree* tree = static_cast<TTree*>(fmc->Get("tree"));
  Float_t jet_reco_pt_calib_smeared[kMaxJetTreeBranch] = {0.F};
  Float_t jet_reco_e[kMaxJetTreeBranch] = {0.F};
  tree->SetBranchStatus("*", 0);
  tree->SetBranchStatus("vz", 1);
  tree->SetBranchStatus("mbd_charge_sum", 1);
  tree->SetBranchStatus("mbd_nhits_south", 1);
  tree->SetBranchStatus("mbd_nhits_north", 1);
  tree->SetBranchStatus("totalcalo_et", 1);
  tree->SetBranchStatus("totaltruth_et", 1);
  tree->SetBranchStatus("weight", 1);
  tree->SetBranchStatus("nJetsReco", 1);
  tree->SetBranchStatus("jet_reco_e", 1);
  tree->SetBranchStatus("jet_reco_pt_calib", 1);
  tree->SetBranchStatus("jet_reco_eta", 1);
  tree->SetBranchStatus("jet_reco_phi", 1);
  if (applyEmcalFracCut) tree->SetBranchStatus("jetfrac_emcal", 1);
  tree->SetBranchStatus("nJetsTruth", 1);
  tree->SetBranchStatus("jet_truth_pt", 1);
  tree->SetBranchStatus("jet_truth_eta", 1);
  tree->SetBranchStatus("jet_truth_phi", 1);
  tree->SetBranchStatus("isdijet", 1);

  tree->SetBranchAddress("vz", &vz);
  tree->SetBranchAddress("mbd_charge_sum", &mbd_charge_sum);
  tree->SetBranchAddress("mbd_nhits_south", &mbd_nhits_south);
  tree->SetBranchAddress("mbd_nhits_north", &mbd_nhits_north);
  tree->SetBranchAddress("totalcalo_et", &totalcalo_et);
  tree->SetBranchAddress("totaltruth_et", &totaltruth_et);
  tree->SetBranchAddress("weight", &weight);
  tree->SetBranchAddress("nJetsReco", &nJetsReco);
  tree->SetBranchAddress("jet_reco_e", jet_reco_e);
  tree->SetBranchAddress("jet_reco_pt_calib", jet_reco_pt_calib);
  tree->SetBranchAddress("jet_reco_eta", jet_reco_eta);
  tree->SetBranchAddress("jet_reco_phi", jet_reco_phi);
  if (applyEmcalFracCut) tree->SetBranchAddress("jetfrac_emcal", jetfrac_emcal);
  tree->SetBranchAddress("nJetsTruth", &nJetsTruth);
  tree->SetBranchAddress("jet_truth_pt", jet_truth_pt);
  tree->SetBranchAddress("jet_truth_eta", jet_truth_eta);
  tree->SetBranchAddress("jet_truth_phi", jet_truth_phi);
  tree->SetBranchAddress("isdijet", &isdijet);

  const Long64_t nentries = tree->GetEntries();
  for (Long64_t i = 0; i < nentries; ++i) {
    tree->GetEntry(i);
    jer_smear_event(nJetsReco, jet_reco_pt_calib, jet_reco_eta, jet_reco_phi,
                    nJetsTruth, jet_truth_pt, jet_truth_eta, jet_truth_phi,
                    h_jer, jet_reco_pt_calib_smeared);
    if (i % 100000 == 0) {
      std::cout << "comparison_dijet_eff: " << i << " / " << nentries << "(" << (double) i/nentries*100. << "%)" <<  std::endl;
    }

    if (!PassAnalysisEventCut(vz, mbd_nhits_south, mbd_nhits_north, mbd_charge_sum)) continue;

    // Weight #1: calo-ET truth-smear. Then vz and MBD data/MC ratios.
    const double w_calo = GetTruthSumETSmearWeight(totaltruth_et);
    const double w_event = weight * w_calo
                         * get_hist_weight(h_vz_ratio, vz)
                         * get_hist_weight(h_mbd_ratio, mbd_charge_sum * GetMbdChargeSumScaleMC());
    if (w_event <= 0.0) continue;

    const bool pass_dijet = isdijet;

    const int centbin_mc = FindCentBinMC(mbd_charge_sum);
    std::vector<int> cats = {0};
    if (centbin_mc >= 0) cats.push_back(centbin_mc + 1);

    std::vector<int> reco_ok;
    reco_ok.reserve(nJetsReco);
    for (int ireco = 0; ireco < nJetsReco; ++ireco) {
      if (jet_reco_e[ireco] < 0) continue;
      if (std::abs(jet_reco_eta[ireco]) >= jet_eta_cut) continue;
      if (applyEmcalFracCut && !PassJetEmcalMinFractionCut(jetfrac_emcal[ireco])) continue;
      if (jet_reco_pt_calib_smeared[ireco] < ptbinjet_calib_jettrig[0]) continue;
      if (jet_reco_pt_calib_smeared[ireco] >= ptbinjet_calib_jettrig[n_ptbinjet_jettrig_calib]) continue;
      reco_ok.push_back(ireco);
    }

    std::vector<int> truth_ok;
    truth_ok.reserve(nJetsTruth);
    for (int itruth = 0; itruth < nJetsTruth; ++itruth) {
      if (std::abs(jet_truth_eta[itruth]) >= jet_eta_cut) continue;
      if (jet_truth_pt[itruth] < ptbinjet_truth[0]) continue;
      if (jet_truth_pt[itruth] >= ptbinjet_truth[n_ptbinjet_truth]) continue;
      truth_ok.push_back(itruth);
    }

    std::vector<MatchPair> pairs;
    pairs.reserve(reco_ok.size() * truth_ok.size());
    for (int ireco : reco_ok) {
      for (int itruth : truth_ok) {
        double dphi = jet_reco_phi[ireco] - jet_truth_phi[itruth];
        while (dphi > M_PI) dphi -= 2.0 * M_PI;
        while (dphi < -M_PI) dphi += 2.0 * M_PI;
        const double deta = jet_reco_eta[ireco] - jet_truth_eta[itruth];
        const double dr = std::sqrt(dphi * dphi + deta * deta);
        if (dr >= kMatchDR) continue;
        pairs.push_back({ireco, itruth, static_cast<float>(dr)});
      }
    }
    std::sort(pairs.begin(), pairs.end(), [](const MatchPair& a, const MatchPair& b) { return a.dr < b.dr; });

    // Denominator: every jet in acceptance (inclusive sample — not dijet-restricted).
    for (int itruth : truth_ok) {
      const double truth_pt = jet_truth_pt[itruth];
      for (int icent : cats) {
        h_truth_total[icent]->Fill(truth_pt, w_event);
        h_truth_sumw2[icent]->Fill(truth_pt, w_event * w_event);
      }
    }
    for (int ireco : reco_ok) {
      const double reco_pt = jet_reco_pt_calib_smeared[ireco];
      for (int icent : cats) {
        h_reco_total[icent]->Fill(reco_pt, w_event);
        h_reco_sumw2[icent]->Fill(reco_pt, w_event * w_event);
      }
    }

    std::vector<bool> reco_used(nJetsReco, false);
    std::vector<bool> truth_used(nJetsTruth, false);

    for (const MatchPair& pair : pairs) {
      if (reco_used[pair.ireco] || truth_used[pair.itruth]) continue;
      reco_used[pair.ireco] = true;
      truth_used[pair.itruth] = true;

      const double reco_pt = jet_reco_pt_calib_smeared[pair.ireco];
      const double truth_pt = jet_truth_pt[pair.itruth];

      for (int icent : cats) {
        h_reco_matched_inclusive[icent]->Fill(reco_pt, w_event);
        h_truth_matched_inclusive[icent]->Fill(truth_pt, w_event);
        if (pass_dijet) {
          h_reco_matched_dijet[icent]->Fill(reco_pt, w_event);
          h_truth_matched_dijet[icent]->Fill(truth_pt, w_event);
        }
      }
    }
  }

  std::cout << "done.." << std::endl;

  for (int icent = 0; icent < kNSelections; ++icent) {
    h_eff_truth_dijet[icent] =
      static_cast<TH1D*>(h_truth_matched_dijet[icent]->Clone(Form("h_efficiency_truth_dijet%s", cent_suffix(icent).c_str())));
    h_eff_truth_dijet[icent]->SetTitle(";p_{T}^{truth} [GeV];Matched / all truth");
    h_eff_truth_dijet[icent]->Divide(h_eff_truth_dijet[icent], h_truth_total[icent], 1, 1, "B");

    h_eff_truth_inclusive[icent] =
      static_cast<TH1D*>(h_truth_matched_inclusive[icent]->Clone(Form("h_efficiency_truth_inclusive%s", cent_suffix(icent).c_str())));
    h_eff_truth_inclusive[icent]->SetTitle(";p_{T}^{truth} [GeV];Matched / all truth");
    h_eff_truth_inclusive[icent]->Divide(h_eff_truth_inclusive[icent], h_truth_total[icent], 1, 1, "B");

    h_eff_reco_dijet[icent] =
      static_cast<TH1D*>(h_reco_matched_dijet[icent]->Clone(Form("h_efficiency_reco_dijet%s", cent_suffix(icent).c_str())));
    h_eff_reco_dijet[icent]->SetTitle(";p_{T}^{reco, calib} [GeV];Matched / all reco");
    h_eff_reco_dijet[icent]->Divide(h_eff_reco_dijet[icent], h_reco_total[icent], 1, 1, "B");

    h_eff_reco_inclusive[icent] =
      static_cast<TH1D*>(h_reco_matched_inclusive[icent]->Clone(Form("h_efficiency_reco_inclusive%s", cent_suffix(icent).c_str())));
    h_eff_reco_inclusive[icent]->SetTitle(";p_{T}^{reco, calib} [GeV];Matched / all reco");
    h_eff_reco_inclusive[icent]->Divide(h_eff_reco_inclusive[icent], h_reco_total[icent], 1, 1, "B");
  }

  std::cout << "done2" << std::endl;

  TFile* fout = TFile::Open(Form("comparison_dijet_eff%s.root", emfrac_tag.c_str()), "RECREATE");
  if (!fout || fout->IsZombie()) {
    std::cerr << "Failed to create comparison_dijet_eff" << emfrac_tag << ".root\n";
    return;
  }
  for (int icent = 0; icent < kNSelections; ++icent) {
    h_truth_total[icent]->Write();
    h_truth_matched_dijet[icent]->Write();
    h_truth_matched_inclusive[icent]->Write();
    h_truth_sumw2[icent]->Write();
    h_reco_total[icent]->Write();
    h_reco_matched_dijet[icent]->Write();
    h_reco_matched_inclusive[icent]->Write();
    h_reco_sumw2[icent]->Write();
    h_eff_truth_dijet[icent]->Write();
    h_eff_truth_inclusive[icent]->Write();
    h_eff_reco_dijet[icent]->Write();
    h_eff_reco_inclusive[icent]->Write();
  }
  fout->Close();
  std::cout << "Wrote comparison_dijet_eff" << emfrac_tag << ".root\n";
}
