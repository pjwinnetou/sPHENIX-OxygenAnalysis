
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
      TH1D* htmp = static_cast<TH1D*>(fmbd->Get("h_ratio_cent"));
      if (htmp) { h_mbd_ratio = static_cast<TH1D*>(htmp->Clone("h_mbd_ratio_eff")); h_mbd_ratio->SetDirectory(nullptr); }
      fmbd->Close();
    }
    if (!h_mbd_ratio) std::cerr << "WARNING: cannot load h_ratio_cent; centbin weight = 1\n";
  }

  TH1D* h_truth_total[kNR][kNSelections] = {{nullptr}};
  TH1D* h_truth_matched_dijet[kNR][kNSelections] = {{nullptr}};
  TH1D* h_truth_matched_inclusive[kNR][kNSelections] = {{nullptr}};
  TH1D* h_truth_sumw2[kNR][kNSelections] = {{nullptr}};
  TH1D* h_reco_total[kNR][kNSelections] = {{nullptr}};
  TH1D* h_reco_matched_dijet[kNR][kNSelections] = {{nullptr}};
  TH1D* h_reco_matched_inclusive[kNR][kNSelections] = {{nullptr}};
  TH1D* h_reco_sumw2[kNR][kNSelections] = {{nullptr}};
  TH1D* h_eff_truth_dijet[kNR][kNSelections] = {{nullptr}};
  TH1D* h_eff_truth_inclusive[kNR][kNSelections] = {{nullptr}};
  TH1D* h_eff_reco_dijet[kNR][kNSelections] = {{nullptr}};
  TH1D* h_eff_reco_inclusive[kNR][kNSelections] = {{nullptr}};

  for (int r = 0; r < kNR; ++r) {
    const char* rs = kJetRSuffix[r];
    for (int icent = 0; icent < kNSelections; ++icent) {
      const std::string cent = cent_suffix(icent);
      h_truth_total[r][icent] = new TH1D(Form("h_truth_total%s_%s", cent.c_str(), rs), "", n_ptbinjet_truth, ptbinjet_truth);
      h_truth_matched_dijet[r][icent] = new TH1D(Form("h_truth_matched_dijet%s_%s", cent.c_str(), rs), "", n_ptbinjet_truth, ptbinjet_truth);
      h_truth_matched_inclusive[r][icent] = new TH1D(Form("h_truth_matched_inclusive%s_%s", cent.c_str(), rs), "", n_ptbinjet_truth, ptbinjet_truth);
      h_truth_sumw2[r][icent] = new TH1D(Form("h_truth_sumw2%s_%s", cent.c_str(), rs), "", n_ptbinjet_truth, ptbinjet_truth);
      h_reco_total[r][icent] = new TH1D(Form("h_reco_total%s_%s", cent.c_str(), rs), "", n_ptbinjet_jettrig_calib, ptbinjet_calib_jettrig);
      h_reco_matched_dijet[r][icent] = new TH1D(Form("h_reco_matched_dijet%s_%s", cent.c_str(), rs), "", n_ptbinjet_jettrig_calib, ptbinjet_calib_jettrig);
      h_reco_matched_inclusive[r][icent] = new TH1D(Form("h_reco_matched_inclusive%s_%s", cent.c_str(), rs), "", n_ptbinjet_jettrig_calib, ptbinjet_calib_jettrig);
      h_reco_sumw2[r][icent] = new TH1D(Form("h_reco_sumw2%s_%s", cent.c_str(), rs), "", n_ptbinjet_jettrig_calib, ptbinjet_calib_jettrig);
      for (TH1D* h : {h_truth_total[r][icent], h_truth_matched_dijet[r][icent], h_truth_matched_inclusive[r][icent],
                      h_truth_sumw2[r][icent], h_reco_total[r][icent], h_reco_matched_dijet[r][icent],
                      h_reco_matched_inclusive[r][icent], h_reco_sumw2[r][icent]}) {
        h->Sumw2();
      }
    }
  }

  TFile* fmc = TFile::Open("../TTrees/MC/outree_skimjet_inclusive_merged.root", "READ");
  if (!fmc || fmc->IsZombie()) {
    std::cerr << "Failed to open MC tree\n";
    fweightvz->Close();
    return;
  }
  TH1D* h_jer[kNR] = {nullptr};
  for (int r = 0; r < kNR; ++r) {
    h_jer[r] = load_jer_lookup_r(kJetRSuffix[r], "../JER/jer_lookup.root");
    if (!h_jer[r]) {
      std::cerr << "comparison_dijet_eff: failed to load JER lookup for " << kJetRSuffix[r] << std::endl;
      fmc->Close();
      fweightvz->Close();
      return;
    }
  }
  TTree* tree = static_cast<TTree*>(fmc->Get("tree"));
  Float_t jet_reco_pt_calib_smeared[kNR][kMaxJetTreeBranch] = {{0.F}};
  tree->SetBranchStatus("*", 0);
  tree->SetBranchStatus("vz", 1);
  tree->SetBranchStatus("mbd_charge_sum", 1);
  tree->SetBranchStatus("centbin", 1);
  tree->SetBranchStatus("mbd_nhits_south", 1);
  tree->SetBranchStatus("mbd_nhits_north", 1);
  tree->SetBranchStatus("totalcalo_et", 1);
  tree->SetBranchStatus("totaltruth_et", 1);
  tree->SetBranchStatus("weight", 1);
  tree->SetBranchStatus("isdijet", 1);
  for (int r = 0; r < kNR; ++r) {
    const char* rs = kJetRSuffix[r];
    tree->SetBranchStatus(Form("nJetsReco_%s", rs), 1);
    tree->SetBranchStatus(Form("jet_reco_%s_e", rs), 1);
    tree->SetBranchStatus(Form("jet_reco_%s_pt_calib", rs), 1);
    tree->SetBranchStatus(Form("jet_reco_%s_eta", rs), 1);
    tree->SetBranchStatus(Form("jet_reco_%s_phi", rs), 1);
    if (applyEmcalFracCut) tree->SetBranchStatus(Form("jetfrac_%s_emcal", rs), 1);
    tree->SetBranchStatus(Form("nJetsTruth_%s", rs), 1);
    tree->SetBranchStatus(Form("jet_truth_%s_pt", rs), 1);
    tree->SetBranchStatus(Form("jet_truth_%s_eta", rs), 1);
    tree->SetBranchStatus(Form("jet_truth_%s_phi", rs), 1);
  }

  tree->SetBranchAddress("vz", &vz);
  tree->SetBranchAddress("mbd_charge_sum", &mbd_charge_sum);
  tree->SetBranchAddress("centbin", &centbin);   // Int_t centbin from jettreesetup.h
  tree->SetBranchAddress("mbd_nhits_south", &mbd_nhits_south);
  tree->SetBranchAddress("mbd_nhits_north", &mbd_nhits_north);
  tree->SetBranchAddress("totalcalo_et", &totalcalo_et);
  tree->SetBranchAddress("totaltruth_et", &totaltruth_et);
  tree->SetBranchAddress("weight", &weight);
  tree->SetBranchAddress("isdijet", isdijet);
  for (int r = 0; r < kNR; ++r) {
    const char* rs = kJetRSuffix[r];
    tree->SetBranchAddress(Form("nJetsReco_%s", rs),         &nJetsReco[r]);
    tree->SetBranchAddress(Form("jet_reco_%s_e", rs),         jet_reco_e[r]);
    tree->SetBranchAddress(Form("jet_reco_%s_pt_calib", rs),  jet_reco_pt_calib[r]);
    tree->SetBranchAddress(Form("jet_reco_%s_eta", rs),       jet_reco_eta[r]);
    tree->SetBranchAddress(Form("jet_reco_%s_phi", rs),       jet_reco_phi[r]);
    if (applyEmcalFracCut) tree->SetBranchAddress(Form("jetfrac_%s_emcal", rs), jetfrac_emcal[r]);
    tree->SetBranchAddress(Form("nJetsTruth_%s", rs),        &nJetsTruth[r]);
    tree->SetBranchAddress(Form("jet_truth_%s_pt", rs),       jet_truth_pt[r]);
    tree->SetBranchAddress(Form("jet_truth_%s_eta", rs),      jet_truth_eta[r]);
    tree->SetBranchAddress(Form("jet_truth_%s_phi", rs),      jet_truth_phi[r]);
  }

  const Long64_t nentries = tree->GetEntries();
  for (Long64_t i = 0; i < nentries; ++i) {
    tree->GetEntry(i);
    if (i % 100000 == 0) {
      std::cout << "comparison_dijet_eff: " << i << " / " << nentries << "(" << (double) i/nentries*100. << "%)" <<  std::endl;
    }

    if (!PassAnalysisEventCut(vz, mbd_nhits_south, mbd_nhits_north, mbd_charge_sum)) continue;

    const double w_calo = GetTruthSumETSmearWeight(totaltruth_et);
    const double w_event = weight * w_calo
                         * get_hist_weight(h_vz_ratio, vz)
                         * get_hist_weight(h_mbd_ratio, centbin + 0.5);
    if (w_event <= 0.0) continue;

    const int centbin_mc = FindCentBinMC(centbin);
    std::vector<int> cats = {0};
    if (centbin_mc >= 0) cats.push_back(centbin_mc + 1);

    for (int r = 0; r < kNR; ++r) {
      jer_smear_event(nJetsReco[r], jet_reco_pt_calib[r], jet_reco_eta[r], jet_reco_phi[r],
                      nJetsTruth[r], jet_truth_pt[r], jet_truth_eta[r], jet_truth_phi[r],
                      h_jer[r], jet_reco_pt_calib_smeared[r]);

      const bool pass_dijet = isdijet[r];

      std::vector<int> reco_ok;
      reco_ok.reserve(nJetsReco[r]);
      for (int ireco = 0; ireco < nJetsReco[r]; ++ireco) {
        if (jet_reco_e[r][ireco] < 0) continue;
        if (std::abs(jet_reco_eta[r][ireco]) >= jet_eta_cut_r[r]) continue;
        if (applyEmcalFracCut && !PassJetEmcalMinFractionCut(jetfrac_emcal[r][ireco])) continue;
        if (jet_reco_pt_calib_smeared[r][ireco] < ptbinjet_calib_jettrig[0]) continue;
        if (jet_reco_pt_calib_smeared[r][ireco] >= ptbinjet_calib_jettrig[n_ptbinjet_jettrig_calib]) continue;
        reco_ok.push_back(ireco);
      }

      std::vector<int> truth_ok;
      truth_ok.reserve(nJetsTruth[r]);
      for (int itruth = 0; itruth < nJetsTruth[r]; ++itruth) {
        if (std::abs(jet_truth_eta[r][itruth]) >= jet_eta_cut_r[r]) continue;
        if (jet_truth_pt[r][itruth] < ptbinjet_truth[0]) continue;
        if (jet_truth_pt[r][itruth] >= ptbinjet_truth[n_ptbinjet_truth]) continue;
        truth_ok.push_back(itruth);
      }

      std::vector<MatchPair> pairs;
      pairs.reserve(reco_ok.size() * truth_ok.size());
      for (int ireco : reco_ok) {
        for (int itruth : truth_ok) {
          double dphi = jet_reco_phi[r][ireco] - jet_truth_phi[r][itruth];
          while (dphi > M_PI) dphi -= 2.0 * M_PI;
          while (dphi < -M_PI) dphi += 2.0 * M_PI;
          const double deta = jet_reco_eta[r][ireco] - jet_truth_eta[r][itruth];
          const double dr = std::sqrt(dphi * dphi + deta * deta);
          if (dr >= kMatchDR) continue;
          pairs.push_back({ireco, itruth, static_cast<float>(dr)});
        }
      }
      std::sort(pairs.begin(), pairs.end(), [](const MatchPair& a, const MatchPair& b) { return a.dr < b.dr; });

      for (int itruth : truth_ok) {
        const double truth_pt = jet_truth_pt[r][itruth];
        for (int icent : cats) {
          h_truth_total[r][icent]->Fill(truth_pt, w_event);
          h_truth_sumw2[r][icent]->Fill(truth_pt, w_event * w_event);
        }
      }
      for (int ireco : reco_ok) {
        const double reco_pt = jet_reco_pt_calib_smeared[r][ireco];
        for (int icent : cats) {
          h_reco_total[r][icent]->Fill(reco_pt, w_event);
          h_reco_sumw2[r][icent]->Fill(reco_pt, w_event * w_event);
        }
      }

      std::vector<bool> reco_used(nJetsReco[r], false);
      std::vector<bool> truth_used(nJetsTruth[r], false);

      for (const MatchPair& pair : pairs) {
        if (reco_used[pair.ireco] || truth_used[pair.itruth]) continue;
        reco_used[pair.ireco] = true;
        truth_used[pair.itruth] = true;

        const double reco_pt = jet_reco_pt_calib_smeared[r][pair.ireco];
        const double truth_pt = jet_truth_pt[r][pair.itruth];

        for (int icent : cats) {
          h_reco_matched_inclusive[r][icent]->Fill(reco_pt, w_event);
          h_truth_matched_inclusive[r][icent]->Fill(truth_pt, w_event);
          if (pass_dijet) {
            h_reco_matched_dijet[r][icent]->Fill(reco_pt, w_event);
            h_truth_matched_dijet[r][icent]->Fill(truth_pt, w_event);
          }
        }
      }
    }
  }

  std::cout << "done.." << std::endl;

  for (int r = 0; r < kNR; ++r) {
    const char* rs = kJetRSuffix[r];
    for (int icent = 0; icent < kNSelections; ++icent) {
      h_eff_truth_dijet[r][icent] =
        static_cast<TH1D*>(h_truth_matched_dijet[r][icent]->Clone(Form("h_efficiency_truth_dijet%s_%s", cent_suffix(icent).c_str(), rs)));
      h_eff_truth_dijet[r][icent]->SetTitle(";p_{T}^{truth} [GeV];Matched / all truth");
      h_eff_truth_dijet[r][icent]->Divide(h_eff_truth_dijet[r][icent], h_truth_total[r][icent], 1, 1, "B");

      h_eff_truth_inclusive[r][icent] =
        static_cast<TH1D*>(h_truth_matched_inclusive[r][icent]->Clone(Form("h_efficiency_truth_inclusive%s_%s", cent_suffix(icent).c_str(), rs)));
      h_eff_truth_inclusive[r][icent]->SetTitle(";p_{T}^{truth} [GeV];Matched / all truth");
      h_eff_truth_inclusive[r][icent]->Divide(h_eff_truth_inclusive[r][icent], h_truth_total[r][icent], 1, 1, "B");

      h_eff_reco_dijet[r][icent] =
        static_cast<TH1D*>(h_reco_matched_dijet[r][icent]->Clone(Form("h_efficiency_reco_dijet%s_%s", cent_suffix(icent).c_str(), rs)));
      h_eff_reco_dijet[r][icent]->SetTitle(";p_{T}^{reco, calib} [GeV];Matched / all reco");
      h_eff_reco_dijet[r][icent]->Divide(h_eff_reco_dijet[r][icent], h_reco_total[r][icent], 1, 1, "B");

      h_eff_reco_inclusive[r][icent] =
        static_cast<TH1D*>(h_reco_matched_inclusive[r][icent]->Clone(Form("h_efficiency_reco_inclusive%s_%s", cent_suffix(icent).c_str(), rs)));
      h_eff_reco_inclusive[r][icent]->SetTitle(";p_{T}^{reco, calib} [GeV];Matched / all reco");
      h_eff_reco_inclusive[r][icent]->Divide(h_eff_reco_inclusive[r][icent], h_reco_total[r][icent], 1, 1, "B");
    }
  }

  std::cout << "done2" << std::endl;

  TFile* fout = TFile::Open(Form("comparison_dijet_eff%s.root", emfrac_tag.c_str()), "RECREATE");
  if (!fout || fout->IsZombie()) {
    std::cerr << "Failed to create comparison_dijet_eff" << emfrac_tag << ".root\n";
    return;
  }
  for (int r = 0; r < kNR; ++r) {
    for (int icent = 0; icent < kNSelections; ++icent) {
      h_truth_total[r][icent]->Write();
      h_truth_matched_dijet[r][icent]->Write();
      h_truth_matched_inclusive[r][icent]->Write();
      h_truth_sumw2[r][icent]->Write();
      h_reco_total[r][icent]->Write();
      h_reco_matched_dijet[r][icent]->Write();
      h_reco_matched_inclusive[r][icent]->Write();
      h_reco_sumw2[r][icent]->Write();
      h_eff_truth_dijet[r][icent]->Write();
      h_eff_truth_inclusive[r][icent]->Write();
      h_eff_reco_dijet[r][icent]->Write();
      h_eff_reco_inclusive[r][icent]->Write();
    }
  }
  fout->Close();
  std::cout << "Wrote comparison_dijet_eff" << emfrac_tag << ".root\n";
}
