// Main JES-variation MC unfolding pass for the pp analysis.
//
// Mirrors Systematics/JES/makeunfolding_jes.cc (OO) but for the
// single-inclusive pp selection. Re-runs the MC matching loop with the
// JES-tagged prior weight from derive_prior_weights_jes_pp.cc and writes
// the response/purity/efficiency tagged for downstream systematic
// macros.
//
// Note: JES variation only affects data (calibrated-pT shift), so the
// MC loop here is identical to Unfolding/makeunfolding_pp.cc modulo
// reading a different prior-weight TF1.
//
// Input : baseline_prior_weights_{jes_tag}_pp.root   (f_prior_weight_pp_sigmoid)
// Output: unfolding_output_{jes_tag}_pp.root
//   - HistSet {reco_total, truth_total, ..., purity, efficiency, response}
//   - response, response_half  (RooUnfoldResponse)

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include <sys/wait.h>
#include <unistd.h>

#include "RooUnfoldResponse.h"
#include "TFile.h"
#include "TF1.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TSystem.h"
#include "TTree.h"

#include "../../Unfolding/pp_unfolding_utils.h"
#include "../pp_sys_paths.h"

namespace
{
using namespace PPUnfolding;

void fill_worker(Long64_t start, Long64_t end, int worker_id, const char* jes_tag)
{
  TFile* fmc = TFile::Open(PPSysPaths::mc_tree_path(), "READ");
  TTree* tree = fmc ? static_cast<TTree*>(fmc->Get("tree")) : nullptr;
  TFile* fvz = TFile::Open(PPSysPaths::vz_weight_path(), "READ");
  TH1D* h_vz_ratio = fvz ? static_cast<TH1D*>(fvz->Get("h_vz_ratio")) : nullptr;

  const std::string prior_path = Form("baseline_prior_weights_%s_pp.root", jes_tag);
  TFile* fprior = TFile::Open(prior_path.c_str(), "READ");
  TF1* f_prior_weight = fprior ? static_cast<TF1*>(fprior->Get("f_prior_weight_pp_sigmoid")) : nullptr;
  TH1D* h_jer = load_jer_lookup(PPSysPaths::jer_lookup_path());
  if (!fmc || fmc->IsZombie() || !tree || !fvz || fvz->IsZombie() || !h_vz_ratio ||
      !fprior || fprior->IsZombie() || !f_prior_weight || !h_jer) {
    std::cerr << "JES nominal worker " << worker_id << " (" << jes_tag
              << ") failed to open inputs" << std::endl;
    _exit(1);
  }

  Float_t vz = 0;
  Double_t weight = 0;
  Bool_t isdijet = false;
  Short_t mbd_nhits_north = 0;
  Short_t mbd_nhits_south = 0;
  Int_t nJetsRecoSub = 0;
  Float_t jet_reco_sub_e[kMaxJets] = {0};
  Float_t jet_reco_sub_pt_calib[kMaxJets] = {0};
  Float_t jet_reco_sub_eta[kMaxJets] = {0};
  Float_t jet_reco_sub_phi[kMaxJets] = {0};
  Float_t jet_reco_sub_pt_calib_smeared[kMaxJets] = {0};
  Int_t nJetsTruth = 0;
  Float_t jet_truth_pt[kMaxJets] = {0};
  Float_t jet_truth_eta[kMaxJets] = {0};
  Float_t jet_truth_phi[kMaxJets] = {0};

  tree->SetBranchStatus("*", 0);
  for (const char* b : {"vz", "weight", "isdijet", "mbd_nhits_north", "mbd_nhits_south",
                        "nJetsRecoSub", "jet_reco_sub_e", "jet_reco_sub_pt_calib", "jet_reco_sub_eta", "jet_reco_sub_phi",
                        "nJetsTruth", "jet_truth_pt", "jet_truth_eta", "jet_truth_phi"}) {
    tree->SetBranchStatus(b, 1);
  }
  tree->SetBranchAddress("vz", &vz);
  tree->SetBranchAddress("weight", &weight);
  tree->SetBranchAddress("isdijet", &isdijet);
  tree->SetBranchAddress("mbd_nhits_north", &mbd_nhits_north);
  tree->SetBranchAddress("mbd_nhits_south", &mbd_nhits_south);
  tree->SetBranchAddress("nJetsRecoSub", &nJetsRecoSub);
  tree->SetBranchAddress("jet_reco_sub_e", jet_reco_sub_e);
  tree->SetBranchAddress("jet_reco_sub_pt_calib", jet_reco_sub_pt_calib);
  tree->SetBranchAddress("jet_reco_sub_eta", jet_reco_sub_eta);
  tree->SetBranchAddress("jet_reco_sub_phi", jet_reco_sub_phi);
  tree->SetBranchAddress("nJetsTruth", &nJetsTruth);
  tree->SetBranchAddress("jet_truth_pt", jet_truth_pt);
  tree->SetBranchAddress("jet_truth_eta", jet_truth_eta);
  tree->SetBranchAddress("jet_truth_phi", jet_truth_phi);

  HistSet full = book_hist_set("", true);
  HistSet half_response = book_hist_set("_half_response", true);
  HistSet half_test = book_hist_set("_half_test", true);

  const std::string outname = Form("unfolding_output_%s_pp_worker%d.root", jes_tag, worker_id);
  TFile* fout = TFile::Open(outname.c_str(), "RECREATE");

  for (Long64_t i = start; i < end; ++i) {
    tree->GetEntry(i);
    jer_smear_event(nJetsRecoSub, jet_reco_sub_pt_calib, jet_reco_sub_eta, jet_reco_sub_phi,
                    nJetsTruth, jet_truth_pt, jet_truth_eta, jet_truth_phi,
                    h_jer, jet_reco_sub_pt_calib_smeared);
    if (std::abs(vz) >= vzcut) continue;

    const double w_event = weight * get_hist_weight(h_vz_ratio, vz);
    if (!(w_event > 0.0) || !std::isfinite(w_event)) continue;

    std::vector<int> reco_ok;
    if (isdijet) {
      reco_ok.reserve(nJetsRecoSub);
      for (int ireco = 0; ireco < nJetsRecoSub; ++ireco) {
        if (jet_reco_sub_e[ireco] < 0) continue;
        const float reco_pt = jet_reco_sub_pt_calib_smeared[ireco];
        if (std::abs(jet_reco_sub_eta[ireco]) >= jet_eta_cut) continue;
        if (!in_reco_range(reco_pt)) continue;
        reco_ok.push_back(ireco);
      }
    }

    std::vector<int> truth_matchable;
    std::vector<int> truth_fiducial;
    std::vector<double> truth_weights(nJetsTruth, 1.0);
    truth_matchable.reserve(nJetsTruth);
    truth_fiducial.reserve(nJetsTruth);
    for (int itruth = 0; itruth < nJetsTruth; ++itruth) {
      if (!in_truth_range(jet_truth_pt[itruth])) continue;
      truth_matchable.push_back(itruth);
      truth_weights[itruth] = get_fit_weight(f_prior_weight, jet_truth_pt[itruth]);
      if (std::abs(jet_truth_eta[itruth]) >= jet_eta_cut) continue;
      truth_fiducial.push_back(itruth);
    }

    for (int itruth : truth_fiducial) {
      const double w_truth = w_event * truth_weights[itruth];
      full.h_truth_total->Fill(jet_truth_pt[itruth], w_truth);
      full.h_truth_total_sumw2->Fill(jet_truth_pt[itruth], w_truth * w_truth);
      if (i % 2 == 0) {
        half_response.h_truth_total->Fill(jet_truth_pt[itruth], w_truth);
        half_response.h_truth_total_sumw2->Fill(jet_truth_pt[itruth], w_truth * w_truth);
      } else {
        half_test.h_truth_total->Fill(jet_truth_pt[itruth], w_truth);
        half_test.h_truth_total_sumw2->Fill(jet_truth_pt[itruth], w_truth * w_truth);
      }
    }

    std::vector<MatchPair> pairs;
    pairs.reserve(reco_ok.size() * truth_matchable.size());
    for (int ireco : reco_ok) {
      for (int itruth : truth_matchable) {
        double dphi = jet_reco_sub_phi[ireco] - jet_truth_phi[itruth];
        while (dphi > M_PI) dphi -= 2.0 * M_PI;
        while (dphi < -M_PI) dphi += 2.0 * M_PI;
        const double deta = jet_reco_sub_eta[ireco] - jet_truth_eta[itruth];
        const double dr = std::sqrt(dphi * dphi + deta * deta);
        if (dr >= kMatchDR) continue;
        pairs.push_back({ireco, itruth, static_cast<float>(dr)});
      }
    }
    std::sort(pairs.begin(), pairs.end(), [](const MatchPair& a, const MatchPair& b) { return a.dr < b.dr; });

    std::vector<bool> reco_used(nJetsRecoSub, false);
    std::vector<bool> truth_used(nJetsTruth, false);
    std::vector<double> reco_prior_weight(nJetsRecoSub, 1.0);
    std::vector<MatchPair> selected_pairs;
    selected_pairs.reserve(std::min(reco_ok.size(), truth_matchable.size()));

    for (const MatchPair& pair : pairs) {
      if (reco_used[pair.ireco] || truth_used[pair.itruth]) continue;
      reco_used[pair.ireco] = true;
      truth_used[pair.itruth] = true;
      reco_prior_weight[pair.ireco] = truth_weights[pair.itruth];
      selected_pairs.push_back(pair);
    }

    std::vector<MatchPair> aux_pairs;
    aux_pairs.reserve(reco_ok.size() * truth_matchable.size());
    for (int ireco : reco_ok) {
      if (reco_used[ireco]) continue;
      for (int itruth : truth_matchable) {
        if (truth_used[itruth]) continue;
        double dphi = jet_reco_sub_phi[ireco] - jet_truth_phi[itruth];
        while (dphi > M_PI) dphi -= 2.0 * M_PI;
        while (dphi < -M_PI) dphi += 2.0 * M_PI;
        const double deta = jet_reco_sub_eta[ireco] - jet_truth_eta[itruth];
        const double dr = std::sqrt(dphi * dphi + deta * deta);
        if (dr >= kMatchDR) continue;
        aux_pairs.push_back({ireco, itruth, static_cast<float>(dr)});
      }
    }
    std::sort(aux_pairs.begin(), aux_pairs.end(), [](const MatchPair& a, const MatchPair& b) { return a.dr < b.dr; });
    std::vector<bool> reco_aux_used(nJetsRecoSub, false);
    std::vector<bool> truth_aux_used = truth_used;
    for (const MatchPair& pair : aux_pairs) {
      if (reco_used[pair.ireco] || reco_aux_used[pair.ireco] || truth_aux_used[pair.itruth]) continue;
      reco_aux_used[pair.ireco] = true;
      truth_aux_used[pair.itruth] = true;
      reco_prior_weight[pair.ireco] = truth_weights[pair.itruth];
    }

    std::vector<bool> reco_fiducial_matched(nJetsRecoSub, false);
    std::vector<bool> truth_fiducial_matched(nJetsTruth, false);
    for (int ireco : reco_ok) {
      const double reco_pt = jet_reco_sub_pt_calib_smeared[ireco];
      const double w_reco = w_event * reco_prior_weight[ireco];
      full.h_reco_total->Fill(reco_pt, w_reco);
      full.h_reco_total_sumw2->Fill(reco_pt, w_reco * w_reco);
      if (i % 2 == 0) {
        half_response.h_reco_total->Fill(reco_pt, w_reco);
        half_response.h_reco_total_sumw2->Fill(reco_pt, w_reco * w_reco);
      } else {
        half_test.h_reco_total->Fill(reco_pt, w_reco);
        half_test.h_reco_total_sumw2->Fill(reco_pt, w_reco * w_reco);
      }
    }

    for (const MatchPair& pair : selected_pairs) {
      if (std::abs(jet_truth_eta[pair.itruth]) >= jet_eta_cut) continue;
      reco_fiducial_matched[pair.ireco] = true;
      truth_fiducial_matched[pair.itruth] = true;

      const double reco_pt = jet_reco_sub_pt_calib_smeared[pair.ireco];
      const double truth_pt = jet_truth_pt[pair.itruth];
      const double w_truth = w_event * truth_weights[pair.itruth];
      const double w_reco = w_event * reco_prior_weight[pair.ireco];
      full.h_reco_matched->Fill(reco_pt, w_reco);
      full.h_truth_matched->Fill(truth_pt, w_truth);
      full.h_response->Fill(reco_pt, truth_pt, w_truth);
      if (i % 2 == 0) {
        half_response.h_reco_matched->Fill(reco_pt, w_reco);
        half_response.h_truth_matched->Fill(truth_pt, w_truth);
        half_response.h_response->Fill(reco_pt, truth_pt, w_truth);
      } else {
        half_test.h_reco_matched->Fill(reco_pt, w_reco);
        half_test.h_truth_matched->Fill(truth_pt, w_truth);
        half_test.h_response->Fill(reco_pt, truth_pt, w_truth);
      }
    }

    for (int ireco : reco_ok) {
      if (reco_fiducial_matched[ireco]) continue;
      const double reco_pt = jet_reco_sub_pt_calib_smeared[ireco];
      const double w_reco = w_event * reco_prior_weight[ireco];
      full.h_reco_fake->Fill(reco_pt, w_reco);
      if (i % 2 == 0) half_response.h_reco_fake->Fill(reco_pt, w_reco);
      else half_test.h_reco_fake->Fill(reco_pt, w_reco);
    }

    for (int itruth : truth_fiducial) {
      if (truth_fiducial_matched[itruth]) continue;
      const double truth_pt = jet_truth_pt[itruth];
      const double w_truth = w_event * truth_weights[itruth];
      full.h_truth_miss->Fill(truth_pt, w_truth);
      if (i % 2 == 0) half_response.h_truth_miss->Fill(truth_pt, w_truth);
      else half_test.h_truth_miss->Fill(truth_pt, w_truth);
    }
  }

  fout->cd();
  write_hist_set(full);
  write_hist_set(half_response);
  write_hist_set(half_test);
  fout->Close();
  fprior->Close();
  fvz->Close();
  fmc->Close();
}

void finalize_output(const char* path)
{
  TFile* f = TFile::Open(path, "UPDATE");
  if (!f || f->IsZombie()) return;
  for (const char* suffix : {"", "_half_response", "_half_test"}) {
    HistSet hs;
    hs.h_reco_total = static_cast<TH1D*>(f->Get(Form("h_reco_total%s", suffix)));
    hs.h_truth_total = static_cast<TH1D*>(f->Get(Form("h_truth_total%s", suffix)));
    hs.h_reco_matched = static_cast<TH1D*>(f->Get(Form("h_reco_matched%s", suffix)));
    hs.h_truth_matched = static_cast<TH1D*>(f->Get(Form("h_truth_matched%s", suffix)));
    hs.h_reco_fake = static_cast<TH1D*>(f->Get(Form("h_reco_fake%s", suffix)));
    hs.h_truth_miss = static_cast<TH1D*>(f->Get(Form("h_truth_miss%s", suffix)));
    hs.h_purity = static_cast<TH1D*>(f->Get(Form("h_purity%s", suffix)));
    hs.h_efficiency = static_cast<TH1D*>(f->Get(Form("h_efficiency%s", suffix)));
    hs.h_response = static_cast<TH2D*>(f->Get(Form("h_response%s", suffix)));
    hs.h_reco_total_sumw2 = static_cast<TH1D*>(f->Get(Form("h_reco_total_sumw2%s", suffix)));
    hs.h_truth_total_sumw2 = static_cast<TH1D*>(f->Get(Form("h_truth_total_sumw2%s", suffix)));
    finalize_hist_set(hs);
    write_hist_set(hs);
  }

  HistSet full;
  full.h_reco_matched = static_cast<TH1D*>(f->Get("h_reco_matched"));
  full.h_truth_matched = static_cast<TH1D*>(f->Get("h_truth_matched"));
  full.h_response = static_cast<TH2D*>(f->Get("h_response"));
  RooUnfoldResponse* response = build_response(full.h_reco_matched, full.h_truth_matched, full.h_response, "response");
  response->Write("response", TObject::kOverwrite);

  HistSet half;
  half.h_reco_matched = static_cast<TH1D*>(f->Get("h_reco_matched_half_response"));
  half.h_truth_matched = static_cast<TH1D*>(f->Get("h_truth_matched_half_response"));
  half.h_response = static_cast<TH2D*>(f->Get("h_response_half_response"));
  RooUnfoldResponse* response_half = build_response(half.h_reco_matched, half.h_truth_matched, half.h_response, "response_half");
  response_half->Write("response_half", TObject::kOverwrite);
  f->Close();
  delete response;
  delete response_half;
}
}

void makeunfolding_jes_pp(const char* jes_tag, int nworkers = 8)
{
  if (std::string(jes_tag) != "jes_up" && std::string(jes_tag) != "jes_down") {
    std::cerr << "makeunfolding_jes_pp: invalid jes_tag '" << jes_tag << "'" << std::endl;
    return;
  }

  TFile* fmc = TFile::Open(PPSysPaths::mc_tree_path(), "READ");
  TTree* tree = fmc ? static_cast<TTree*>(fmc->Get("tree")) : nullptr;
  if (!fmc || fmc->IsZombie() || !tree) {
    std::cerr << "Failed to open MC tree " << PPSysPaths::mc_tree_path() << std::endl;
    return;
  }
  const Long64_t nentries = tree->GetEntries();
  fmc->Close();
  if (nworkers < 1) nworkers = 1;
  if (nworkers > nentries) nworkers = static_cast<int>(nentries);
  const Long64_t chunk = (nentries + nworkers - 1) / nworkers;

  std::vector<pid_t> pids;
  std::vector<std::string> partfiles;
  for (int iw = 0; iw < nworkers; ++iw) {
    const Long64_t start = iw * chunk;
    const Long64_t end = std::min(nentries, start + chunk);
    if (start >= end) break;
    const pid_t pid = fork();
    if (pid == 0) {
      fill_worker(start, end, iw, jes_tag);
      _exit(0);
    }
    if (pid < 0) return;
    pids.push_back(pid);
    partfiles.push_back(Form("unfolding_output_%s_pp_worker%d.root", jes_tag, iw));
  }

  bool failed = false;
  for (pid_t pid : pids) {
    int status = 0;
    if (waitpid(pid, &status, 0) < 0 || !WIFEXITED(status) || WEXITSTATUS(status) != 0) failed = true;
  }
  if (failed) {
    std::cerr << "One or more JES nominal pp workers failed (" << jes_tag << ")." << std::endl;
    return;
  }

  const std::string outpath = Form("unfolding_output_%s_pp.root", jes_tag);
  std::string hadd_cmd = Form("hadd -f %s", outpath.c_str());
  for (const auto& partfile : partfiles) hadd_cmd += " " + partfile;
  if (gSystem->Exec(hadd_cmd.c_str()) != 0) {
    std::cerr << "hadd failed for " << outpath << std::endl;
    return;
  }
  for (const auto& partfile : partfiles) gSystem->Unlink(partfile.c_str());

  finalize_output(outpath.c_str());
  std::cout << "Wrote " << outpath << std::endl;
}
