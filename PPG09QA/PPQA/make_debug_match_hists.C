// make_debug_match_hists.C
// Fork-parallel histogram maker (splits entry range across N processes).
// 1) Greedy no-DR-cut matching -> |deta|, |dphi| diagnostic hists (valid vs invalid vz)
// 2) Purity: DR-based (ellipsoidal, cut 0.3) vs |dphi|-only (cut 0.3), with b59 vz weight.
// Output: debug_match_hists.root

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TRandom3.h"
#include "TSystem.h"
#include "TTree.h"

#include <sys/wait.h>
#include <unistd.h>

#include "../../Headers/basicplotutils.h"

static const float  kEtaCut_dbg    = 0.7f;
static const int    kMaxJets_dbg   = 300;
static const float  kMatchDR_dbg   = 0.3f;
static const float  kMatchDPhi_dbg = 0.3f;

namespace {

float dphi_dbg(float a, float b)
{
  float d = a - b;
  while (d >  M_PI) d -= 2.f * M_PI;
  while (d < -M_PI) d += 2.f * M_PI;
  return d;
}

float match_metric_dr(float reta, float rphi, float teta, float tphi, float vz)
{
  const float deta = reta - teta;
  const float dphi = dphi_dbg(rphi, tphi);
  if (vz > -990.f) return std::sqrt(deta * deta + dphi * dphi);
  return std::sqrt((deta / 3.f) * (deta / 3.f) + dphi * dphi);
}

struct MatchPair {
  int   ireco  = -1;
  int   itruth = -1;
  float metric = 999.f;
};

double get_vz_weight(TH1D* h, double vz)
{
  if (!h) return 1.0;
  const int bin = h->FindBin(vz);
  if (bin < 1 || bin > h->GetNbinsX()) return 1.0;
  const double y = h->GetBinContent(bin);
  return (y > 0.0) ? y : 1.0;
}

} // namespace

static void run_worker(int worker, Long64_t entry_start, Long64_t entry_end)
{
  // vz weight
  TFile* fvz = TFile::Open("../b59_input_zvertexreweight.root", "READ");
  if (!fvz || fvz->IsZombie()) { std::cerr << "Worker " << worker << ": cannot open vz weight\n"; _exit(1); }
  TH1D* h_vz_ratio = static_cast<TH1D*>(fvz->Get("h_zvertex_reweight")->Clone(Form("h_vz_ratio_%d", worker)));
  h_vz_ratio->SetDirectory(nullptr);
  fvz->Close();

  // MC tree
  TFile* fmc = TFile::Open("../../TTrees/ppMC/outree_skimjet_inclusive_jet_merged.root", "READ");
  if (!fmc || fmc->IsZombie()) { std::cerr << "Worker " << worker << ": cannot open MC tree\n"; _exit(1); }
  TTree* tree = static_cast<TTree*>(fmc->Get("tree"));
  if (!tree) { std::cerr << "Worker " << worker << ": no tree\n"; fmc->Close(); _exit(1); }

  Float_t  mc_vz       = 0.f, mc_truthvz = 0.f;
  Double_t mc_weight   = 1.0;
  Int_t    nJetsReco   = 0, nJetsTruth = 0;
  Float_t  jet_reco_e[kMaxJets_dbg]        = {0.f};
  Float_t  jet_reco_pt_calib[kMaxJets_dbg] = {0.f};
  Float_t  jet_reco_eta[kMaxJets_dbg]      = {0.f};
  Float_t  jet_reco_phi[kMaxJets_dbg]      = {0.f};
  Float_t  jet_truth_pt[kMaxJets_dbg]      = {0.f};
  Float_t  jet_truth_eta[kMaxJets_dbg]     = {0.f};
  Float_t  jet_truth_phi[kMaxJets_dbg]     = {0.f};

  tree->SetBranchStatus("*", 0);
  tree->SetBranchStatus("vz",                1); tree->SetBranchAddress("vz",                &mc_vz);
  tree->SetBranchStatus("truthvz",           1); tree->SetBranchAddress("truthvz",           &mc_truthvz);
  tree->SetBranchStatus("weight",            1); tree->SetBranchAddress("weight",            &mc_weight);
  tree->SetBranchStatus("nJetsReco",         1); tree->SetBranchAddress("nJetsReco",         &nJetsReco);
  tree->SetBranchStatus("jet_reco_e",        1); tree->SetBranchAddress("jet_reco_e",        jet_reco_e);
  tree->SetBranchStatus("jet_reco_pt_calib", 1); tree->SetBranchAddress("jet_reco_pt_calib", jet_reco_pt_calib);
  tree->SetBranchStatus("jet_reco_eta",      1); tree->SetBranchAddress("jet_reco_eta",      jet_reco_eta);
  tree->SetBranchStatus("jet_reco_phi",      1); tree->SetBranchAddress("jet_reco_phi",      jet_reco_phi);
  tree->SetBranchStatus("nJetsTruth",        1); tree->SetBranchAddress("nJetsTruth",        &nJetsTruth);
  tree->SetBranchStatus("jet_truth_pt",      1); tree->SetBranchAddress("jet_truth_pt",      jet_truth_pt);
  tree->SetBranchStatus("jet_truth_eta",     1); tree->SetBranchAddress("jet_truth_eta",     jet_truth_eta);
  tree->SetBranchStatus("jet_truth_phi",     1); tree->SetBranchAddress("jet_truth_phi",     jet_truth_phi);

  const double reco_pt_lo  = ptbinjet_calib_jettrig_pp[0];
  const double reco_pt_hi  = ptbinjet_calib_jettrig_pp[n_ptbinjet_calib_jettrig_pp];
  const double truth_pt_lo = ptbinjet_truth_pp[0];
  const double truth_pt_hi = ptbinjet_truth_pp[n_ptbinjet_truth_pp];

  TRandom3 smear(1234 + worker);

  // Histograms
  TH1D* h_absdeta_valid   = new TH1D("h_absdeta_valid",   ";|#Delta#eta|;counts", 100, 0, 5);
  TH1D* h_absdeta_invalid = new TH1D("h_absdeta_invalid", ";|#Delta#eta|;counts", 100, 0, 5);
  TH1D* h_absdphi_valid   = new TH1D("h_absdphi_valid",   ";|#Delta#phi|;counts", 100, 0, M_PI);
  TH1D* h_absdphi_invalid = new TH1D("h_absdphi_invalid", ";|#Delta#phi|;counts", 100, 0, M_PI);
  TH1D* h_reco_total        = new TH1D("h_reco_total",        ";p_{T}^{reco,calib+smear} [GeV];counts", n_ptbinjet_calib_jettrig_pp, ptbinjet_calib_jettrig_pp);
  TH1D* h_reco_matched_dr   = new TH1D("h_reco_matched_dr",   ";p_{T}^{reco,calib+smear} [GeV];counts", n_ptbinjet_calib_jettrig_pp, ptbinjet_calib_jettrig_pp);
  TH1D* h_reco_matched_dphi       = new TH1D("h_reco_matched_dphi",       ";p_{T}^{reco,calib+smear} [GeV];counts", n_ptbinjet_calib_jettrig_pp, ptbinjet_calib_jettrig_pp);
  TH1D* h_reco_matched_dphi_teta10= new TH1D("h_reco_matched_dphi_teta10",";p_{T}^{reco,calib+smear} [GeV];counts", n_ptbinjet_calib_jettrig_pp, ptbinjet_calib_jettrig_pp);
  TH1D* h_reco_sumw2        = new TH1D("h_reco_sumw2",        "", n_ptbinjet_calib_jettrig_pp, ptbinjet_calib_jettrig_pp);
  TH1D* h_purity_dr         = new TH1D("h_purity_dr",         ";p_{T}^{reco,calib+smear} [GeV];Purity", n_ptbinjet_calib_jettrig_pp, ptbinjet_calib_jettrig_pp);
  TH1D* h_purity_dphi       = new TH1D("h_purity_dphi",       ";p_{T}^{reco,calib+smear} [GeV];Purity", n_ptbinjet_calib_jettrig_pp, ptbinjet_calib_jettrig_pp);
  TH1D* h_purity_dphi_teta10= new TH1D("h_purity_dphi_teta10",";p_{T}^{reco,calib+smear} [GeV];Purity", n_ptbinjet_calib_jettrig_pp, ptbinjet_calib_jettrig_pp);
  // 2D: |dphi| vs reconstructed vz (valid vz only)
  TH2D* h2_dphi_vz = new TH2D("h2_dphi_vz",
    ";Reconstructed MBD v_{z} [cm];|#Delta#phi| (reco - truth)",
    120, -300, 300, 100, 0, M_PI);

  for (auto* h : {h_absdeta_valid, h_absdeta_invalid, h_absdphi_valid, h_absdphi_invalid,
                  h_reco_total, h_reco_matched_dr, h_reco_matched_dphi, h_reco_matched_dphi_teta10,
                  h_reco_sumw2, h_purity_dr, h_purity_dphi, h_purity_dphi_teta10}) {
    h->Sumw2(); h->SetDirectory(nullptr);
  }
  h2_dphi_vz->Sumw2(); h2_dphi_vz->SetDirectory(nullptr);

  long long n_valid = 0, n_invalid = 0;

  for (Long64_t i = entry_start; i < entry_end; ++i) {
    if ((i - entry_start) % 500000 == 0)
      std::cout << "  worker " << worker << ": " << (i - entry_start)
                << " / " << (entry_end - entry_start) << std::endl;
    tree->GetEntry(i);

    if (nJetsReco == 0) continue;

    const bool   vz_valid = (mc_vz > -990.f);
    const double w_vz     = get_vz_weight(h_vz_ratio, static_cast<double>(mc_truthvz));
    const double w_event  = mc_weight * w_vz;
    if (w_event <= 0.0) continue;

    if (vz_valid) ++n_valid; else ++n_invalid;

    const float vz_for_etacut = vz_valid ? mc_vz : 0.f;

    Float_t pt_smeared[kMaxJets_dbg] = {0.f};
    for (int j = 0; j < nJetsReco && j < kMaxJets_dbg; ++j) {
      const double s = jet_reco_pt_calib[j] * (1.0 + smear.Gaus(0.0, kAdditionalJERSmear));
      pt_smeared[j] = (s > 0.0) ? static_cast<float>(s) : 0.f;
    }

    std::vector<int> reco_diag, reco_ok;
    for (int j = 0; j < nJetsReco && j < kMaxJets_dbg; ++j) {
      if (jet_reco_e[j] < 0.f) continue;
      if (std::abs(jet_reco_eta[j]) >= kEtaCut_dbg) continue;
      if (check_bad_jet_eta(jet_reco_eta[j], vz_for_etacut, 0.4f)) continue;
      reco_diag.push_back(j);
      if (pt_smeared[j] >= reco_pt_lo && pt_smeared[j] < reco_pt_hi)
        reco_ok.push_back(j);
    }

    std::vector<int> truth_diag, truth_ok, truth_ok_teta10;
    for (int j = 0; j < nJetsTruth && j < kMaxJets_dbg; ++j) {
      if (std::abs(jet_truth_eta[j]) >= kEtaCut_dbg) continue;
      truth_diag.push_back(j);
      if (jet_truth_pt[j] >= truth_pt_lo && jet_truth_pt[j] < truth_pt_hi)
        truth_ok.push_back(j);
    }
    for (int j = 0; j < nJetsTruth && j < kMaxJets_dbg; ++j) {
      if (std::abs(jet_truth_eta[j]) >= 1.0f) continue;
      if (jet_truth_pt[j] >= truth_pt_lo && jet_truth_pt[j] < truth_pt_hi)
        truth_ok_teta10.push_back(j);
    }

    // Diagnostic: greedy no-DR-cut
    if (!reco_diag.empty() && !truth_diag.empty()) {
      std::vector<MatchPair> pairs;
      pairs.reserve(reco_diag.size() * truth_diag.size());
      for (int ir : reco_diag)
        for (int it : truth_diag) {
          const float deta = jet_reco_eta[ir] - jet_truth_eta[it];
          const float dphi = dphi_dbg(jet_reco_phi[ir], jet_truth_phi[it]);
          pairs.push_back({ir, it, std::sqrt(deta * deta + dphi * dphi)});
        }
      std::sort(pairs.begin(), pairs.end(), [](const MatchPair& a, const MatchPair& b){ return a.metric < b.metric; });
      std::vector<bool> ru(nJetsReco, false), tu(nJetsTruth, false);
      for (const MatchPair& p : pairs) {
        if (ru[p.ireco] || tu[p.itruth]) continue;
        ru[p.ireco] = tu[p.itruth] = true;
        const float absdeta = std::abs(jet_reco_eta[p.ireco] - jet_truth_eta[p.itruth]);
        const float absdphi = std::abs(dphi_dbg(jet_reco_phi[p.ireco], jet_truth_phi[p.itruth]));
        if (vz_valid) {
          h_absdeta_valid->Fill(absdeta, w_event);
          h_absdphi_valid->Fill(absdphi, w_event);
          h2_dphi_vz->Fill(static_cast<double>(mc_vz), static_cast<double>(absdphi), w_event);
        } else {
          h_absdeta_invalid->Fill(absdeta, w_event);
          h_absdphi_invalid->Fill(absdphi, w_event);
        }
      }
    }

    // Purity denominator
    for (int ir : reco_ok) {
      const double pt_s = static_cast<double>(pt_smeared[ir]);
      h_reco_total->Fill(pt_s, w_event);
      h_reco_sumw2->Fill(pt_s, w_event * w_event);
    }

    if (reco_ok.empty() || truth_ok.empty()) continue;

    // Purity method 1: DR-based
    {
      std::vector<MatchPair> pairs;
      for (int ir : reco_ok)
        for (int it : truth_ok) {
          const float dr = match_metric_dr(jet_reco_eta[ir], jet_reco_phi[ir],
                                           jet_truth_eta[it], jet_truth_phi[it], mc_vz);
          if (dr < kMatchDR_dbg) pairs.push_back({ir, it, dr});
        }
      std::sort(pairs.begin(), pairs.end(), [](const MatchPair& a, const MatchPair& b){ return a.metric < b.metric; });
      std::vector<bool> ru(nJetsReco, false), tu(nJetsTruth, false);
      for (const MatchPair& p : pairs) {
        if (ru[p.ireco] || tu[p.itruth]) continue;
        ru[p.ireco] = tu[p.itruth] = true;
        h_reco_matched_dr->Fill(static_cast<double>(pt_smeared[p.ireco]), w_event);
      }
    }

    // Purity method 2: |dphi|-only
    {
      std::vector<MatchPair> pairs;
      for (int ir : reco_ok)
        for (int it : truth_ok) {
          const float adphi = std::abs(dphi_dbg(jet_reco_phi[ir], jet_truth_phi[it]));
          if (adphi < kMatchDPhi_dbg) pairs.push_back({ir, it, adphi});
        }
      std::sort(pairs.begin(), pairs.end(), [](const MatchPair& a, const MatchPair& b){ return a.metric < b.metric; });
      std::vector<bool> ru(nJetsReco, false), tu(nJetsTruth, false);
      for (const MatchPair& p : pairs) {
        if (ru[p.ireco] || tu[p.itruth]) continue;
        ru[p.ireco] = tu[p.itruth] = true;
        h_reco_matched_dphi->Fill(static_cast<double>(pt_smeared[p.ireco]), w_event);
      }
    }

    // Purity method 2b: |dphi|-only, truth |eta| < 1.0
    if (!truth_ok_teta10.empty()) {
      std::vector<MatchPair> pairs;
      for (int ir : reco_ok)
        for (int it : truth_ok_teta10) {
          const float adphi = std::abs(dphi_dbg(jet_reco_phi[ir], jet_truth_phi[it]));
          if (adphi < kMatchDPhi_dbg) pairs.push_back({ir, it, adphi});
        }
      std::sort(pairs.begin(), pairs.end(), [](const MatchPair& a, const MatchPair& b){ return a.metric < b.metric; });
      std::vector<bool> ru(nJetsReco, false), tu(nJetsTruth, false);
      for (const MatchPair& p : pairs) {
        if (ru[p.ireco] || tu[p.itruth]) continue;
        ru[p.ireco] = tu[p.itruth] = true;
        h_reco_matched_dphi_teta10->Fill(static_cast<double>(pt_smeared[p.ireco]), w_event);
      }
    }
  }

  fmc->Close();

  // Print fractions from this worker
  const long long n_tot = n_valid + n_invalid;
  std::cout << Form("Worker %d: valid vz %.2f%%  invalid vz %.2f%%\n",
                    worker,
                    n_tot > 0 ? 100.0 * n_valid   / n_tot : 0.0,
                    n_tot > 0 ? 100.0 * n_invalid / n_tot : 0.0);

  // Compute purity in this worker
  for (int ib = 1; ib <= h_reco_total->GetNbinsX(); ++ib) {
    const double tot = h_reco_total->GetBinContent(ib);
    const double sw2 = h_reco_sumw2->GetBinContent(ib);
    if (tot <= 0.0) continue;
    const double neff = (sw2 > 0.0) ? tot * tot / sw2 : tot;
    auto fill_pur = [&](TH1D* h_num, TH1D* h_pur) {
      const double mat = h_num->GetBinContent(ib);
      const double p   = mat / tot;
      h_pur->SetBinContent(ib, p);
      h_pur->SetBinError(ib, std::sqrt(std::max(0.0, p * (1.0 - p) / neff)));
    };
    fill_pur(h_reco_matched_dr,         h_purity_dr);
    fill_pur(h_reco_matched_dphi,       h_purity_dphi);
    fill_pur(h_reco_matched_dphi_teta10,h_purity_dphi_teta10);
  }

  // Write partial output
  TFile* fout = TFile::Open(Form("debug_match_hists_worker%d.root", worker), "RECREATE");
  h_absdeta_valid->Write();   h_absdeta_invalid->Write();
  h_absdphi_valid->Write();   h_absdphi_invalid->Write();
  h_reco_total->Write();
  h_reco_matched_dr->Write(); h_reco_matched_dphi->Write(); h_reco_matched_dphi_teta10->Write();
  h_reco_sumw2->Write();
  h_purity_dr->Write();       h_purity_dphi->Write();      h_purity_dphi_teta10->Write();
  h2_dphi_vz->Write();
  fout->Close();

  _exit(0);
}

void make_debug_match_hists(int nworkers = 8)
{
  // Get total entries
  TFile* fmc = TFile::Open("../../TTrees/ppMC/outree_skimjet_inclusive_jet_merged.root", "READ");
  if (!fmc || fmc->IsZombie()) { std::cerr << "Cannot open MC tree\n"; return; }
  TTree* tree = static_cast<TTree*>(fmc->Get("tree"));
  const Long64_t nentries = tree->GetEntries();
  fmc->Close();
  std::cout << "make_debug_match_hists: " << nentries << " entries, " << nworkers << " workers\n";

  const Long64_t chunk = (nentries + nworkers - 1) / nworkers;

  std::vector<pid_t> pids;
  for (int w = 0; w < nworkers; ++w) {
    const Long64_t start = w * chunk;
    const Long64_t end   = std::min(nentries, start + chunk);
    if (start >= nentries) break;
    const pid_t pid = fork();
    if (pid == 0) {
      run_worker(w, start, end);
      _exit(0);
    } else if (pid < 0) {
      std::cerr << "Fork failed for worker " << w << "\n";
    } else {
      pids.push_back(pid);
    }
  }

  bool all_ok = true;
  for (pid_t pid : pids) {
    int status = 0;
    waitpid(pid, &status, 0);
    if (!WIFEXITED(status) || WEXITSTATUS(status) != 0) {
      std::cerr << "Worker pid " << pid << " failed\n";
      all_ok = false;
    }
  }
  if (!all_ok) { std::cerr << "Some workers failed, aborting merge\n"; return; }

  // Merge: sum raw hists, recompute purity from merged totals/matched

  std::vector<std::string> names1d = {
    "h_absdeta_valid", "h_absdeta_invalid",
    "h_absdphi_valid", "h_absdphi_invalid",
    "h_reco_total", "h_reco_matched_dr", "h_reco_matched_dphi", "h_reco_matched_dphi_teta10", "h_reco_sumw2"
  };

  std::map<std::string, TH1D*> merged;
  TH2D* merged_h2_dphi_vz = nullptr;
  for (int w = 0; w < (int)pids.size(); ++w) {
    TFile* fw = TFile::Open(Form("debug_match_hists_worker%d.root", w), "READ");
    for (const auto& name : names1d) {
      TH1D* h = static_cast<TH1D*>(fw->Get(name.c_str()));
      if (!merged.count(name)) {
        merged[name] = static_cast<TH1D*>(h->Clone(name.c_str()));
        merged[name]->SetDirectory(nullptr);
      } else {
        merged[name]->Add(h);
      }
    }
    TH2D* h2 = static_cast<TH2D*>(fw->Get("h2_dphi_vz"));
    if (!merged_h2_dphi_vz) {
      merged_h2_dphi_vz = static_cast<TH2D*>(h2->Clone("h2_dphi_vz"));
      merged_h2_dphi_vz->SetDirectory(nullptr);
    } else {
      merged_h2_dphi_vz->Add(h2);
    }
    fw->Close();
    gSystem->Unlink(Form("debug_match_hists_worker%d.root", w));
  }

  // Recompute purity from merged histograms
  TH1D* h_purity_dr         = static_cast<TH1D*>(merged["h_reco_total"]->Clone("h_purity_dr"));
  TH1D* h_purity_dphi       = static_cast<TH1D*>(merged["h_reco_total"]->Clone("h_purity_dphi"));
  TH1D* h_purity_dphi_teta10= static_cast<TH1D*>(merged["h_reco_total"]->Clone("h_purity_dphi_teta10"));
  h_purity_dr->Reset();          h_purity_dr->SetDirectory(nullptr);
  h_purity_dphi->Reset();        h_purity_dphi->SetDirectory(nullptr);
  h_purity_dphi_teta10->Reset(); h_purity_dphi_teta10->SetDirectory(nullptr);
  h_purity_dr->GetYaxis()->SetTitle("Purity");
  h_purity_dphi->GetYaxis()->SetTitle("Purity");
  h_purity_dphi_teta10->GetYaxis()->SetTitle("Purity");

  TH1D* h_tot   = merged["h_reco_total"];
  TH1D* h_sw2   = merged["h_reco_sumw2"];
  TH1D* h_mdr   = merged["h_reco_matched_dr"];
  TH1D* h_mdph  = merged["h_reco_matched_dphi"];
  TH1D* h_mdph10= merged["h_reco_matched_dphi_teta10"];
  for (int ib = 1; ib <= h_tot->GetNbinsX(); ++ib) {
    const double tot = h_tot->GetBinContent(ib);
    const double sw2 = h_sw2->GetBinContent(ib);
    if (tot <= 0.0) continue;
    const double neff = (sw2 > 0.0) ? tot * tot / sw2 : tot;
    auto fill = [&](TH1D* h_num, TH1D* h_pur) {
      const double p = h_num->GetBinContent(ib) / tot;
      h_pur->SetBinContent(ib, p);
      h_pur->SetBinError(ib, std::sqrt(std::max(0.0, p * (1.0 - p) / neff)));
    };
    fill(h_mdr,    h_purity_dr);
    fill(h_mdph,   h_purity_dphi);
    fill(h_mdph10, h_purity_dphi_teta10);
  }

  TFile* fout = TFile::Open("debug_match_hists.root", "RECREATE");
  for (auto& kv : merged) kv.second->Write();
  h_purity_dr->Write();
  h_purity_dphi->Write();
  h_purity_dphi_teta10->Write();
  merged_h2_dphi_vz->Write();
  fout->Close();

  std::cout << "make_debug_match_hists: done -> debug_match_hists.root\n";
}
