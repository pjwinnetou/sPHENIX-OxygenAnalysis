// make_purity_vz_cuts.C
// Fork-parallel maker: 1D dphi-match purity vs reco pT for 5 MBD vz windows.
// Matching: |dphi| < 0.3 (dphi-only, same as existing dphi purity).
// vz windows: |vz| < 10, 30, 60, 100, 150 cm (valid reco MBD vz only).
// Output: purity_vz_cuts.root

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "TFile.h"
#include "TH1D.h"
#include "TSystem.h"
#include "TTree.h"
#include "TRandom3.h"

#include <sys/wait.h>
#include <unistd.h>

#include "../../Headers/basicplotutils.h"

static const float  kEtaCut_pvz    = 0.7f;
static const int    kMaxJets_pvz   = 300;
static const float  kMatchDPhi_pvz = 0.3f;

static const float kVzCuts[] = {10.f, 30.f, 60.f, 100.f, 150.f};
static const int   kNVz      = 5;

namespace {

float dphi_pvz(float a, float b)
{
  float d = a - b;
  while (d >  M_PI) d -= 2.f * M_PI;
  while (d < -M_PI) d += 2.f * M_PI;
  return d;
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
  TFile* fvz = TFile::Open("../b59_input_zvertexreweight.root", "READ");
  if (!fvz || fvz->IsZombie()) { std::cerr << "Worker " << worker << ": cannot open vz weight\n"; _exit(1); }
  TH1D* h_vz_ratio = static_cast<TH1D*>(fvz->Get("h_zvertex_reweight")->Clone(Form("h_vz_ratio_%d", worker)));
  h_vz_ratio->SetDirectory(nullptr);
  fvz->Close();

  TFile* fmc = TFile::Open("../../TTrees/ppMC/outree_skimjet_inclusive_jet_merged.root", "READ");
  if (!fmc || fmc->IsZombie()) { std::cerr << "Worker " << worker << ": cannot open MC tree\n"; _exit(1); }
  TTree* tree = static_cast<TTree*>(fmc->Get("tree"));
  if (!tree) { _exit(1); }

  Float_t  mc_vz     = 0.f, mc_truthvz = 0.f;
  Double_t mc_weight = 1.0;
  Int_t    nJetsReco = 0, nJetsTruth = 0;
  Float_t  jet_reco_e[kMaxJets_pvz]        = {0.f};
  Float_t  jet_reco_pt_calib[kMaxJets_pvz] = {0.f};
  Float_t  jet_reco_eta[kMaxJets_pvz]      = {0.f};
  Float_t  jet_reco_phi[kMaxJets_pvz]      = {0.f};
  Float_t  jet_truth_pt[kMaxJets_pvz]      = {0.f};
  Float_t  jet_truth_eta[kMaxJets_pvz]     = {0.f};
  Float_t  jet_truth_phi[kMaxJets_pvz]     = {0.f};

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

  // Per-vz-cut histograms: total reco, matched, sumw2
  TH1D* h_total[kNVz];
  TH1D* h_matched[kNVz];
  TH1D* h_sumw2[kNVz];
  for (int iv = 0; iv < kNVz; ++iv) {
    const int vzl = static_cast<int>(kVzCuts[iv]);
    h_total  [iv] = new TH1D(Form("h_reco_total_vz%d",   vzl), ";p_{T}^{reco,calib+smear} [GeV];counts",
                              n_ptbinjet_calib_jettrig_pp, ptbinjet_calib_jettrig_pp);
    h_matched[iv] = new TH1D(Form("h_reco_matched_vz%d", vzl), ";p_{T}^{reco,calib+smear} [GeV];counts",
                              n_ptbinjet_calib_jettrig_pp, ptbinjet_calib_jettrig_pp);
    h_sumw2  [iv] = new TH1D(Form("h_reco_sumw2_vz%d",   vzl), "",
                              n_ptbinjet_calib_jettrig_pp, ptbinjet_calib_jettrig_pp);
    h_total  [iv]->Sumw2(); h_total  [iv]->SetDirectory(nullptr);
    h_matched[iv]->Sumw2(); h_matched[iv]->SetDirectory(nullptr);
    h_sumw2  [iv]->Sumw2(); h_sumw2  [iv]->SetDirectory(nullptr);
  }

  for (Long64_t i = entry_start; i < entry_end; ++i) {
    if ((i - entry_start) % 500000 == 0)
      std::cout << "  worker " << worker << ": " << (i - entry_start)
                << " / " << (entry_end - entry_start) << std::endl;
    tree->GetEntry(i);

    if (nJetsReco == 0) continue;
    if (mc_vz <= -990.f) continue;  // require valid reco MBD vz

    const double w_vz    = get_vz_weight(h_vz_ratio, static_cast<double>(mc_truthvz));
    const double w_event = mc_weight * w_vz;
    if (w_event <= 0.0) continue;

    const float absvz = std::abs(mc_vz);

    // Smear reco pT
    Float_t pt_smeared[kMaxJets_pvz] = {0.f};
    for (int j = 0; j < nJetsReco && j < kMaxJets_pvz; ++j) {
      const double s = jet_reco_pt_calib[j] * (1.0 + smear.Gaus(0.0, kAdditionalJERSmear));
      pt_smeared[j] = (s > 0.0) ? static_cast<float>(s) : 0.f;
    }

    // Build reco and truth candidate lists (acceptance + pT range)
    std::vector<int> reco_ok, truth_ok;
    for (int j = 0; j < nJetsReco && j < kMaxJets_pvz; ++j) {
      if (jet_reco_e[j] < 0.f) continue;
      if (std::abs(jet_reco_eta[j]) >= kEtaCut_pvz) continue;
      if (check_bad_jet_eta(jet_reco_eta[j], mc_vz, 0.4f)) continue;
      if (pt_smeared[j] >= reco_pt_lo && pt_smeared[j] < reco_pt_hi)
        reco_ok.push_back(j);
    }
    for (int j = 0; j < nJetsTruth && j < kMaxJets_pvz; ++j) {
      if (std::abs(jet_truth_eta[j]) >= kEtaCut_pvz) continue;
      if (jet_truth_pt[j] >= truth_pt_lo && jet_truth_pt[j] < truth_pt_hi)
        truth_ok.push_back(j);
    }

    // dphi matching (same greedy min-|dphi| as existing code)
    std::vector<int> matched_reco;  // reco indices that got matched
    if (!reco_ok.empty() && !truth_ok.empty()) {
      std::vector<MatchPair> pairs;
      for (int ir : reco_ok)
        for (int it : truth_ok) {
          const float adphi = std::abs(dphi_pvz(jet_reco_phi[ir], jet_truth_phi[it]));
          if (adphi < kMatchDPhi_pvz) pairs.push_back({ir, it, adphi});
        }
      std::sort(pairs.begin(), pairs.end(), [](const MatchPair& a, const MatchPair& b){ return a.metric < b.metric; });
      std::vector<bool> ru(nJetsReco, false), tu(nJetsTruth, false);
      for (const MatchPair& p : pairs) {
        if (ru[p.ireco] || tu[p.itruth]) continue;
        ru[p.ireco] = tu[p.itruth] = true;
        matched_reco.push_back(p.ireco);
      }
    }

    // Fill per-vz-cut histograms
    for (int iv = 0; iv < kNVz; ++iv) {
      if (absvz >= kVzCuts[iv]) continue;
      for (int ir : reco_ok) {
        const double pt_s = static_cast<double>(pt_smeared[ir]);
        h_total  [iv]->Fill(pt_s, w_event);
        h_sumw2  [iv]->Fill(pt_s, w_event * w_event);
      }
      for (int ir : matched_reco) {
        h_matched[iv]->Fill(static_cast<double>(pt_smeared[ir]), w_event);
      }
    }
  }

  fmc->Close();

  TFile* fout = TFile::Open(Form("purity_vz_cuts_worker%d.root", worker), "RECREATE");
  for (int iv = 0; iv < kNVz; ++iv) {
    h_total  [iv]->Write();
    h_matched[iv]->Write();
    h_sumw2  [iv]->Write();
  }
  fout->Close();

  _exit(0);
}

void make_purity_vz_cuts(int nworkers = 8)
{
  TFile* fmc = TFile::Open("../../TTrees/ppMC/outree_skimjet_inclusive_jet_merged.root", "READ");
  if (!fmc || fmc->IsZombie()) { std::cerr << "Cannot open MC tree\n"; return; }
  TTree* tree = static_cast<TTree*>(fmc->Get("tree"));
  const Long64_t nentries = tree->GetEntries();
  fmc->Close();
  std::cout << "make_purity_vz_cuts: " << nentries << " entries, " << nworkers << " workers\n";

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

  // Merge: sum raw hists across workers, then compute purity
  struct VzHists { TH1D* total = nullptr; TH1D* matched = nullptr; TH1D* sumw2 = nullptr; };
  VzHists merged[kNVz];

  for (int w = 0; w < (int)pids.size(); ++w) {
    TFile* fw = TFile::Open(Form("purity_vz_cuts_worker%d.root", w), "READ");
    for (int iv = 0; iv < kNVz; ++iv) {
      const int vzl = static_cast<int>(kVzCuts[iv]);
      auto add = [&](TH1D*& dest, const char* name) {
        TH1D* h = static_cast<TH1D*>(fw->Get(name));
        if (!dest) { dest = static_cast<TH1D*>(h->Clone(name)); dest->SetDirectory(nullptr); }
        else dest->Add(h);
      };
      add(merged[iv].total,   Form("h_reco_total_vz%d",   vzl));
      add(merged[iv].matched, Form("h_reco_matched_vz%d", vzl));
      add(merged[iv].sumw2,   Form("h_reco_sumw2_vz%d",   vzl));
    }
    fw->Close();
    gSystem->Unlink(Form("purity_vz_cuts_worker%d.root", w));
  }

  TFile* fout = TFile::Open("purity_vz_cuts.root", "RECREATE");
  for (int iv = 0; iv < kNVz; ++iv) {
    const int vzl = static_cast<int>(kVzCuts[iv]);
    merged[iv].total  ->Write();
    merged[iv].matched->Write();
    merged[iv].sumw2  ->Write();

    // Compute and write purity
    TH1D* h_pur = static_cast<TH1D*>(merged[iv].total->Clone(Form("h_purity_vz%d", vzl)));
    h_pur->Reset();
    h_pur->GetYaxis()->SetTitle("Purity");
    h_pur->SetDirectory(nullptr);

    TH1D* htot = merged[iv].total;
    TH1D* hmat = merged[iv].matched;
    TH1D* hsw2 = merged[iv].sumw2;
    for (int ib = 1; ib <= htot->GetNbinsX(); ++ib) {
      const double tot = htot->GetBinContent(ib);
      const double sw2 = hsw2->GetBinContent(ib);
      if (tot <= 0.0) continue;
      const double neff = (sw2 > 0.0) ? tot * tot / sw2 : tot;
      const double p    = hmat->GetBinContent(ib) / tot;
      h_pur->SetBinContent(ib, p);
      h_pur->SetBinError(ib, std::sqrt(std::max(0.0, p * (1.0 - p) / neff)));
    }
    h_pur->Write();
  }
  fout->Close();

  std::cout << "make_purity_vz_cuts: done -> purity_vz_cuts.root\n";
}
