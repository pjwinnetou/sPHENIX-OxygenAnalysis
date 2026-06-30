// make_purity_teta.C
// Fork-parallel maker: dphi-match (|dphi|<0.3) purity vs reco pT,
// comparing truth |eta| < 0.7 vs truth |eta| < 1.0.
// Reco eta cut is always |eta| < 0.7 + check_bad_jet_eta.
// All valid reco MBD vz, vz-weighted, dijet selection on.
// Output: purity_teta.root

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

static const float kRecoEtaCut  = 0.7f;
static const float kTruthEta07  = 0.7f;
static const float kTruthEta10  = 1.0f;
static const float kMatchDPhi   = 0.3f;
static const int   kMaxJets     = 300;

namespace {

float dphi_teta(float a, float b)
{
  float d = a - b;
  while (d >  M_PI) d -= 2.f * M_PI;
  while (d < -M_PI) d += 2.f * M_PI;
  return d;
}

struct MatchPair {
  int   ireco  = -1;
  int   itruth = -1;
  float adphi  = 999.f;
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
  Float_t  jet_reco_e[kMaxJets]        = {0.f};
  Float_t  jet_reco_pt_calib[kMaxJets] = {0.f};
  Float_t  jet_reco_eta[kMaxJets]      = {0.f};
  Float_t  jet_reco_phi[kMaxJets]      = {0.f};
  Float_t  jet_truth_pt[kMaxJets]      = {0.f};
  Float_t  jet_truth_eta[kMaxJets]     = {0.f};
  Float_t  jet_truth_phi[kMaxJets]     = {0.f};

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

  // Two sets: [0] = truth |eta|<0.7, [1] = truth |eta|<1.0
  const int kNVar = 2;
  TH1D* h_total  [kNVar];
  TH1D* h_matched[kNVar];
  TH1D* h_sumw2  [kNVar];
  const char* varTag[kNVar] = {"teta07", "teta10"};
  for (int iv = 0; iv < kNVar; ++iv) {
    h_total  [iv] = new TH1D(Form("h_reco_total_%s",   varTag[iv]), ";p_{T}^{reco,calib+smear} [GeV];counts",
                              n_ptbinjet_calib_jettrig_pp, ptbinjet_calib_jettrig_pp);
    h_matched[iv] = new TH1D(Form("h_reco_matched_%s", varTag[iv]), ";p_{T}^{reco,calib+smear} [GeV];counts",
                              n_ptbinjet_calib_jettrig_pp, ptbinjet_calib_jettrig_pp);
    h_sumw2  [iv] = new TH1D(Form("h_reco_sumw2_%s",   varTag[iv]), "",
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

    // Smear reco pT
    Float_t pt_smeared[kMaxJets] = {0.f};
    for (int j = 0; j < nJetsReco && j < kMaxJets; ++j) {
      const double s = jet_reco_pt_calib[j] * (1.0 + smear.Gaus(0.0, kAdditionalJERSmear));
      pt_smeared[j] = (s > 0.0) ? static_cast<float>(s) : 0.f;
    }

    // Reco candidates: always |eta|<0.7 + acceptance cut
    std::vector<int> reco_ok;
    for (int j = 0; j < nJetsReco && j < kMaxJets; ++j) {
      if (jet_reco_e[j] < 0.f) continue;
      if (std::abs(jet_reco_eta[j]) >= kRecoEtaCut) continue;
      if (check_bad_jet_eta(jet_reco_eta[j], mc_vz, 0.4f)) continue;
      if (pt_smeared[j] >= reco_pt_lo && pt_smeared[j] < reco_pt_hi)
        reco_ok.push_back(j);
    }

    // Truth candidates for each variant
    const float truthEtaCuts[kNVar] = {kTruthEta07, kTruthEta10};
    for (int iv = 0; iv < kNVar; ++iv) {
      std::vector<int> truth_ok;
      for (int j = 0; j < nJetsTruth && j < kMaxJets; ++j) {
        if (std::abs(jet_truth_eta[j]) >= truthEtaCuts[iv]) continue;
        if (jet_truth_pt[j] >= truth_pt_lo && jet_truth_pt[j] < truth_pt_hi)
          truth_ok.push_back(j);
      }

      // Fill denominator
      for (int ir : reco_ok) {
        const double pt_s = static_cast<double>(pt_smeared[ir]);
        h_total[iv]->Fill(pt_s, w_event);
        h_sumw2[iv]->Fill(pt_s, w_event * w_event);
      }

      if (reco_ok.empty() || truth_ok.empty()) continue;

      // Greedy |dphi| matching
      std::vector<MatchPair> pairs;
      for (int ir : reco_ok)
        for (int it : truth_ok) {
          const float adphi = std::abs(dphi_teta(jet_reco_phi[ir], jet_truth_phi[it]));
          if (adphi < kMatchDPhi) pairs.push_back({ir, it, adphi});
        }
      std::sort(pairs.begin(), pairs.end(), [](const MatchPair& a, const MatchPair& b){ return a.adphi < b.adphi; });
      std::vector<bool> ru(nJetsReco, false), tu(nJetsTruth, false);
      for (const MatchPair& p : pairs) {
        if (ru[p.ireco] || tu[p.itruth]) continue;
        ru[p.ireco] = tu[p.itruth] = true;
        h_matched[iv]->Fill(static_cast<double>(pt_smeared[p.ireco]), w_event);
      }
    }
  }

  fmc->Close();

  TFile* fout = TFile::Open(Form("purity_teta_worker%d.root", worker), "RECREATE");
  for (int iv = 0; iv < kNVar; ++iv) {
    h_total  [iv]->Write();
    h_matched[iv]->Write();
    h_sumw2  [iv]->Write();
  }
  fout->Close();

  _exit(0);
}

void make_purity_teta(int nworkers = 8)
{
  TFile* fmc = TFile::Open("../../TTrees/ppMC/outree_skimjet_inclusive_jet_merged.root", "READ");
  if (!fmc || fmc->IsZombie()) { std::cerr << "Cannot open MC tree\n"; return; }
  TTree* tree = static_cast<TTree*>(fmc->Get("tree"));
  const Long64_t nentries = tree->GetEntries();
  fmc->Close();
  std::cout << "make_purity_teta: " << nentries << " entries, " << nworkers << " workers\n";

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

  const char* varTag[2] = {"teta07", "teta10"};

  // Merge workers
  TH1D* merged_total  [2] = {nullptr, nullptr};
  TH1D* merged_matched[2] = {nullptr, nullptr};
  TH1D* merged_sumw2  [2] = {nullptr, nullptr};

  for (int w = 0; w < (int)pids.size(); ++w) {
    TFile* fw = TFile::Open(Form("purity_teta_worker%d.root", w), "READ");
    for (int iv = 0; iv < 2; ++iv) {
      auto add = [&](TH1D*& dest, const char* name) {
        TH1D* h = static_cast<TH1D*>(fw->Get(name));
        if (!dest) { dest = static_cast<TH1D*>(h->Clone(name)); dest->SetDirectory(nullptr); }
        else dest->Add(h);
      };
      add(merged_total  [iv], Form("h_reco_total_%s",   varTag[iv]));
      add(merged_matched[iv], Form("h_reco_matched_%s", varTag[iv]));
      add(merged_sumw2  [iv], Form("h_reco_sumw2_%s",   varTag[iv]));
    }
    fw->Close();
    gSystem->Unlink(Form("purity_teta_worker%d.root", w));
  }

  TFile* fout = TFile::Open("purity_teta.root", "RECREATE");
  for (int iv = 0; iv < 2; ++iv) {
    merged_total  [iv]->Write();
    merged_matched[iv]->Write();
    merged_sumw2  [iv]->Write();

    TH1D* h_pur = static_cast<TH1D*>(merged_total[iv]->Clone(Form("h_purity_%s", varTag[iv])));
    h_pur->Reset();
    h_pur->GetYaxis()->SetTitle("Purity");
    h_pur->SetDirectory(nullptr);

    for (int ib = 1; ib <= merged_total[iv]->GetNbinsX(); ++ib) {
      const double tot = merged_total  [iv]->GetBinContent(ib);
      const double sw2 = merged_sumw2  [iv]->GetBinContent(ib);
      if (tot <= 0.0) continue;
      const double neff = (sw2 > 0.0) ? tot * tot / sw2 : tot;
      const double p    = merged_matched[iv]->GetBinContent(ib) / tot;
      h_pur->SetBinContent(ib, p);
      h_pur->SetBinError(ib, std::sqrt(std::max(0.0, p * (1.0 - p) / neff)));
    }
    h_pur->Write();
  }
  fout->Close();

  std::cout << "make_purity_teta: done -> purity_teta.root\n";
}
