// make_jer_hists.cc
// Reads MC skim tree, matches truth-reco jet pairs (deltaR < 0.3),
// fills pT_reco_calib / pT_truth distributions per truth pT bin and centrality.
// Both truth and reco jets must have |eta| < 0.7.
// Weights: MC generator weight * calo-ET truth-smear * vz reweight * MBD charge-sum reweight.
// Parallelized via fork() — each child processes a chunk, output is hadd-ed.
// Output: jer_hists.root

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include <sys/wait.h>
#include <unistd.h>

#include "TChain.h"
#include "TFile.h"
#include "TH1D.h"
#include "TSystem.h"

#include "../Headers/basicplotutils.h"
#include "../Headers/analysiscuts.h"
#include "../Headers/jettreesetup.h"
#include "../Headers/truth_sumet_weight.h"

const float  kMatchDR    = 0.3f;
const float  kEtaCutJer  = 0.7f;
const int    kNSel       = nCentBins + 1;
const int    kNRatioBins = 120;
const double kRatioLo    = 0.4;
const double kRatioHi    = 1.6;
const int    kNFineBins  = 51;   // 1 GeV bins: [19,20), [20,21), ..., [69,70)
const float  kFinePtLo   = 19.f;

struct MatchPair
{
  int ireco  = -1;
  int itruth = -1;
  float dr   = 999.;
};

static float deltaR(float eta1, float phi1, float eta2, float phi2)
{
  float deta = eta1 - eta2;
  float dphi = phi1 - phi2;
  while (dphi >  M_PI) dphi -= 2.f * M_PI;
  while (dphi < -M_PI) dphi += 2.f * M_PI;
  return std::sqrt(deta * deta + dphi * dphi);
}

static void jer_thread(const char* infile, Long64_t start, Long64_t end, int thread)
{
  TH1D* h_vz_ratio = nullptr;
  {
    TFile* fvz = TFile::Open("../Corrections/weightoutput/out_weights_datamc_vzweight_dijet0.root", "READ");
    if (fvz && !fvz->IsZombie()) {
      TH1D* htmp = static_cast<TH1D*>(fvz->Get("h_vz_ratio"));
      if (htmp) {
        h_vz_ratio = static_cast<TH1D*>(htmp->Clone("h_vz_ratio_jer"));
        h_vz_ratio->SetDirectory(nullptr);
      }
      fvz->Close();
    }
    if (!h_vz_ratio) std::cerr << "WARNING: cannot load h_vz_ratio; vz weight = 1\n";
  }

  TH1D* h_mbd_ratio = nullptr;
  {
    TFile* fmbd = TFile::Open("../Corrections/plots_jet_centrality/ratio_mbd_charge_sum.root", "READ");
    if (fmbd && !fmbd->IsZombie()) {
      TH1D* htmp = static_cast<TH1D*>(fmbd->Get("h_ratio_mbd_charge_sum"));
      if (htmp) { h_mbd_ratio = static_cast<TH1D*>(htmp->Clone("h_mbd_ratio_jer")); h_mbd_ratio->SetDirectory(nullptr); }
      fmbd->Close();
    }
    if (!h_mbd_ratio) std::cerr << "WARNING: cannot load h_ratio_mbd_charge_sum; MBD weight = 1\n";
  }

  TChain* chain = new TChain("tree");
  chain->Add(infile);
  jettreesetup(chain, /*isMC=*/true);

  TH1D* h_ptratio[kNSel][10] = {};
  for (int ic = 0; ic < kNSel; ++ic) {
    for (int ip = 0; ip < n_ptbinjet_truth; ++ip) {
      const char* cname = (ic == 0) ? "all" : Form("cent%d", ic - 1);
      h_ptratio[ic][ip] = new TH1D(
        Form("h_ptratio_%s_ptbin%d", cname, ip),
        ";p_{T}^{reco,calib} / p_{T}^{truth};counts",
        kNRatioBins, kRatioLo, kRatioHi);
      h_ptratio[ic][ip]->Sumw2();
    }
  }

  TH1D* h_ptratio_fine[kNSel][kNFineBins] = {};
  for (int ic = 0; ic < kNSel; ++ic) {
    for (int ip = 0; ip < kNFineBins; ++ip) {
      const char* cname = (ic == 0) ? "all" : Form("cent%d", ic - 1);
      h_ptratio_fine[ic][ip] = new TH1D(
        Form("h_ptratio_fine_%s_pt%d", cname, (int)kFinePtLo + ip),
        ";p_{T}^{reco,calib} / p_{T}^{truth};counts",
        kNRatioBins, kRatioLo, kRatioHi);
      h_ptratio_fine[ic][ip]->Sumw2();
    }
  }

  const Long64_t nEntries = chain->GetEntries();
  if (end < 0 || end > nEntries) end = nEntries;

  for (Long64_t iev = start; iev < end; ++iev) {
    if ((iev - start) % 500000 == 0)
      std::cout << "  thread " << thread << ": " << (iev - start) << "/" << (end - start) << std::endl;
    chain->GetEntry(iev);

    if (!PassAnalysisVzCut(vz)) continue;
    if (!PassAnalysisMbdNhitCut(mbd_nhits_south, mbd_nhits_north)) continue;
    if (mbd_charge_sum * GetMbdChargeSumScaleMC() > 250) continue;

    const int centbin_ev = FindCentBinMC(mbd_charge_sum);

    // Calo-ET truth-smear weight is weight #1; vz and MBD ratios follow.
    const double w_calo  = GetTruthSumETSmearWeight(static_cast<double>(totaltruth_et));
    const double w_vz    = h_vz_ratio ? h_vz_ratio->GetBinContent(h_vz_ratio->FindBin(vz)) : 1.0;
    const double w_mbd   = h_mbd_ratio ? h_mbd_ratio->GetBinContent(h_mbd_ratio->FindBin(mbd_charge_sum * GetMbdChargeSumScaleMC())) : 1.0;
    const double w_event = weight * w_calo
                         * (w_vz > 0. ? w_vz : 1.)
                         * (w_mbd > 0. ? w_mbd : 1.);

    // Sorted greedy matching (same logic as makeunfolding.cc)
    std::vector<MatchPair> pairs;
    pairs.reserve(nJetsReco * nJetsTruth);
    for (int ireco = 0; ireco < nJetsReco; ++ireco) {
      if (std::abs(jet_reco_eta[ireco]) >= kEtaCutJer) continue;
      for (int itruth = 0; itruth < nJetsTruth; ++itruth) {
        if (std::abs(jet_truth_eta[itruth]) >= kEtaCutJer) continue;
        if (jet_truth_pt[itruth] <= 0.f) continue;
        double dphi = jet_reco_phi[ireco] - jet_truth_phi[itruth];
        while (dphi >  M_PI) dphi -= 2.0 * M_PI;
        while (dphi < -M_PI) dphi += 2.0 * M_PI;
        const double deta = jet_reco_eta[ireco] - jet_truth_eta[itruth];
        const double dr   = std::sqrt(dphi * dphi + deta * deta);
        if (dr >= kMatchDR) continue;
        pairs.push_back({ireco, itruth, static_cast<float>(dr)});
      }
    }
    std::sort(pairs.begin(), pairs.end(), [](const MatchPair& a, const MatchPair& b) { return a.dr < b.dr; });

    std::vector<bool> reco_used(nJetsReco,  false);
    std::vector<bool> truth_used(nJetsTruth, false);

    for (const MatchPair& pair : pairs) {
      if (reco_used[pair.ireco] || truth_used[pair.itruth]) continue;
      reco_used[pair.ireco]   = true;
      truth_used[pair.itruth] = true;

      const float ratio = jet_reco_pt_calib[pair.ireco] / jet_truth_pt[pair.itruth];

      int iptbin = -1;
      for (int ip = 0; ip < n_ptbinjet_truth; ++ip) {
        if (jet_truth_pt[pair.itruth] >= ptbinjet_truth[ip] && jet_truth_pt[pair.itruth] < ptbinjet_truth[ip + 1]) {
          iptbin = ip; break;
        }
      }
      if (iptbin >= 0) {
        h_ptratio[0][iptbin]->Fill(ratio, w_event);
        if (centbin_ev >= 0 && centbin_ev < nCentBins)
          h_ptratio[centbin_ev + 1][iptbin]->Fill(ratio, w_event);
      }

      const int iptfine = (int)(jet_truth_pt[pair.itruth] - kFinePtLo);
      if (iptfine >= 0 && iptfine < kNFineBins) {
        h_ptratio_fine[0][iptfine]->Fill(ratio, w_event);
        if (centbin_ev >= 0 && centbin_ev < nCentBins)
          h_ptratio_fine[centbin_ev + 1][iptfine]->Fill(ratio, w_event);
      }
    }
  }

  TFile* fout = TFile::Open(Form("jer_hists_thread%d.root", thread), "RECREATE");
  for (int ic = 0; ic < kNSel; ++ic)
    for (int ip = 0; ip < n_ptbinjet_truth; ++ip)
      h_ptratio[ic][ip]->Write();
  for (int ic = 0; ic < kNSel; ++ic)
    for (int ip = 0; ip < kNFineBins; ++ip)
      h_ptratio_fine[ic][ip]->Write();
  fout->Close();
  std::cout << "Thread " << thread << " done." << std::endl;
  delete h_vz_ratio;
  delete h_mbd_ratio;
  delete chain;
}

void make_jer_hists(const char* infile = "../TTrees/MC/outree_skimjet_inclusive_merged.root",
                    int nthreads = 8)
{
  if (nthreads < 1) nthreads = 1;

  TFile* ftmp = TFile::Open(infile, "READ");
  if (!ftmp || ftmp->IsZombie()) { std::cerr << "Cannot open " << infile << std::endl; return; }
  TTree* ttmp = static_cast<TTree*>(ftmp->Get("tree"));
  const Long64_t nEntries = ttmp->GetEntries();
  ftmp->Close();
  std::cout << "Total entries: " << nEntries << ", running " << nthreads << " threads." << std::endl;

  const Long64_t chunk = nEntries / nthreads;
  bool any_failed = false;

  for (int i = 0; i < nthreads; ++i) {
    Long64_t start = i * chunk;
    Long64_t end   = (i == nthreads - 1) ? nEntries : (i + 1) * chunk;
    pid_t pid = fork();
    if (pid == 0) {
      jer_thread(infile, start, end, i);
      exit(0);
    } else if (pid < 0) {
      std::cerr << "Fork failed!" << std::endl;
      any_failed = true;
    }
  }

  // wait for all children
  for (int i = 0; i < nthreads; ++i) {
    int status;
    pid_t pid = wait(&status);
    if (pid == -1 || !WIFEXITED(status) || WEXITSTATUS(status) != 0) {
      std::cerr << "A child process failed." << std::endl;
      any_failed = true;
    }
  }

  if (any_failed) { std::cerr << "One or more threads failed." << std::endl; return; }

  // hadd thread outputs
  std::string hadd_cmd = "hadd -f jer_hists.root";
  for (int i = 0; i < nthreads; ++i)
    hadd_cmd += Form(" jer_hists_thread%d.root", i);
  std::cout << "Merging: " << hadd_cmd << std::endl;
  if (gSystem->Exec(hadd_cmd.c_str()) != 0) {
    std::cerr << "hadd failed." << std::endl; return;
  }

  gSystem->Exec("rm -f jer_hists_thread*.root");
  std::cout << "Saved jer_hists.root" << std::endl;
}
