// make_jer_hists_pp.cc
// Reads pp MC skim tree, matches truth-reco jet pairs (deltaR < 0.3),
// fills pT_reco_calib / pT_truth distributions in 1 GeV truth pT bins.
// Both truth and reco jets must have |eta| < 0.7.
// Weights: MC generator weight only. No centrality, calo ET, or vz reweighting.
// Output: jer_hists_pp.root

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
#include "TTree.h"

static const int   kMaxJetTreeBranch = 10000;
static const float kMatchDR          = 0.3f;
static const float kEtaCutJer        = 0.7f;
static const float kVzCutJerPP       = 60.f;
static const int   kNRatioBins       = 120;
static const double kRatioLo         = 0.4;
static const double kRatioHi         = 1.6;
static const int   kNFineBins        = 51;  // 1 GeV bins: [19,20), ..., [69,70)
static const int   kFinePtLo         = 19;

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

static void fill_response_hists(int nJetsReco,
                                const Float_t* jet_reco_pt_calib,
                                const Float_t* jet_reco_eta,
                                const Float_t* jet_reco_phi,
                                int nJetsTruth,
                                const Float_t* jet_truth_pt,
                                const Float_t* jet_truth_eta,
                                const Float_t* jet_truth_phi,
                                double weight,
                                TH1D* h_ptratio_fine[kNFineBins])
{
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
    const int iptfine = (int)(jet_truth_pt[pair.itruth] - kFinePtLo);
    if (iptfine < 0 || iptfine >= kNFineBins) continue;
    const float ratio = jet_reco_pt_calib[pair.ireco] / jet_truth_pt[pair.itruth];
    h_ptratio_fine[iptfine]->Fill(ratio, weight);
  }
}

static void jer_pp_thread(const char* infile, Long64_t start, Long64_t end, int thread)
{
  Float_t  vz = 0.f;
  Double_t weight = 1.;
  Int_t    nJetsReco = 0;
  Float_t  jet_reco_pt_calib[kMaxJetTreeBranch] = {};
  Float_t  jet_reco_eta[kMaxJetTreeBranch] = {};
  Float_t  jet_reco_phi[kMaxJetTreeBranch] = {};
  Int_t    nJetsRecoSub = 0;
  Float_t  jet_reco_sub_pt_calib[kMaxJetTreeBranch] = {};
  Float_t  jet_reco_sub_eta[kMaxJetTreeBranch] = {};
  Float_t  jet_reco_sub_phi[kMaxJetTreeBranch] = {};
  Int_t    nJetsTruth = 0;
  Float_t  jet_truth_pt[kMaxJetTreeBranch] = {};
  Float_t  jet_truth_eta[kMaxJetTreeBranch] = {};
  Float_t  jet_truth_phi[kMaxJetTreeBranch] = {};

  TChain* chain = new TChain("tree");
  chain->Add(infile);
  chain->SetBranchAddress("vz", &vz);
  chain->SetBranchAddress("weight", &weight);
  chain->SetBranchAddress("nJetsReco", &nJetsReco);
  chain->SetBranchAddress("jet_reco_pt_calib", jet_reco_pt_calib);
  chain->SetBranchAddress("jet_reco_eta", jet_reco_eta);
  chain->SetBranchAddress("jet_reco_phi", jet_reco_phi);
  chain->SetBranchAddress("nJetsRecoSub", &nJetsRecoSub);
  chain->SetBranchAddress("jet_reco_sub_pt_calib", jet_reco_sub_pt_calib);
  chain->SetBranchAddress("jet_reco_sub_eta", jet_reco_sub_eta);
  chain->SetBranchAddress("jet_reco_sub_phi", jet_reco_sub_phi);
  chain->SetBranchAddress("nJetsTruth", &nJetsTruth);
  chain->SetBranchAddress("jet_truth_pt", jet_truth_pt);
  chain->SetBranchAddress("jet_truth_eta", jet_truth_eta);
  chain->SetBranchAddress("jet_truth_phi", jet_truth_phi);

  TH1D* h_ptratio_fine[kNFineBins] = {};
  TH1D* h_ptratio_fine_sub[kNFineBins] = {};
  for (int ip = 0; ip < kNFineBins; ++ip) {
    h_ptratio_fine[ip] = new TH1D(
      Form("h_ptratio_fine_pp_pt%d", kFinePtLo + ip),
      ";p_{T}^{reco,calib,no UE} / p_{T}^{truth};counts",
      kNRatioBins, kRatioLo, kRatioHi);
    h_ptratio_fine[ip]->Sumw2();
    h_ptratio_fine_sub[ip] = new TH1D(
      Form("h_ptratio_fine_pp_sub_pt%d", kFinePtLo + ip),
      ";p_{T}^{reco,calib,UE sub} / p_{T}^{truth};counts",
      kNRatioBins, kRatioLo, kRatioHi);
    h_ptratio_fine_sub[ip]->Sumw2();
  }

  const Long64_t nEntries = chain->GetEntries();
  if (end < 0 || end > nEntries) end = nEntries;

  for (Long64_t iev = start; iev < end; ++iev) {
    if ((iev - start) % 500000 == 0)
      std::cout << "  thread " << thread << ": " << (iev - start) << "/" << (end - start) << std::endl;
    chain->GetEntry(iev);

    if (std::abs(vz) >= kVzCutJerPP) continue;

    fill_response_hists(nJetsReco, jet_reco_pt_calib, jet_reco_eta, jet_reco_phi,
                        nJetsTruth, jet_truth_pt, jet_truth_eta, jet_truth_phi,
                        weight, h_ptratio_fine);
    fill_response_hists(nJetsRecoSub, jet_reco_sub_pt_calib, jet_reco_sub_eta, jet_reco_sub_phi,
                        nJetsTruth, jet_truth_pt, jet_truth_eta, jet_truth_phi,
                        weight, h_ptratio_fine_sub);
  }

  TFile* fout = TFile::Open(Form("jer_hists_pp_thread%d.root", thread), "RECREATE");
  for (int ip = 0; ip < kNFineBins; ++ip) {
    h_ptratio_fine[ip]->Write();
    h_ptratio_fine_sub[ip]->Write();
  }
  fout->Close();
  std::cout << "Thread " << thread << " done." << std::endl;
}

void make_jer_hists_pp(const char* infile = "/sphenix/user/jpark4/Analysis/Oxygen/sPHENIX-OxygenAnalysis/TTrees/ppMC/outree_skimjet_thisana_inclusive_jet_merged.root",int nthreads = 8)
{
  if (nthreads < 1) nthreads = 1;

  TFile* ftmp = TFile::Open(infile, "READ");
  if (!ftmp || ftmp->IsZombie()) {
    std::cerr << "Cannot open " << infile << std::endl;
    return;
  }
  TTree* ttmp = static_cast<TTree*>(ftmp->Get("tree"));
  if (!ttmp) {
    std::cerr << "Cannot find tree in " << infile << std::endl;
    ftmp->Close();
    return;
  }
  const Long64_t nEntries = ttmp->GetEntries();
  ftmp->Close();
  std::cout << "Total entries: " << nEntries << ", running " << nthreads << " threads." << std::endl;

  const Long64_t chunk = nEntries / nthreads;
  bool any_failed = false;

  for (int i = 0; i < nthreads; ++i) {
    const Long64_t start = i * chunk;
    const Long64_t end = (i == nthreads - 1) ? nEntries : (i + 1) * chunk;
    pid_t pid = fork();
    if (pid == 0) {
      jer_pp_thread(infile, start, end, i);
      exit(0);
    } else if (pid < 0) {
      std::cerr << "Fork failed!" << std::endl;
      any_failed = true;
    }
  }

  for (int i = 0; i < nthreads; ++i) {
    int status;
    pid_t pid = wait(&status);
    if (pid == -1 || !WIFEXITED(status) || WEXITSTATUS(status) != 0) {
      std::cerr << "A child process failed." << std::endl;
      any_failed = true;
    }
  }

  if (any_failed) {
    std::cerr << "One or more threads failed." << std::endl;
    return;
  }

  std::string hadd_cmd = "hadd -f jer_hists_pp.root";
  for (int i = 0; i < nthreads; ++i)
    hadd_cmd += Form(" jer_hists_pp_thread%d.root", i);
  std::cout << "Merging: " << hadd_cmd << std::endl;
  if (gSystem->Exec(hadd_cmd.c_str()) != 0) {
    std::cerr << "hadd failed." << std::endl;
    return;
  }

  gSystem->mkdir("plots_jer_pp", true);
  gSystem->Exec("rm -f jer_hists_pp_thread*.root");
  std::cout << "Saved jer_hists_pp.root" << std::endl;
}
