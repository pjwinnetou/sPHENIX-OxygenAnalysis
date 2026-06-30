// make_jes_hists.C
// Fork-parallel: fills pT_raw/pT_truth distributions in 1 GeV uncalib reco-pT bins.
// Matching: nearest truth jet with |delta-phi| < 0.3, both |eta| < 1.1.
// Weighting: MC generator weight only.
// Three vz categories filled simultaneously:
//   |vz|<60 cm, |vz|<100 cm, and no-vertex (vz < -990 cm sentinel).
// Output: jes_hists.root

#include <algorithm>
#include <cmath>
#include <iostream>
#include <vector>

#include <sys/wait.h>
#include <unistd.h>

#include "TFile.h"
#include "TH1D.h"
#include "TSystem.h"
#include "TTree.h"

static const char* const kInFile   = "../../../TTrees/ppMC/outree_skimjet_inclusive_jet_merged_notrim.root";
static const char* const kRwFile   = "input_zvertexreweight_0mrad.root";
static const int    kMaxJets       = 300;
static const float  kEtaCut        = 1.1f;
static const float  kMatchDR       = 0.3f;
static const float  kVzCut60       = 60.f;
static const float  kVzCut100      = 100.f;
static const float  kVzNoVtx      = -990.f;  // sentinel: no reconstructed vertex
static const int    kNJESBins      = 95;   // 1 GeV bins: [5,6) … [99,100)
static const int    kJESPtLo       = 5;
static const int    kNRatioBins    = 200;
static const double kRatioLo       = 0.0;
static const double kRatioHi       = 2.0;

struct MatchPair
{
  int ireco  = -1;
  int itruth = -1;
  float dr   = 999.;
};

// -------------------------------------------------------------------------
static float deltaR(float eta1, float phi1, float eta2, float phi2)
{
  float deta = eta1 - eta2;
  float dphi = phi1 - phi2;
  while (dphi >  M_PI) dphi -= 2.f * M_PI;
  while (dphi < -M_PI) dphi += 2.f * M_PI;
  return std::sqrt(deta * deta + dphi * dphi);
}

// -------------------------------------------------------------------------
static void run_worker(Long64_t entry_start, Long64_t entry_end, int worker)
{
  // Load 0mrad truth-vz reweight histogram
  TH1D* hrw = nullptr;
  {
    TFile* frw = TFile::Open(kRwFile, "READ");
    if (!frw || frw->IsZombie()) {
      std::cerr << "Worker " << worker << ": cannot open " << kRwFile << "\n"; _exit(1);
    }
    hrw = static_cast<TH1D*>(frw->Get("h_zvertex_reweight")->Clone(Form("hrw_%d", worker)));
    hrw->SetDirectory(nullptr);
    frw->Close();
  }

  TFile* fin = TFile::Open(kInFile, "READ");
  if (!fin || fin->IsZombie()) {
    std::cerr << "Worker " << worker << ": cannot open input\n"; _exit(1);
  }
  TTree* tree = static_cast<TTree*>(fin->Get("tree"));
  if (!tree) { std::cerr << "Worker " << worker << ": no tree\n"; _exit(1); }

  Float_t  jet_reco_pt [kMaxJets] = {};
  Float_t  jet_reco_eta[kMaxJets] = {};
  Float_t  jet_reco_phi[kMaxJets] = {};
  Int_t    nJetsReco               = 0;
  Float_t  jet_truth_pt [kMaxJets] = {};
  Float_t  jet_truth_eta[kMaxJets] = {};
  Float_t  jet_truth_phi[kMaxJets] = {};
  Int_t    nJetsTruth              = 0;
  Double_t weight                  = 1.0;
  Float_t  vz                      = 0.f;
  Float_t  truthvz                 = 0.f;

  tree->SetBranchStatus("*",              0);
  tree->SetBranchStatus("nJetsReco",      1); tree->SetBranchAddress("nJetsReco",      &nJetsReco);
  tree->SetBranchStatus("jet_reco_pt",    1); tree->SetBranchAddress("jet_reco_pt",    jet_reco_pt);
  tree->SetBranchStatus("jet_reco_eta",   1); tree->SetBranchAddress("jet_reco_eta",   jet_reco_eta);
  tree->SetBranchStatus("jet_reco_phi",   1); tree->SetBranchAddress("jet_reco_phi",   jet_reco_phi);
  tree->SetBranchStatus("nJetsTruth",     1); tree->SetBranchAddress("nJetsTruth",     &nJetsTruth);
  tree->SetBranchStatus("jet_truth_pt",   1); tree->SetBranchAddress("jet_truth_pt",   jet_truth_pt);
  tree->SetBranchStatus("jet_truth_eta",  1); tree->SetBranchAddress("jet_truth_eta",  jet_truth_eta);
  tree->SetBranchStatus("jet_truth_phi",  1); tree->SetBranchAddress("jet_truth_phi",  jet_truth_phi);
  tree->SetBranchStatus("weight",         1); tree->SetBranchAddress("weight",         &weight);
  tree->SetBranchStatus("vz",             1); tree->SetBranchAddress("vz",             &vz);
  tree->SetBranchStatus("truthvz",        1); tree->SetBranchAddress("truthvz",        &truthvz);

  // Two sets binned in reco pT: |vz|<60 and |vz|<100
  TH1D* h60 [kNJESBins] = {};
  TH1D* h100[kNJESBins] = {};
  // No-vertex set binned in reco pT (vz < -990 sentinel)
  TH1D* hnovtx[kNJESBins] = {};
  // Two sets binned in truth pT: |vz|<60 and |vz|<100
  TH1D* ht60 [kNJESBins] = {};
  TH1D* ht100[kNJESBins] = {};
  for (int ip = 0; ip < kNJESBins; ++ip) {
    h60[ip] = new TH1D(Form("h_jes_pt%d",      kJESPtLo + ip),
                       ";p_{T}^{reco raw} / p_{T}^{truth};Weighted counts",
                       kNRatioBins, kRatioLo, kRatioHi);
    h60[ip]->Sumw2(); h60[ip]->SetDirectory(nullptr);

    h100[ip] = new TH1D(Form("h_jes_vz100_pt%d", kJESPtLo + ip),
                        ";p_{T}^{reco raw} / p_{T}^{truth};Weighted counts",
                        kNRatioBins, kRatioLo, kRatioHi);
    h100[ip]->Sumw2(); h100[ip]->SetDirectory(nullptr);

    hnovtx[ip] = new TH1D(Form("h_jes_novtx_pt%d", kJESPtLo + ip),
                          ";p_{T}^{reco raw} / p_{T}^{truth};Weighted counts",
                          kNRatioBins, kRatioLo, kRatioHi);
    hnovtx[ip]->Sumw2(); hnovtx[ip]->SetDirectory(nullptr);

    ht60[ip] = new TH1D(Form("h_jes_truth_pt%d", kJESPtLo + ip),
                        ";p_{T}^{reco raw} / p_{T}^{truth};Weighted counts",
                        kNRatioBins, kRatioLo, kRatioHi);
    ht60[ip]->Sumw2(); ht60[ip]->SetDirectory(nullptr);

    ht100[ip] = new TH1D(Form("h_jes_truth_vz100_pt%d", kJESPtLo + ip),
                         ";p_{T}^{reco raw} / p_{T}^{truth};Weighted counts",
                         kNRatioBins, kRatioLo, kRatioHi);
    ht100[ip]->Sumw2(); ht100[ip]->SetDirectory(nullptr);
  }

  for (Long64_t i = entry_start; i < entry_end; ++i) {
    if ((i - entry_start) % 2000000 == 0)
      std::cout << "  worker " << worker << ": " << (i - entry_start)
                << " / " << (entry_end - entry_start) << "\n";
    tree->GetEntry(i);

    const bool  no_vtx = (vz < kVzNoVtx);
    const float absVz  = std::abs(vz);
    if (!no_vtx && absVz >= kVzCut100) continue;

    const double vzw    = hrw->GetBinContent(hrw->FindBin(static_cast<double>(truthvz)));
    const double totalw = weight * vzw;

    // Sorted greedy matching (same logic as makeunfolding.cc)
    const int nR = std::min(nJetsReco,  kMaxJets);
    const int nT = std::min(nJetsTruth, kMaxJets);

    std::vector<MatchPair> pairs;
    pairs.reserve(nR * nT);
    for (int ireco = 0; ireco < nR; ++ireco) {
      if (std::abs(jet_reco_eta[ireco]) >= kEtaCut) continue;
      if (jet_reco_pt[ireco] <= 0.f) continue;
      for (int itruth = 0; itruth < nT; ++itruth) {
        if (std::abs(jet_truth_eta[itruth]) >= 1.1f) continue;
        if (jet_truth_pt[itruth] <= 0.f) continue;
        double dphi = jet_reco_phi[ireco] - jet_truth_phi[itruth];
        while (dphi >  M_PI) dphi -= 2.0 * M_PI;
        while (dphi < -M_PI) dphi += 2.0 * M_PI;
        const double absDphi = std::abs(dphi);
        if (absDphi >= kMatchDR) continue;
        pairs.push_back({ireco, itruth, static_cast<float>(absDphi)});
      }
    }
    std::sort(pairs.begin(), pairs.end(), [](const MatchPair& a, const MatchPair& b) { return a.dr < b.dr; });

    std::vector<bool> reco_used(nR,  false);
    std::vector<bool> truth_used(nT, false);

    for (const MatchPair& pair : pairs) {
      if (reco_used[pair.ireco] || truth_used[pair.itruth]) continue;
      reco_used[pair.ireco]   = true;
      truth_used[pair.itruth] = true;

      const double ratio = static_cast<double>(jet_reco_pt[pair.ireco])
                         / static_cast<double>(jet_truth_pt[pair.itruth]);

      // reco-pt binned
      const int ipt_r = static_cast<int>(jet_reco_pt[pair.ireco]) - kJESPtLo;
      if (ipt_r >= 0 && ipt_r < kNJESBins) {
        if (no_vtx) {
          hnovtx[ipt_r]->Fill(ratio, totalw);
        } else {
          if (absVz < kVzCut60) h60[ipt_r]->Fill(ratio, totalw);
          h100[ipt_r]->Fill(ratio, totalw);
        }
      }

      // truth-pt binned (valid vertex only)
      if (!no_vtx) {
        const int ipt_t = static_cast<int>(jet_truth_pt[pair.itruth]) - kJESPtLo;
        if (ipt_t >= 0 && ipt_t < kNJESBins) {
          if (absVz < kVzCut60) ht60[ipt_t]->Fill(ratio, totalw);
          ht100[ipt_t]->Fill(ratio, totalw);
        }
      }
    }
  }

  fin->Close();

  TFile* fout = TFile::Open(Form("jes_worker%d.root", worker), "RECREATE");
  if (!fout || fout->IsZombie()) { _exit(1); }
  for (int ip = 0; ip < kNJESBins; ++ip) {
    h60   [ip]->Write();
    h100  [ip]->Write();
    hnovtx[ip]->Write();
    ht60  [ip]->Write();
    ht100 [ip]->Write();
  }
  fout->Close();

  _exit(0);
}

// -------------------------------------------------------------------------
void make_jes_hists(int nworkers = 8)
{
  TFile* ftmp = TFile::Open(kInFile, "READ");
  if (!ftmp || ftmp->IsZombie()) { std::cerr << "Cannot open input tree\n"; return; }
  TTree* ttmp = static_cast<TTree*>(ftmp->Get("tree"));
  if (!ttmp) { std::cerr << "Cannot find tree\n"; ftmp->Close(); return; }
  const Long64_t nentries = ttmp->GetEntries();
  ftmp->Close();

  std::cout << "make_jes_hists: " << nentries << " entries, " << nworkers << " workers\n";

  const Long64_t chunk = (nentries + nworkers - 1) / nworkers;
  std::vector<pid_t> pids;

  for (int w = 0; w < nworkers; ++w) {
    const Long64_t start = w * chunk;
    const Long64_t end   = std::min(nentries, start + chunk);
    if (start >= nentries) break;
    const pid_t pid = fork();
    if (pid == 0) {
      run_worker(start, end, w);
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
  if (!all_ok) { std::cerr << "Some workers failed, aborting\n"; return; }

  // Merge worker files
  TH1D* merged60   [kNJESBins] = {};
  TH1D* merged100  [kNJESBins] = {};
  TH1D* mergednovtx[kNJESBins] = {};
  TH1D* mergedt60  [kNJESBins] = {};
  TH1D* mergedt100 [kNJESBins] = {};

  auto merge1 = [&](TH1D** dest, TFile* fw, const char* hname, int ip) {
    TH1D* hh = static_cast<TH1D*>(fw->Get(hname));
    if (!hh) return;
    if (!dest[ip]) { dest[ip] = static_cast<TH1D*>(hh->Clone(hname)); dest[ip]->SetDirectory(nullptr); }
    else           dest[ip]->Add(hh);
  };

  for (int w = 0; w < (int)pids.size(); ++w) {
    TFile* fw = TFile::Open(Form("jes_worker%d.root", w), "READ");
    if (!fw || fw->IsZombie()) {
      std::cerr << "Cannot open worker file " << w << "\n"; continue;
    }
    for (int ip = 0; ip < kNJESBins; ++ip) {
      merge1(merged60,    fw, Form("h_jes_pt%d",              kJESPtLo + ip), ip);
      merge1(merged100,   fw, Form("h_jes_vz100_pt%d",        kJESPtLo + ip), ip);
      merge1(mergednovtx, fw, Form("h_jes_novtx_pt%d",        kJESPtLo + ip), ip);
      merge1(mergedt60,   fw, Form("h_jes_truth_pt%d",        kJESPtLo + ip), ip);
      merge1(mergedt100,  fw, Form("h_jes_truth_vz100_pt%d",  kJESPtLo + ip), ip);
    }
    fw->Close();
    gSystem->Unlink(Form("jes_worker%d.root", w));
  }

  TFile* fout = TFile::Open("jes_hists.root", "RECREATE");
  if (!fout || fout->IsZombie()) { std::cerr << "Cannot create jes_hists.root\n"; return; }
  for (int ip = 0; ip < kNJESBins; ++ip) {
    if (merged60   [ip]) merged60   [ip]->Write();
    if (merged100  [ip]) merged100  [ip]->Write();
    if (mergednovtx[ip]) mergednovtx[ip]->Write();
    if (mergedt60  [ip]) mergedt60  [ip]->Write();
    if (mergedt100 [ip]) mergedt100 [ip]->Write();
  }
  fout->Close();

  std::cout << "make_jes_hists: done -> jes_hists.root\n";
}
