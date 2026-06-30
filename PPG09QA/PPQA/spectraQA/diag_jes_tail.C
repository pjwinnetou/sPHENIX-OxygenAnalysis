// diag_jes_tail.C
// Investigate the high-ratio tail in the reco-pt-binned JES distribution.
// Focuses on reco pT in [60,61) GeV (the pt60 bin).
// Separates "core" (ratio < 1.4) vs "tail" (ratio > 1.4) and compares:
//   - matched truth pT
//   - match deltaR
//   - reco jet |eta|
//   - truth jet |eta|
// Output: plots_jes/diag_tail_pt60.pdf (multi-page)

#include <algorithm>
#include <cmath>
#include <iostream>
#include <vector>
#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TTree.h"

static const char* const kInFile  = "../../../TTrees/ppMC/outree_skimjet_inclusive_jet_merged_notrim.root";
static const int   kMaxJets       = 300;
static const float kEtaCut        = 1.1f;
static const float kMatchDR       = 0.3f;
static const float kVzCut60       = 60.f;
static const int   kDiagPtLo      = 60;   // reco pT bin under investigation
static const float kTailCut       = 1.25f; // ratio threshold separating core vs tail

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

void diag_jes_tail()
{
  gStyle->SetOptStat(0);
  gStyle->SetOptTitle(0);
  gSystem->mkdir("plots_jes", true);

  TFile* fin = TFile::Open(kInFile, "READ");
  if (!fin || fin->IsZombie()) { std::cerr << "Cannot open input\n"; return; }
  TTree* tree = static_cast<TTree*>(fin->Get("tree"));
  if (!tree) { std::cerr << "No tree\n"; return; }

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

  tree->SetBranchStatus("*",             0);
  tree->SetBranchStatus("nJetsReco",     1); tree->SetBranchAddress("nJetsReco",     &nJetsReco);
  tree->SetBranchStatus("jet_reco_pt",   1); tree->SetBranchAddress("jet_reco_pt",   jet_reco_pt);
  tree->SetBranchStatus("jet_reco_eta",  1); tree->SetBranchAddress("jet_reco_eta",  jet_reco_eta);
  tree->SetBranchStatus("jet_reco_phi",  1); tree->SetBranchAddress("jet_reco_phi",  jet_reco_phi);
  tree->SetBranchStatus("nJetsTruth",    1); tree->SetBranchAddress("nJetsTruth",    &nJetsTruth);
  tree->SetBranchStatus("jet_truth_pt",  1); tree->SetBranchAddress("jet_truth_pt",  jet_truth_pt);
  tree->SetBranchStatus("jet_truth_eta", 1); tree->SetBranchAddress("jet_truth_eta", jet_truth_eta);
  tree->SetBranchStatus("jet_truth_phi", 1); tree->SetBranchAddress("jet_truth_phi", jet_truth_phi);
  tree->SetBranchStatus("weight",        1); tree->SetBranchAddress("weight",        &weight);
  tree->SetBranchStatus("vz",            1); tree->SetBranchAddress("vz",            &vz);

  // Core histograms
  TH1D* hc_truthpt = new TH1D("hc_truthpt", ";p_{T}^{truth} [GeV];Weighted counts", 100, 0, 100);
  TH1D* hc_dr      = new TH1D("hc_dr",      ";#DeltaR (match);Weighted counts",     60,  0, 0.3);
  TH1D* hc_recoeta = new TH1D("hc_recoeta", ";|#eta^{reco}|;Weighted counts",       44,  0, 1.1);
  TH1D* hc_trutheta= new TH1D("hc_trutheta",";|#eta^{truth}|;Weighted counts",      44,  0, 1.1);

  // Tail histograms
  TH1D* ht_truthpt = new TH1D("ht_truthpt", ";p_{T}^{truth} [GeV];Weighted counts", 100, 0, 100);
  TH1D* ht_dr      = new TH1D("ht_dr",      ";#DeltaR (match);Weighted counts",     60,  0, 0.3);
  TH1D* ht_recoeta = new TH1D("ht_recoeta", ";|#eta^{reco}|;Weighted counts",       44,  0, 1.1);
  TH1D* ht_trutheta= new TH1D("ht_trutheta",";|#eta^{truth}|;Weighted counts",      44,  0, 1.1);

  for (auto* h : {hc_truthpt,hc_dr,hc_recoeta,hc_trutheta,
                  ht_truthpt,ht_dr,ht_recoeta,ht_trutheta})
    { h->Sumw2(); h->SetDirectory(nullptr); }

  const Long64_t nentries = tree->GetEntries();
  for (Long64_t i = 0; i < nentries; ++i) {
    if (i % 5000000 == 0) std::cout << "  " << i << " / " << nentries << "\n";
    tree->GetEntry(i);
    if (std::abs(vz) >= kVzCut60) continue;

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
        const double deta = jet_reco_eta[ireco] - jet_truth_eta[itruth];
        const double dr   = std::sqrt(dphi * dphi + deta * deta);
        if (dr >= kMatchDR) continue;
        pairs.push_back({ireco, itruth, static_cast<float>(dr)});
      }
    }
    std::sort(pairs.begin(), pairs.end(), [](const MatchPair& a, const MatchPair& b) { return a.dr < b.dr; });
    std::vector<bool> reco_used(nR,  false);
    std::vector<bool> truth_used(nT, false);

    for (const MatchPair& pair : pairs) {
      if (reco_used[pair.ireco] || truth_used[pair.itruth]) continue;
      reco_used[pair.ireco]   = true;
      truth_used[pair.itruth] = true;

      if (static_cast<int>(jet_reco_pt[pair.ireco]) != kDiagPtLo) continue;  // only [60,61)

      const double ratio = jet_reco_pt[pair.ireco] / jet_truth_pt[pair.itruth];
      const bool   tail  = ratio > kTailCut;

      TH1D** htp  = tail ? &ht_truthpt  : &hc_truthpt;
      TH1D** hdr  = tail ? &ht_dr       : &hc_dr;
      TH1D** hre  = tail ? &ht_recoeta  : &hc_recoeta;
      TH1D** hte  = tail ? &ht_trutheta : &hc_trutheta;

      (*htp)->Fill(jet_truth_pt[pair.itruth],            weight);
      (*hdr)->Fill(pair.dr,                              weight);
      (*hre)->Fill(std::abs(jet_reco_eta[pair.ireco]),   weight);
      (*hte)->Fill(std::abs(jet_truth_eta[pair.itruth]), weight);
    }
  }
  fin->Close();

  // ---- draw ----
  auto draw2 = [](const char* fname, TH1D* hcore, TH1D* htail,
                  const char* xtitle, const char* extra = "") {
    // Normalize each to unit area for shape comparison
    if (hcore->Integral() > 0) hcore->Scale(1.0 / hcore->Integral());
    if (htail ->Integral() > 0) htail ->Scale(1.0 / htail ->Integral());

    TCanvas* c = new TCanvas(fname, fname, 700, 600);
    c->SetLeftMargin(0.13); c->SetBottomMargin(0.13);
    c->SetTopMargin(0.06);  c->SetRightMargin(0.05);

    hcore->SetLineColor(kBlue + 1); hcore->SetLineWidth(2); hcore->SetFillStyle(0);
    htail ->SetLineColor(kRed  + 1); htail ->SetLineWidth(2); htail ->SetFillStyle(0);

    const double ymax = std::max(hcore->GetMaximum(), htail->GetMaximum()) * 1.5;
    hcore->SetMaximum(ymax); hcore->SetMinimum(0);
    hcore->GetXaxis()->SetTitle(xtitle);
    hcore->GetYaxis()->SetTitle("Normalised");
    hcore->GetXaxis()->CenterTitle(); hcore->GetYaxis()->CenterTitle();
    hcore->GetXaxis()->SetTitleSize(0.045); hcore->GetYaxis()->SetTitleSize(0.045);
    hcore->Draw("HIST");
    htail ->Draw("HIST same");

    TLegend* leg = new TLegend(0.55, 0.75, 0.92, 0.88);
    leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.033);
    leg->AddEntry(hcore, Form("core (ratio < %.1f)", kTailCut), "l");
    leg->AddEntry(htail, Form("tail (ratio > %.1f)", kTailCut), "l");
    leg->Draw();

    // labels
    TLatex lat; lat.SetNDC(); lat.SetTextSize(0.034);
    lat.DrawLatex(0.15, 0.88, "#it{#bf{sPHENIX}} Internal");
    lat.DrawLatex(0.15, 0.83, Form("p_{T}^{reco raw} #in [%d,%d) GeV  %s", kDiagPtLo, kDiagPtLo+1, extra));

    c->SaveAs(fname);
    std::cout << "Saved " << fname << "\n";
    delete c;
  };

  draw2("plots_jes/diag_tail_pt60_truthpt.pdf",  hc_truthpt,  ht_truthpt,
        "p_{T}^{truth} of matched jet [GeV]");
  draw2("plots_jes/diag_tail_pt60_dr.pdf",       hc_dr,       ht_dr,
        "#DeltaR (reco-truth match)");
  draw2("plots_jes/diag_tail_pt60_recoeta.pdf",  hc_recoeta,  ht_recoeta,
        "|#eta^{reco jet}|");
  draw2("plots_jes/diag_tail_pt60_trutheta.pdf", hc_trutheta, ht_trutheta,
        "|#eta^{truth jet}|");

  std::cout << "Core entries: " << hc_truthpt->GetEntries()
            << "  Tail entries: " << ht_truthpt->GetEntries() << "\n";
}
