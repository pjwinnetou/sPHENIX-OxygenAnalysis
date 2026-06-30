// investigate_tails.C
// Deep investigation of the high-ratio tail (reco-binned) and low-ratio tail (truth-binned)
// for pT bin [60,61) GeV.
// Questions:
//   1. Is the matched DR small (genuine close pair) or large (border fake)?
//   2. What is the truth pT of the matched partner?
//   3. Is there a better truth jet being missed (outside DR=0.3 but closer in pT)?
//   4. How many jets are in the event for tail vs core?
//   5. Are the two tails the SAME events?

#include <algorithm>
#include <cmath>
#include <iostream>
#include <vector>

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TTree.h"

static const char* const kInFile = "../../../TTrees/ppMC/outree_skimjet_inclusive_jet_merged_notrim.root";
static const int   kMaxJets  = 300;
static const float kEtaCut   = 1.1f;
static const float kMatchDR  = 0.3f;
static const float kVzCut    = 60.f;
static const int   kDiagPt   = 60;
static const float kHiCut    = 1.25f;  // reco-binned high tail
static const float kLoCut    = 0.3f;   // truth-binned low tail

struct MatchPair { int ireco = -1; int itruth = -1; float dr = 999.; };

void investigate_tails()
{
  gStyle->SetOptStat(0); gStyle->SetOptTitle(0);
  gSystem->mkdir("plots_jes", true);

  TFile* fin = TFile::Open(kInFile, "READ");
  TTree* tree = static_cast<TTree*>(fin->Get("tree"));

  Float_t  jet_reco_pt [kMaxJets]={}, jet_reco_eta[kMaxJets]={}, jet_reco_phi[kMaxJets]={};
  Float_t  jet_truth_pt[kMaxJets]={}, jet_truth_eta[kMaxJets]={}, jet_truth_phi[kMaxJets]={};
  Int_t    nJetsReco=0, nJetsTruth=0;
  Double_t weight=1.; Float_t vz=0.;

  tree->SetBranchStatus("*",0);
  tree->SetBranchStatus("nJetsReco",1);     tree->SetBranchAddress("nJetsReco",     &nJetsReco);
  tree->SetBranchStatus("jet_reco_pt",1);   tree->SetBranchAddress("jet_reco_pt",   jet_reco_pt);
  tree->SetBranchStatus("jet_reco_eta",1);  tree->SetBranchAddress("jet_reco_eta",  jet_reco_eta);
  tree->SetBranchStatus("jet_reco_phi",1);  tree->SetBranchAddress("jet_reco_phi",  jet_reco_phi);
  tree->SetBranchStatus("nJetsTruth",1);    tree->SetBranchAddress("nJetsTruth",    &nJetsTruth);
  tree->SetBranchStatus("jet_truth_pt",1);  tree->SetBranchAddress("jet_truth_pt",  jet_truth_pt);
  tree->SetBranchStatus("jet_truth_eta",1); tree->SetBranchAddress("jet_truth_eta", jet_truth_eta);
  tree->SetBranchStatus("jet_truth_phi",1); tree->SetBranchAddress("jet_truth_phi", jet_truth_phi);
  tree->SetBranchStatus("weight",1);        tree->SetBranchAddress("weight",        &weight);
  tree->SetBranchStatus("vz",1);            tree->SetBranchAddress("vz",            &vz);

  // --- Reco-binned: high tail ---
  TH1D* hr_dr       = new TH1D("hr_dr",    ";Match #DeltaR;norm",             30, 0, 0.3);
  TH1D* hr_truthpt  = new TH1D("hr_tpt",   ";p_{T}^{truth} matched [GeV];norm",100,0,100);
  TH1D* hr_njreco   = new TH1D("hr_njr",   ";N_{jets}^{reco} in event;norm",  15, 0, 15);
  TH1D* hr_njtruth  = new TH1D("hr_njt",   ";N_{jets}^{truth} in event;norm", 15, 0, 15);
  TH1D* hr_bestdr   = new TH1D("hr_bdr",   ";Nearest other truth #DeltaR (p_{T}>30 GeV, excl matched);norm", 64, 0, 3.2);
  // reco-core
  TH1D* hrc_dr      = new TH1D("hrc_dr",   ";Match #DeltaR;norm",             30, 0, 0.3);
  TH1D* hrc_truthpt = new TH1D("hrc_tpt",  ";p_{T}^{truth} matched [GeV];norm",100,0,100);
  TH1D* hrc_njreco  = new TH1D("hrc_njr",  ";N_{jets}^{reco} in event;norm",  15, 0, 15);
  TH1D* hrc_njtruth = new TH1D("hrc_njt",  ";N_{jets}^{truth} in event;norm", 15, 0, 15);
  TH1D* hrc_bestdr  = new TH1D("hrc_bdr",  ";Nearest other truth #DeltaR (p_{T}>30 GeV, excl matched);norm", 64, 0, 3.2);

  // --- Truth-binned: low tail ---
  TH1D* ht_dr       = new TH1D("ht_dr",    ";Match #DeltaR;norm",             30, 0, 0.3);
  TH1D* ht_recopt   = new TH1D("ht_rpt",   ";p_{T}^{reco} matched [GeV];norm",100,0,100);
  TH1D* ht_njreco   = new TH1D("ht_njr",   ";N_{jets}^{reco} in event;norm",  15, 0, 15);
  TH1D* ht_njtruth  = new TH1D("ht_njt",   ";N_{jets}^{truth} in event;norm", 15, 0, 15);
  TH1D* ht_bestdr   = new TH1D("ht_bdr",   ";Nearest other reco #DeltaR (p_{T}>30 GeV, excl matched);norm",  64, 0, 3.2);
  // truth-core
  TH1D* htc_dr      = new TH1D("htc_dr",   ";Match #DeltaR;norm",             30, 0, 0.3);
  TH1D* htc_recopt  = new TH1D("htc_rpt",  ";p_{T}^{reco} matched [GeV];norm",100,0,100);
  TH1D* htc_njreco  = new TH1D("htc_njr",  ";N_{jets}^{reco} in event;norm",  15, 0, 15);
  TH1D* htc_njtruth = new TH1D("htc_njt",  ";N_{jets}^{truth} in event;norm", 15, 0, 15);
  TH1D* htc_bestdr  = new TH1D("htc_bdr",  ";Nearest other reco #DeltaR (p_{T}>30 GeV, excl matched);norm",  64, 0, 3.2);

  for (auto* h : {hr_dr,hr_truthpt,hr_njreco,hr_njtruth,hr_bestdr,
                  hrc_dr,hrc_truthpt,hrc_njreco,hrc_njtruth,hrc_bestdr,
                  ht_dr,ht_recopt,ht_njreco,ht_njtruth,ht_bestdr,
                  htc_dr,htc_recopt,htc_njreco,htc_njtruth,htc_bestdr})
    { h->Sumw2(); h->SetDirectory(nullptr); }

  Long64_t nentries = tree->GetEntries();
  for (Long64_t i = 0; i < nentries; ++i) {
    if (i % 5000000 == 0) std::cout << i << "/" << nentries << "\n";
    tree->GetEntry(i);
    if (std::abs(vz) >= kVzCut) continue;

    const int nR = std::min(nJetsReco,  kMaxJets);
    const int nT = std::min(nJetsTruth, kMaxJets);

    // Build sorted greedy pairs
    std::vector<MatchPair> pairs;
    pairs.reserve(nR * nT);
    for (int ir = 0; ir < nR; ++ir) {
      if (std::abs(jet_reco_eta[ir]) >= kEtaCut) continue;
      if (jet_reco_pt[ir] <= 0.f) continue;
      for (int it = 0; it < nT; ++it) {
        if (std::abs(jet_truth_eta[it]) >= 1.1f) continue;
        if (jet_truth_pt[it] <= 0.f) continue;
        double dphi = jet_reco_phi[ir] - jet_truth_phi[it];
        while (dphi >  M_PI) dphi -= 2.0*M_PI;
        while (dphi < -M_PI) dphi += 2.0*M_PI;
        const double dr = std::sqrt(dphi*dphi + (jet_reco_eta[ir]-jet_truth_eta[it])*(jet_reco_eta[ir]-jet_truth_eta[it]));
        if (dr >= kMatchDR) continue;
        pairs.push_back({ir, it, (float)dr});
      }
    }
    std::sort(pairs.begin(), pairs.end(), [](const MatchPair& a, const MatchPair& b){ return a.dr < b.dr; });
    std::vector<bool> reco_used(nR, false), truth_used(nT, false);

    for (const MatchPair& p : pairs) {
      if (reco_used[p.ireco] || truth_used[p.itruth]) continue;
      reco_used[p.ireco] = true; truth_used[p.itruth] = true;

      const double ratio = jet_reco_pt[p.ireco] / jet_truth_pt[p.itruth];

      // --- Reco-binned: pt in [60,61) ---
      if (static_cast<int>(jet_reco_pt[p.ireco]) == kDiagPt) {
        // find nearest HIGH-pT truth jet excluding the matched partner
        // (answers: is there a real partner just outside DR=0.3?)
        float nearest_dr = 999.f;
        for (int it = 0; it < nT; ++it) {
          if (it == p.itruth) continue;               // exclude matched partner
          if (jet_truth_pt[it] < 30.f) continue;      // only high-pT candidates
          if (std::abs(jet_truth_eta[it]) >= 1.1f) continue;
          double dphi = jet_reco_phi[p.ireco] - jet_truth_phi[it];
          while (dphi >  M_PI) dphi -= 2.0*M_PI;
          while (dphi < -M_PI) dphi += 2.0*M_PI;
          float dr = std::sqrt(dphi*dphi + (jet_reco_eta[p.ireco]-jet_truth_eta[it])*(jet_reco_eta[p.ireco]-jet_truth_eta[it]));
          if (dr < nearest_dr) nearest_dr = dr;
        }
        if (ratio > kHiCut) {
          hr_dr    ->Fill(p.dr,                       weight);
          hr_truthpt->Fill(jet_truth_pt[p.itruth],    weight);
          hr_njreco ->Fill(nJetsReco,                 weight);
          hr_njtruth->Fill(nJetsTruth,                weight);
          hr_bestdr ->Fill(nearest_dr,                weight);
        } else {
          hrc_dr    ->Fill(p.dr,                      weight);
          hrc_truthpt->Fill(jet_truth_pt[p.itruth],   weight);
          hrc_njreco ->Fill(nJetsReco,                weight);
          hrc_njtruth->Fill(nJetsTruth,               weight);
          hrc_bestdr ->Fill(nearest_dr,               weight);
        }
      }

      // --- Truth-binned: truth pt in [60,61) ---
      if (static_cast<int>(jet_truth_pt[p.itruth]) == kDiagPt) {
        // find nearest HIGH-pT reco jet excluding the matched partner
        float nearest_dr = 999.f;
        for (int ir = 0; ir < nR; ++ir) {
          if (ir == p.ireco) continue;                // exclude matched partner
          if (jet_reco_pt[ir] < 30.f) continue;       // only high-pT candidates
          if (std::abs(jet_reco_eta[ir]) >= kEtaCut) continue;
          double dphi = jet_truth_phi[p.itruth] - jet_reco_phi[ir];
          while (dphi >  M_PI) dphi -= 2.0*M_PI;
          while (dphi < -M_PI) dphi += 2.0*M_PI;
          float dr = std::sqrt(dphi*dphi + (jet_truth_eta[p.itruth]-jet_reco_eta[ir])*(jet_truth_eta[p.itruth]-jet_reco_eta[ir]));
          if (dr < nearest_dr) nearest_dr = dr;
        }
        if (ratio < kLoCut) {
          ht_dr    ->Fill(p.dr,                      weight);
          ht_recopt ->Fill(jet_reco_pt[p.ireco],     weight);
          ht_njreco ->Fill(nJetsReco,                weight);
          ht_njtruth->Fill(nJetsTruth,               weight);
          ht_bestdr ->Fill(nearest_dr,               weight);
        } else {
          htc_dr    ->Fill(p.dr,                     weight);
          htc_recopt ->Fill(jet_reco_pt[p.ireco],    weight);
          htc_njreco ->Fill(nJetsReco,               weight);
          htc_njtruth->Fill(nJetsTruth,              weight);
          htc_bestdr ->Fill(nearest_dr,              weight);
        }
      }
    }
  }
  fin->Close();

  // normalize
  auto norm = [](TH1D* h){ if(h->Integral()>0) h->Scale(1./h->Integral()); };
  for (auto* h : {hr_dr,hr_truthpt,hr_njreco,hr_njtruth,hr_bestdr,
                  hrc_dr,hrc_truthpt,hrc_njreco,hrc_njtruth,hrc_bestdr,
                  ht_dr,ht_recopt,ht_njreco,ht_njtruth,ht_bestdr,
                  htc_dr,htc_recopt,htc_njreco,htc_njtruth,htc_bestdr}) norm(h);

  // --- plotting helper ---
  auto plot2 = [&](const char* fname, TH1D* htail, TH1D* hcore, const char* xtitle, const char* taglabel) {
    TCanvas* c = new TCanvas(fname, fname, 700, 600);
    c->SetLeftMargin(0.13); c->SetBottomMargin(0.13); c->SetTopMargin(0.07); c->SetRightMargin(0.05);
    hcore->SetLineColor(kBlue+1); hcore->SetLineWidth(2); hcore->SetFillStyle(0);
    htail->SetLineColor(kRed+1);  htail->SetLineWidth(2); htail->SetFillStyle(0);
    double ymax = std::max(hcore->GetMaximum(), htail->GetMaximum()) * 1.6;
    hcore->SetMaximum(ymax); hcore->SetMinimum(0);
    hcore->GetXaxis()->SetTitle(xtitle); hcore->GetYaxis()->SetTitle("Normalised");
    hcore->GetXaxis()->CenterTitle(); hcore->GetYaxis()->CenterTitle();
    hcore->GetXaxis()->SetTitleSize(0.045); hcore->GetYaxis()->SetTitleSize(0.045);
    hcore->Draw("HIST"); htail->Draw("HIST same");
    TLegend* leg = new TLegend(0.50,0.75,0.92,0.88);
    leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.033);
    leg->AddEntry(hcore,"core","l"); leg->AddEntry(htail,taglabel,"l"); leg->Draw();
    TLatex lat; lat.SetNDC(); lat.SetTextSize(0.032);
    lat.DrawLatex(0.15,0.88,Form("p_{T}^{reco/truth} #in [%d,%d) GeV",kDiagPt,kDiagPt+1));
    c->SaveAs(fname);
    std::cout << "Saved " << fname << "\n";
    delete c;
  };

  // Reco-binned plots
  plot2("plots_jes/inv_reco_dr.pdf",       hr_dr,      hrc_dr,      "Match #DeltaR",                   "high tail (ratio>1.25)");
  plot2("plots_jes/inv_reco_truthpt.pdf",  hr_truthpt, hrc_truthpt, "p_{T}^{truth} of matched [GeV]",  "high tail (ratio>1.25)");
  plot2("plots_jes/inv_reco_njreco.pdf",   hr_njreco,  hrc_njreco,  "N_{jets}^{reco} in event",        "high tail (ratio>1.25)");
  plot2("plots_jes/inv_reco_njtruth.pdf",  hr_njtruth, hrc_njtruth, "N_{jets}^{truth} in event",       "high tail (ratio>1.25)");
  plot2("plots_jes/inv_reco_bestdr.pdf",   hr_bestdr,  hrc_bestdr,  "Nearest other truth #DeltaR (p_{T}>30 GeV)", "high tail (ratio>1.25)");

  // Truth-binned plots
  plot2("plots_jes/inv_truth_dr.pdf",      ht_dr,      htc_dr,      "Match #DeltaR",                   "low tail (ratio<0.3)");
  plot2("plots_jes/inv_truth_recopt.pdf",  ht_recopt,  htc_recopt,  "p_{T}^{reco} of matched [GeV]",   "low tail (ratio<0.3)");
  plot2("plots_jes/inv_truth_njreco.pdf",  ht_njreco,  htc_njreco,  "N_{jets}^{reco} in event",        "low tail (ratio<0.3)");
  plot2("plots_jes/inv_truth_njtruth.pdf", ht_njtruth, htc_njtruth, "N_{jets}^{truth} in event",       "low tail (ratio<0.3)");
  plot2("plots_jes/inv_truth_bestdr.pdf",  ht_bestdr,  htc_bestdr,  "Nearest other reco #DeltaR (p_{T}>30 GeV)",  "low tail (ratio<0.3)");

  printf("\nReco-binned  — core: %.0f  hi-tail: %.0f\n",  hrc_dr->GetEntries()*hrc_dr->Integral()/std::max(hrc_dr->Integral(),1e-9), hr_dr->GetEntries()*hr_dr->Integral()/std::max(hr_dr->Integral(),1e-9));
  printf("Truth-binned — core: %.0f  lo-tail: %.0f\n\n", htc_dr->GetEntries(), ht_dr->GetEntries());
}
