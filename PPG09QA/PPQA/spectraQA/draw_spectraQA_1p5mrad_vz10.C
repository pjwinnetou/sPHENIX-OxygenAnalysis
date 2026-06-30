// draw_spectraQA_1p5mrad_vz10.C
// One standalone plot: pp MC reco-pT spectrum, 1.5mrad vz reweighting, |vz|<10 cm, no pT trim.
// Same style as spectraQA_nocut_0mrad_noVzCut_noTrim.pdf (nocut selection).

#include <algorithm>
#include <cmath>
#include <iostream>

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TLine.h"
#include "TPad.h"
#include "TStyle.h"

#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"

static const int         kNSamples   = 7;
static const char* const kSampleName[kNSamples + 1] = {
  "all", "jet5", "jet12", "jet20", "jet30", "jet40", "jet50", "jet60"
};
static const int kColor[kNSamples + 1] = {
  kBlack, kRed+1, kOrange+7, kGreen+2, kBlue+1, kViolet+1, kMagenta+1, kCyan+2
};
static const int kMarkerArr[kNSamples + 1] = {
  0, kOpenCircle, kOpenSquare, kOpenDiamond, kOpenCross, kOpenStar, kOpenCircle, kOpenSquare
};

static const int    kMaxJets = 300;
static const float  kEtaCut  = 0.7f;
static const int    kNBins   = 220;
static const double kPtLo    =   0.0;
static const double kPtHi    = 110.0;
static const float  kVzCut   = 10.f;

void draw_spectraQA_1p5mrad_vz10()
{
  gStyle->SetOptStat(0);
  gStyle->SetOptTitle(0);

  // ── Load vz reweight histogram ─────────────────────────────────────────────
  TFile* frw = TFile::Open("input_zvertexreweight_1p5mrad.root", "READ");
  if (!frw || frw->IsZombie()) {
    std::cerr << "ERROR: cannot open input_zvertexreweight_1p5mrad.root\n"; return;
  }
  TH1D* hrw = static_cast<TH1D*>(frw->Get("h_zvertex_reweight")->Clone("hrw"));
  hrw->SetDirectory(nullptr);
  frw->Close();

  // ── Open tree ──────────────────────────────────────────────────────────────
  TFile* fin = TFile::Open("../../../TTrees/ppMC/outree_skimjet_inclusive_jet_merged_notrim.root", "READ");
  if (!fin || fin->IsZombie()) {
    std::cerr << "ERROR: cannot open input tree\n"; return;
  }
  TTree* tree = static_cast<TTree*>(fin->Get("tree"));
  if (!tree) { std::cerr << "ERROR: cannot find tree\n"; return; }

  Float_t  jet_reco_pt_calib[kMaxJets] = {0};
  Float_t  jet_reco_eta[kMaxJets]      = {0};
  Float_t  jet_reco_e[kMaxJets]        = {0};
  Int_t    nJetsReco = 0;
  Double_t weight    = 0.0;
  Short_t  sample    = -1;
  Float_t  truthvz   = 0.f;
  Float_t  vz        = 0.f;
  Bool_t   IsDijetEnergy = false;

  tree->SetBranchStatus("*",                 0);
  tree->SetBranchStatus("nJetsReco",         1); tree->SetBranchAddress("nJetsReco",         &nJetsReco);
  tree->SetBranchStatus("jet_reco_pt_calib", 1); tree->SetBranchAddress("jet_reco_pt_calib", jet_reco_pt_calib);
  tree->SetBranchStatus("jet_reco_e",        1); tree->SetBranchAddress("jet_reco_e",        jet_reco_e);
  tree->SetBranchStatus("jet_reco_eta",      1); tree->SetBranchAddress("jet_reco_eta",      jet_reco_eta);
  tree->SetBranchStatus("weight",            1); tree->SetBranchAddress("weight",            &weight);
  tree->SetBranchStatus("sample",            1); tree->SetBranchAddress("sample",            &sample);
  tree->SetBranchStatus("truthvz",           1); tree->SetBranchAddress("truthvz",           &truthvz);
  tree->SetBranchStatus("vz",                1); tree->SetBranchAddress("vz",                &vz);
  tree->SetBranchStatus("IsDijetEnergy",     1); tree->SetBranchAddress("IsDijetEnergy",     &IsDijetEnergy);

  // ── Book histograms ────────────────────────────────────────────────────────
  TH1D* h[kNSamples + 1];
  for (int is = 0; is <= kNSamples; ++is) {
    h[is] = new TH1D(Form("h_%s", kSampleName[is]), "", kNBins, kPtLo, kPtHi);
    h[is]->Sumw2(); h[is]->SetDirectory(nullptr);
  }

  // ── Fill ──────────────────────────────────────────────────────────────────
  const Long64_t nentries = tree->GetEntries();
  for (Long64_t i = 0; i < nentries; ++i) {
    if (i % 2000000 == 0)
      std::cout << i << " / " << nentries
                << " (" << Form("%.1f", 100.0*i/nentries) << "%)\n";
    tree->GetEntry(i);
    if (nJetsReco == 0) continue;
    if (!IsDijetEnergy) continue;
    if (std::abs(vz) >= kVzCut) continue;

    const double vzw  = hrw->GetBinContent(hrw->FindBin(static_cast<double>(truthvz)));
    const double wtot = weight * vzw;
    const bool inSamp = (sample >= 1 && sample <= kNSamples);

    for (int j = 0; j < nJetsReco && j < kMaxJets; ++j) {
      if (jet_reco_e[j] < 0.f) continue;
      if (std::abs(jet_reco_eta[j]) >= kEtaCut) continue;
      const double pt = static_cast<double>(jet_reco_pt_calib[j]);
      h[0]->Fill(pt, wtot);
      if (inSamp) h[sample]->Fill(pt, wtot);
    }
  }
  fin->Close();

  // ── Style ─────────────────────────────────────────────────────────────────
  h[0]->SetLineColor(kBlack); h[0]->SetLineWidth(3);
  h[0]->SetFillStyle(0); h[0]->SetMarkerSize(0);
  for (int i = 1; i <= kNSamples; ++i) {
    h[i]->SetMarkerStyle(kMarkerArr[i]);
    h[i]->SetMarkerColor(kColor[i]);
    h[i]->SetMarkerSize(0.9);
    h[i]->SetLineColor(kColor[i]);
    h[i]->SetLineWidth(1);
    h[i]->SetFillStyle(0);
  }

  // ── Y-range ────────────────────────────────────────────────────────────────
  double ymax = 0.0, ymin = 1e99;
  for (int i = 0; i <= kNSamples; ++i) {
    h[i]->GetXaxis()->SetRangeUser(10.0, 100.0);
    ymax = std::max(ymax, h[i]->GetMaximum());
    for (int b = h[i]->FindBin(10.0); b <= h[i]->FindBin(99.9); ++b) {
      const double v = h[i]->GetBinContent(b);
      if (v > 0.0 && v < ymin) ymin = v;
    }
  }
  if (ymax <= 0.0) ymax = 1.0;
  if (ymin >= 1e99) ymin = 1e-6;
  h[0]->SetMaximum(ymax * 1e6);
  h[0]->SetMinimum(ymin * 1e-6);

  // ── Canvas ────────────────────────────────────────────────────────────────
  const double kTopFrac = 0.72, kBotFrac = 0.28;
  const double sf = kTopFrac / kBotFrac;

  TCanvas* c = new TCanvas("c", "spectraQA_1p5mrad_vz10", 800, 900);
  c->SetFillColor(0);

  TPad* pTop = new TPad("pTop", "", 0.0, kBotFrac, 1.0, 1.0);
  pTop->SetLeftMargin(0.13); pTop->SetRightMargin(0.05);
  pTop->SetBottomMargin(0.02); pTop->SetTopMargin(0.06);
  pTop->SetTicks(1, 1); pTop->SetLogy();
  pTop->Draw(); pTop->cd();

  h[0]->GetXaxis()->SetRangeUser(10.0, 100.0);
  h[0]->GetXaxis()->SetLabelSize(0);
  h[0]->GetXaxis()->SetTitleSize(0);
  h[0]->GetYaxis()->SetTitle("Counts");
  h[0]->GetYaxis()->SetTitleSize(0.055);
  h[0]->GetYaxis()->SetTitleOffset(1.0);
  h[0]->GetYaxis()->CenterTitle();
  h[0]->Draw("HIST");
  for (int i = 1; i <= kNSamples; ++i) h[i]->Draw("PE same");
  h[0]->Draw("HIST same");

  TLegend* leg = new TLegend(0.74, 0.48, 0.99, 0.88);
  SetLegendStyle(leg);
  leg->AddEntry(h[0], "All", "l");
  for (int i = 1; i <= kNSamples; ++i) leg->AddEntry(h[i], kSampleName[i], "lp");
  leg->Draw("same");

  // Labels — two-column layout matching spectraQA conventions
  const double lx = 0.25, ly = 0.84, dy = 0.052;
  drawText("#bf{#it{sPHENIX}} Internal", lx,        ly,        1, 18);
  drawText("pp #sqrt{s} = 200 GeV",      lx,        ly - dy,   1, 16);
  drawText("|#eta^{jet}| < 0.7",          lx,        ly - 2*dy, 1, 16);
  drawText("E_{sublead}/E_{lead} > 0.3",  lx,        ly - 3*dy, 1, 16);

  const double rx = lx + 0.26;
  drawText("v_{z} 1.5mrad weight",        rx,        ly,        1, 16);
  drawText(Form("|v_{z}| < %.0f cm", kVzCut), rx,   ly - dy,   1, 16);
  drawText("no p_{T} trim",               rx,        ly - 2*dy, 1, 16);

  // ── Bottom pad (ratio / All) ───────────────────────────────────────────────
  c->cd();
  TPad* pBot = new TPad("pBot", "", 0.0, 0.0, 1.0, kBotFrac);
  pBot->SetLeftMargin(0.13); pBot->SetRightMargin(0.05);
  pBot->SetTopMargin(0.02); pBot->SetBottomMargin(0.32);
  pBot->SetTicks(1, 1);
  pBot->Draw(); pBot->cd();

  bool firstRat = true;
  for (int i = 1; i <= kNSamples; ++i) {
    TH1D* hRat = static_cast<TH1D*>(h[i]->Clone(Form("hRat_%d", i)));
    hRat->SetDirectory(nullptr);
    hRat->Divide(h[0]);
    hRat->SetLineWidth(2); hRat->SetMarkerSize(0); hRat->SetFillStyle(0);
    if (firstRat) {
      hRat->GetXaxis()->SetRangeUser(10.0, 100.0);
      hRat->GetXaxis()->SetTitle("p_{T}^{reco calib.} [GeV]");
      hRat->GetXaxis()->SetTitleOffset(0.95);
      hRat->GetXaxis()->SetTitleSize(0.04 * sf);
      hRat->GetXaxis()->SetLabelSize(0.035 * sf);
      hRat->GetXaxis()->CenterTitle();
      hRat->GetYaxis()->SetTitle("Fraction");
      hRat->GetYaxis()->SetTitleOffset(0.4);
      hRat->GetYaxis()->SetTitleSize(0.04 * sf);
      hRat->GetYaxis()->SetLabelSize(0.035 * sf);
      hRat->GetYaxis()->SetNdivisions(505);
      hRat->GetYaxis()->CenterTitle();
      hRat->SetMinimum(0.0); hRat->SetMaximum(1.1);
      hRat->Draw("HIST");
      firstRat = false;
    } else {
      hRat->Draw("HIST same");
    }
  }
  TLine* unity = new TLine(10.0, 1.0, 100.0, 1.0);
  unity->SetLineColor(kBlack); unity->SetLineStyle(1);
  unity->Draw("same");

  c->SaveAs("spectraQA_1p5mrad_vzCut10_noTrim.pdf");
  std::cout << "draw_spectraQA_1p5mrad_vz10: done -> spectraQA_1p5mrad_vzCut10_noTrim.pdf\n";
  delete c;
}
