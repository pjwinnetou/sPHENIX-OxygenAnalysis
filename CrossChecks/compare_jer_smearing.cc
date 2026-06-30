// compare_jer_smearing.cc
// Compares reco pT spectra (per centrality) under three scenarios:
//   1. No smearing (raw pt_calib)
//   2. New method: residual scaling via jersmear.h
//   3. Old method: direct Gaussian on pt_reco by 10%
// Ratio (smeared / unsmeared) is shown below each panel.

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TLine.h"
#include "TPad.h"
#include "TRandom3.h"
#include "TTree.h"

#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "../Headers/analysiscuts.h"
#include "../Headers/basicplotutils.h"
#include "../Headers/jersmear.h"
#include "../Headers/truth_sumet_weight.h"

static const int kMaxJets = 1000;
static const int kNBins   = 51;
static const double kPtLo = 19.0;
static const double kPtHi = 70.0;

void compare_jer_smearing()
{
  TFile* fmc = TFile::Open("../TTrees/MC/outree_skimjet_inclusive_merged.root", "READ");
  if (!fmc || fmc->IsZombie()) { std::cerr << "Cannot open MC file\n"; return; }
  TTree* tree = static_cast<TTree*>(fmc->Get("tree"));
  if (!tree) { std::cerr << "No tree\n"; return; }

  TH1D* h_jer = load_jer_lookup("../JER/jer_lookup.root");
  if (!h_jer) { std::cerr << "Cannot load JER lookup\n"; return; }

  // ── Load vz + MBD ratio histograms (nominal dijet0) ────────────────────────
  TH1D* h_vz_ratio  = nullptr;
  TH1D* h_mbd_ratio = nullptr;
  {
    TFile* fvz = TFile::Open("../Corrections/weightoutput/out_weights_datamc_vzweight_dijet0.root", "READ");
    if (fvz && !fvz->IsZombie()) {
      if (TH1D* tmp = dynamic_cast<TH1D*>(fvz->Get("h_vz_ratio"))) {
        h_vz_ratio = static_cast<TH1D*>(tmp->Clone("h_vz_ratio_jersm"));
        h_vz_ratio->SetDirectory(nullptr);
      }
      fvz->Close();
    }
    if (!h_vz_ratio) std::cerr << "WARNING: no vz weight loaded; vz weight = 1\n";

    TFile* fmbd = TFile::Open("../Corrections/plots_jet_centrality/ratio_mbd_charge_sum.root", "READ");
    if (fmbd && !fmbd->IsZombie()) {
      if (TH1D* tmp = dynamic_cast<TH1D*>(fmbd->Get("h_ratio_mbd_charge_sum"))) {
        h_mbd_ratio = static_cast<TH1D*>(tmp->Clone("h_mbd_ratio_jersm"));
        h_mbd_ratio->SetDirectory(nullptr);
      }
      fmbd->Close();
    }
    if (!h_mbd_ratio) std::cerr << "WARNING: no MBD weight loaded; MBD weight = 1\n";
  }
  auto lookup_weight = [](TH1D* h, double x) -> double {
    if (!h) return 1.;
    const double w = h->GetBinContent(h->FindBin(x));
    return (w > 0.) ? w : 1.;
  };

  TRandom3 rng(1234);

  // ── branch setup ────────────────────────────────────────────────────────────
  tree->SetBranchStatus("*", 0);
  for (const char* b : {"vz","mbd_charge_sum","mbd_nhits_south","mbd_nhits_north",
                         "weight","totaltruth_et","nJetsReco","jet_reco_pt_calib",
                         "jet_reco_eta","jet_reco_phi",
                         "nJetsTruth","jet_truth_pt","jet_truth_eta","jet_truth_phi"})
    tree->SetBranchStatus(b, 1);

  float  vz          = 0.f; tree->SetBranchAddress("vz",             &vz);
  float  mbd_charge  = 0.f; tree->SetBranchAddress("mbd_charge_sum", &mbd_charge);
  short  nhits_s=0, nhits_n=0;
  tree->SetBranchAddress("mbd_nhits_south", &nhits_s);
  tree->SetBranchAddress("mbd_nhits_north", &nhits_n);
  double weight_val    = 0.;  tree->SetBranchAddress("weight",        &weight_val);
  float  totaltruth_et = 0.f; tree->SetBranchAddress("totaltruth_et", &totaltruth_et);
  int    nJetsReco   = 0;   tree->SetBranchAddress("nJetsReco",      &nJetsReco);
  int    nJetsTruth  = 0;   tree->SetBranchAddress("nJetsTruth",     &nJetsTruth);
  float  pt_calib   [kMaxJets]={0.}; tree->SetBranchAddress("jet_reco_pt_calib", pt_calib);
  float  reco_eta   [kMaxJets]={0.}; tree->SetBranchAddress("jet_reco_eta",      reco_eta);
  float  reco_phi   [kMaxJets]={0.}; tree->SetBranchAddress("jet_reco_phi",      reco_phi);
  float  truth_pt   [kMaxJets]={0.}; tree->SetBranchAddress("jet_truth_pt",      truth_pt);
  float  truth_eta  [kMaxJets]={0.}; tree->SetBranchAddress("jet_truth_eta",     truth_eta);
  float  truth_phi  [kMaxJets]={0.}; tree->SetBranchAddress("jet_truth_phi",     truth_phi);

  // ── histograms: [0]=inclusive, [1..4]=cent bins ────────────────────────────
  const int nSel = nCentBins + 1;
  TH1D* h_raw  [nSel];
  TH1D* h_res  [nSel];   // residual scaling
  TH1D* h_gaus [nSel];   // direct Gaussian

  auto cent_tag = [](int ic) -> std::string {
    if (ic == 0) return "inclusive";
    return std::string("cent") + std::to_string(ic - 1);
  };

  for (int ic = 0; ic < nSel; ++ic) {
    std::string t = cent_tag(ic);
    h_raw [ic] = new TH1D(Form("h_raw_%s",  t.c_str()), "", kNBins, kPtLo, kPtHi);
    h_res [ic] = new TH1D(Form("h_res_%s",  t.c_str()), "", kNBins, kPtLo, kPtHi);
    h_gaus[ic] = new TH1D(Form("h_gaus_%s", t.c_str()), "", kNBins, kPtLo, kPtHi);
    h_raw [ic]->Sumw2(); h_res[ic]->Sumw2(); h_gaus[ic]->Sumw2();
    h_raw [ic]->SetDirectory(nullptr);
    h_res [ic]->SetDirectory(nullptr);
    h_gaus[ic]->SetDirectory(nullptr);
  }

  // ── event loop ──────────────────────────────────────────────────────────────
  float pt_res [kMaxJets] = {0.};
  float pt_gaus[kMaxJets] = {0.};

  const Long64_t nentries = tree->GetEntries();
  for (Long64_t iev = 0; iev < nentries; ++iev) {
    tree->GetEntry(iev);
    if (!PassAnalysisEventCut(vz, nhits_s, nhits_n, mbd_charge)) continue;
    // Calo-ET truth-smear weight #1; vz + MBD ratios follow.
    const double w_calo = GetTruthSumETSmearWeight(static_cast<double>(totaltruth_et));
    const double w_vz   = lookup_weight(h_vz_ratio,  vz);
    const double w_mbd  = lookup_weight(h_mbd_ratio, mbd_charge * GetMbdChargeSumScaleMC());
    const double w = weight_val * w_calo * w_vz * w_mbd;
    if (w <= 0.0) continue;

    const int icent_mc = FindCentBinMC(mbd_charge);  // 0-indexed cent bin, -1 if out of range

    // residual-scaling smearing (new)
    jer_smear_event(nJetsReco, pt_calib, reco_eta, reco_phi,
                    nJetsTruth, truth_pt, truth_eta, truth_phi,
                    h_jer, pt_res);

    // direct Gaussian smearing (old)
    for (int ir = 0; ir < nJetsReco; ++ir)
      pt_gaus[ir] = pt_calib[ir] * (1.0 + rng.Gaus(0.0, kAdditionalJERSmear));

    for (int ir = 0; ir < nJetsReco; ++ir) {
      const double pt0 = pt_calib[ir];
      const double pr  = pt_res [ir];
      const double pg  = pt_gaus[ir];

      // inclusive
      h_raw [0]->Fill(pt0, w);
      h_res [0]->Fill(pr,  w);
      h_gaus[0]->Fill(pg,  w);

      // per centrality
      if (icent_mc >= 0) {
        h_raw [icent_mc + 1]->Fill(pt0, w);
        h_res [icent_mc + 1]->Fill(pr,  w);
        h_gaus[icent_mc + 1]->Fill(pg,  w);
      }
    }
  }
  fmc->Close();

  // ── save root file ────────────────────────────────────────────────────────
  TFile* fout = TFile::Open("jer_smear_comparison.root", "RECREATE");
  for (int ic = 0; ic < nSel; ++ic) {
    h_raw [ic]->Write();
    h_res [ic]->Write();
    h_gaus[ic]->Write();
  }
  fout->Close();

  // ── draw ─────────────────────────────────────────────────────────────────
  gStyle->SetOptStat(0);
  gSystem->mkdir("plots_jer_smear", kTRUE);

  const char* sel_label[nSel] = {"Inclusive","0-20%","20-40%","40-60%","60-80%"};

  for (int ic = 0; ic < nSel; ++ic) {
    TH1D* hr  = h_raw [ic];
    TH1D* hre = h_res [ic];
    TH1D* hg  = h_gaus[ic];

    // ratio hists
    TH1D* rat_res  = static_cast<TH1D*>(hre->Clone(Form("rat_res_%d",  ic)));
    TH1D* rat_gaus = static_cast<TH1D*>(hg ->Clone(Form("rat_gaus_%d", ic)));
    rat_res ->SetDirectory(nullptr);
    rat_gaus->SetDirectory(nullptr);
    rat_res ->Divide(hr);
    rat_gaus->Divide(hr);

    TCanvas* c = new TCanvas(Form("c_jer_%d", ic), "", 800, 900);
    TPad* pad1 = new TPad("pad1","",0,0.35,1,1);
    TPad* pad2 = new TPad("pad2","",0,0,1,0.35);
    pad1->SetTopMargin(0.08); pad1->SetBottomMargin(0.0);
    pad1->SetLeftMargin(0.14); pad1->SetRightMargin(0.04);
    pad1->SetTicks(1,1); pad1->SetLogy();
    pad2->SetTopMargin(0.0);  pad2->SetBottomMargin(0.30);
    pad2->SetLeftMargin(0.14); pad2->SetRightMargin(0.04);
    pad2->SetTicks(1,1); pad2->SetGridy();
    c->cd(); pad1->Draw(); pad2->Draw();

    pad1->cd();
    hr->SetLineColor(kBlack);  hr->SetMarkerColor(kBlack);  hr->SetMarkerStyle(20); hr->SetLineWidth(2);
    hre->SetLineColor(kRed+1); hre->SetMarkerColor(kRed+1); hre->SetMarkerStyle(21); hre->SetLineWidth(2);
    hg->SetLineColor(kBlue+1); hg->SetMarkerColor(kBlue+1); hg->SetMarkerStyle(22); hg->SetLineWidth(2);

    hr->GetYaxis()->SetTitle("Weighted counts / GeV");
    hr->GetYaxis()->SetTitleSize(0.05);
    hr->GetYaxis()->SetTitleOffset(1.3);
    hr->GetYaxis()->SetLabelSize(0.04);
    hr->GetXaxis()->SetLabelSize(0);
    hr->SetTitle(Form("JER smearing comparison — %s", sel_label[ic]));
    hr->DrawCopy("e");
    hre->DrawCopy("e same");
    hg->DrawCopy("e same");

    TLegend* leg = new TLegend(0.55, 0.55, 0.92, 0.88);
    leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.040);
    leg->AddEntry(hr,  "No smearing",                 "pl");
    leg->AddEntry(hre, "Residual scaling (new)",       "pl");
    leg->AddEntry(hg,  "Gaus on p_{T}^{reco} (old)",  "pl");
    leg->Draw();

    pad2->cd();
    rat_res->SetLineColor(kRed+1);  rat_res->SetMarkerColor(kRed+1);  rat_res->SetMarkerStyle(21); rat_res->SetLineWidth(2);
    rat_gaus->SetLineColor(kBlue+1); rat_gaus->SetMarkerColor(kBlue+1); rat_gaus->SetMarkerStyle(22); rat_gaus->SetLineWidth(2);

    rat_res->GetYaxis()->SetTitle("Smeared / Unsmeared");
    rat_res->GetYaxis()->SetTitleSize(0.08);
    rat_res->GetYaxis()->SetTitleOffset(0.75);
    rat_res->GetYaxis()->SetLabelSize(0.07);
    rat_res->GetYaxis()->SetRangeUser(0.50, 3.00);
    rat_res->GetXaxis()->SetTitle("p_{T}^{reco,calib} [GeV]");
    rat_res->GetXaxis()->SetTitleSize(0.09);
    rat_res->GetXaxis()->SetTitleOffset(1.0);
    rat_res->GetXaxis()->SetLabelSize(0.07);
    rat_res->DrawCopy("e");
    rat_gaus->DrawCopy("e same");

    TLine* line = new TLine(kPtLo, 1.0, kPtHi, 1.0);
    line->SetLineStyle(2); line->SetLineWidth(1); line->Draw();

    c->SaveAs(Form("plots_jer_smear/c_jer_smear_%s.pdf", cent_tag(ic).c_str()));
    delete c;
    delete rat_res; delete rat_gaus;
  }

  std::cout << "Done. Plots in CrossChecks/plots_jer_smear/\n";
}
