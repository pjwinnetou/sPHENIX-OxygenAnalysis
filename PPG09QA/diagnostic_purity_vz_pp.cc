#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TRandom3.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TTree.h"

#include "../Headers/basicplotutils.h"
#include "unfolding_workflow_pp.h"

namespace {

constexpr int kMaxJets = 300;
constexpr float kDiagEtaCut = 0.7f;
constexpr float kMatchDR = 0.3f;

struct MatchPair {
  int ireco = -1;
  int itruth = -1;
  float dr = 999.f;
};

float dphi(float a, float b)
{
  float d = a - b;
  while (d > M_PI) d -= 2.0f * M_PI;
  while (d < -M_PI) d += 2.0f * M_PI;
  return d;
}

float dr(float eta1, float phi1, float eta2, float phi2)
{
  const float de = eta1 - eta2;
  const float dp = dphi(phi1, phi2);
  return std::sqrt(de * de + dp * dp);
}

double hist_weight(TH1D* h, double x)
{
  if (!h) return 1.0;
  const int bin = h->FindBin(x);
  if (bin < 1 || bin > h->GetNbinsX()) return 1.0;
  const double w = h->GetBinContent(bin);
  return w > 0.0 ? w : 1.0;
}

TH1D* make_ratio(TH1D* hnum, TH1D* hden, const char* name, const char* title)
{
  TH1D* h = static_cast<TH1D*>(hnum->Clone(name));
  h->SetTitle(title);
  h->SetDirectory(nullptr);
  h->Divide(hnum, hden, 1.0, 1.0, "B");
  h->GetYaxis()->SetTitle("Purity = matched reco jets / reco jets");
  h->GetXaxis()->SetTitle("p_{T}^{reco, calib+smeared} [GeV]");
  h->SetMinimum(0.0);
  h->SetMaximum(1.05);
  h->SetMarkerStyle(20);
  h->SetMarkerSize(1.0);
  h->SetLineWidth(2);
  return h;
}

void draw_one(TH1D* h, const char* out, const char* label)
{
  TCanvas c("c", "c", 850, 650);
  c.SetLeftMargin(0.13);
  c.SetBottomMargin(0.12);
  h->Draw("E1");

  TLegend leg(0.18, 0.18, 0.58, 0.30);
  leg.SetBorderSize(0);
  leg.SetFillStyle(0);
  leg.AddEntry(h, label, "lp");
  leg.AddEntry(static_cast<TObject*>(nullptr), "isdijet required", "");
  leg.AddEntry(static_cast<TObject*>(nullptr), "|#eta_{reco}| < 0.7 in numerator and denominator", "");
  leg.AddEntry(static_cast<TObject*>(nullptr), "truth match: |#eta_{truth}| < 0.7, #DeltaR < 0.3", "");
  leg.Draw();

  c.SaveAs(out);
}

}  // namespace

void diagnostic_purity_vz_pp()
{
  gStyle->SetOptStat(0);

  TFile* fweight = TFile::Open(UnfoldingWorkflowPP::weights_file(false), "READ");
  if (!fweight || fweight->IsZombie()) {
    std::cerr << "Cannot open " << UnfoldingWorkflowPP::weights_file(false) << std::endl;
    return;
  }
  TH1D* h_vz_ratio_in = static_cast<TH1D*>(fweight->Get("h_vz_ratio"));
  if (!h_vz_ratio_in) {
    std::cerr << "Missing h_vz_ratio in " << UnfoldingWorkflowPP::weights_file(false) << std::endl;
    fweight->Close();
    return;
  }
  TH1D* h_vz_ratio = static_cast<TH1D*>(h_vz_ratio_in->Clone("h_vz_ratio_diag"));
  h_vz_ratio->SetDirectory(nullptr);
  fweight->Close();

  TFile* fmc = TFile::Open(UnfoldingWorkflowPP::mc_tree_file(), "READ");
  if (!fmc || fmc->IsZombie()) {
    std::cerr << "Cannot open " << UnfoldingWorkflowPP::mc_tree_file() << std::endl;
    return;
  }
  TTree* tree = static_cast<TTree*>(fmc->Get("tree"));
  if (!tree) {
    std::cerr << "Missing tree in " << UnfoldingWorkflowPP::mc_tree_file() << std::endl;
    fmc->Close();
    return;
  }

  Float_t vz = 0.f;
  Float_t truthvz = 0.f;
  Double_t weight = 1.0;
  Bool_t isdijet = false;
  Int_t nJetsReco = 0;
  Int_t nJetsTruth = 0;
  Float_t jet_reco_e[kMaxJets] = {0.f};
  Float_t jet_reco_pt_calib[kMaxJets] = {0.f};
  Float_t jet_reco_eta[kMaxJets] = {0.f};
  Float_t jet_reco_phi[kMaxJets] = {0.f};
  Float_t jet_truth_pt[kMaxJets] = {0.f};
  Float_t jet_truth_eta[kMaxJets] = {0.f};
  Float_t jet_truth_phi[kMaxJets] = {0.f};

  tree->SetBranchStatus("*", 0);
  tree->SetBranchStatus("vz", 1);
  tree->SetBranchStatus("truthvz", 1);
  tree->SetBranchStatus("weight", 1);
  tree->SetBranchStatus("isdijet", 1);
  tree->SetBranchStatus("nJetsReco", 1);
  tree->SetBranchStatus("jet_reco_e", 1);
  tree->SetBranchStatus("jet_reco_pt_calib", 1);
  tree->SetBranchStatus("jet_reco_eta", 1);
  tree->SetBranchStatus("jet_reco_phi", 1);
  tree->SetBranchStatus("nJetsTruth", 1);
  tree->SetBranchStatus("jet_truth_pt", 1);
  tree->SetBranchStatus("jet_truth_eta", 1);
  tree->SetBranchStatus("jet_truth_phi", 1);

  tree->SetBranchAddress("vz", &vz);
  tree->SetBranchAddress("truthvz", &truthvz);
  tree->SetBranchAddress("weight", &weight);
  tree->SetBranchAddress("isdijet", &isdijet);
  tree->SetBranchAddress("nJetsReco", &nJetsReco);
  tree->SetBranchAddress("jet_reco_e", jet_reco_e);
  tree->SetBranchAddress("jet_reco_pt_calib", jet_reco_pt_calib);
  tree->SetBranchAddress("jet_reco_eta", jet_reco_eta);
  tree->SetBranchAddress("jet_reco_phi", jet_reco_phi);
  tree->SetBranchAddress("nJetsTruth", &nJetsTruth);
  tree->SetBranchAddress("jet_truth_pt", jet_truth_pt);
  tree->SetBranchAddress("jet_truth_eta", jet_truth_eta);
  tree->SetBranchAddress("jet_truth_phi", jet_truth_phi);

  TH1D* h_den_no_vz = new TH1D("h_den_no_vz", "", n_ptbinjet_calib_jettrig_pp, ptbinjet_calib_jettrig_pp);
  TH1D* h_mat_no_vz = new TH1D("h_mat_no_vz", "", n_ptbinjet_calib_jettrig_pp, ptbinjet_calib_jettrig_pp);
  TH1D* h_den_vz60 = new TH1D("h_den_vz60", "", n_ptbinjet_calib_jettrig_pp, ptbinjet_calib_jettrig_pp);
  TH1D* h_mat_vz60 = new TH1D("h_mat_vz60", "", n_ptbinjet_calib_jettrig_pp, ptbinjet_calib_jettrig_pp);
  for (TH1D* h : {h_den_no_vz, h_mat_no_vz, h_den_vz60, h_mat_vz60}) {
    h->Sumw2();
    h->SetDirectory(nullptr);
  }

  TRandom3 smear(1234);
  const double reco_pt_lo = ptbinjet_calib_jettrig_pp[0];
  const double reco_pt_hi = ptbinjet_calib_jettrig_pp[n_ptbinjet_calib_jettrig_pp];
  const double truth_pt_lo = ptbinjet_truth_pp[0];
  const double truth_pt_hi = ptbinjet_truth_pp[n_ptbinjet_truth_pp];

  auto fill_case = [&](TH1D* hden, TH1D* hmat, const double w, const float* reco_pt_smeared) {
    std::vector<int> reco_ok;
    std::vector<int> truth_ok;
    for (int j = 0; j < nJetsReco && j < kMaxJets; ++j) {
      if (jet_reco_e[j] < 0.f) continue;
      if (std::abs(static_cast<double>(jet_reco_eta[j])) >= kDiagEtaCut) continue;
      if (reco_pt_smeared[j] < reco_pt_lo || reco_pt_smeared[j] >= reco_pt_hi) continue;
      reco_ok.push_back(j);
      hden->Fill(reco_pt_smeared[j], w);
    }
    for (int j = 0; j < nJetsTruth && j < kMaxJets; ++j) {
      if (std::abs(static_cast<double>(jet_truth_eta[j])) >= kDiagEtaCut) continue;
      if (jet_truth_pt[j] < truth_pt_lo || jet_truth_pt[j] >= truth_pt_hi) continue;
      truth_ok.push_back(j);
    }

    std::vector<MatchPair> pairs;
    pairs.reserve(reco_ok.size() * truth_ok.size());
    for (const int ir : reco_ok) {
      for (const int it : truth_ok) {
        const float metric = dr(jet_reco_eta[ir], jet_reco_phi[ir], jet_truth_eta[it], jet_truth_phi[it]);
        if (metric < kMatchDR) pairs.push_back({ir, it, metric});
      }
    }
    std::sort(pairs.begin(), pairs.end(), [](const MatchPair& a, const MatchPair& b) {
      return a.dr < b.dr;
    });

    bool reco_used[kMaxJets] = {false};
    bool truth_used[kMaxJets] = {false};
    for (const MatchPair& p : pairs) {
      if (reco_used[p.ireco] || truth_used[p.itruth]) continue;
      reco_used[p.ireco] = true;
      truth_used[p.itruth] = true;
      hmat->Fill(reco_pt_smeared[p.ireco], w);
    }
  };

  const Long64_t nentries = tree->GetEntries();
  std::cout << "diagnostic_purity_vz_pp: " << nentries << " entries" << std::endl;
  for (Long64_t i = 0; i < nentries; ++i) {
    tree->GetEntry(i);
    if (i % 500000 == 0) std::cout << "  entry " << i << " / " << nentries << std::endl;
    if (!isdijet) continue;

    Float_t reco_pt_smeared[kMaxJets] = {0.f};
    for (int j = 0; j < nJetsReco && j < kMaxJets; ++j) {
      const double pt = jet_reco_pt_calib[j] * (1.0 + smear.Gaus(0.0, kAdditionalJERSmear));
      reco_pt_smeared[j] = pt > 0.0 ? static_cast<Float_t>(pt) : 0.f;
    }

    const double w = weight * hist_weight(h_vz_ratio, static_cast<double>(vz));
    if (w <= 0.0) continue;

    fill_case(h_den_no_vz, h_mat_no_vz, w, reco_pt_smeared);
    if (std::abs(static_cast<double>(vz)) < 60.0) {
      fill_case(h_den_vz60, h_mat_vz60, w, reco_pt_smeared);
    }
  }

  TH1D* h_purity_no_vz = make_ratio(h_mat_no_vz, h_den_no_vz, "h_purity_no_vz", "No reconstructed-v_{z} cut");
  TH1D* h_purity_vz60 = make_ratio(h_mat_vz60, h_den_vz60, "h_purity_vz60", "Reconstructed |v_{z}| < 60 cm");

  gSystem->mkdir("plots_purity_vz_pp", true);
  draw_one(h_purity_no_vz, "plots_purity_vz_pp/purity_no_vz.png", "No reconstructed-v_{z} cut");
  draw_one(h_purity_vz60, "plots_purity_vz_pp/purity_reco_vz60.png", "Reconstructed |v_{z}| < 60 cm");

  TFile fout("diagnostic_purity_vz_pp.root", "RECREATE");
  h_den_no_vz->Write();
  h_mat_no_vz->Write();
  h_den_vz60->Write();
  h_mat_vz60->Write();
  h_purity_no_vz->Write();
  h_purity_vz60->Write();
  fout.Close();

  std::cout << "\nPurity summary: matched reco / reco, reco |eta| < 0.7 in both numerator and denominator\n";
  std::cout << "Weights: MC stitch weight * h_vz_ratio(reco vz), with under/overflow protected; no prior or reco-pT reweighting\n";
  for (int ib = 1; ib <= h_purity_no_vz->GetNbinsX(); ++ib) {
    std::cout << h_purity_no_vz->GetXaxis()->GetBinLowEdge(ib) << "-"
              << h_purity_no_vz->GetXaxis()->GetBinUpEdge(ib)
              << " no_vz=" << h_purity_no_vz->GetBinContent(ib)
              << " reco_vz60=" << h_purity_vz60->GetBinContent(ib)
              << " den_no_vz=" << h_den_no_vz->GetBinContent(ib)
              << " den_vz60=" << h_den_vz60->GetBinContent(ib)
              << "\n";
  }

  fmc->Close();
}
