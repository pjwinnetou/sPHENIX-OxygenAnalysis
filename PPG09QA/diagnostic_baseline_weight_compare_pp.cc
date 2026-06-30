#include <algorithm>
#include <cmath>
#include <iostream>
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
constexpr float kEta = 0.7f;
constexpr float kDR = 0.3f;

struct Pair {
  int ir = -1;
  int it = -1;
  float dr = 999.f;
};

float dphi(float a, float b)
{
  float d = a - b;
  while (d > M_PI) d -= 2.f * M_PI;
  while (d < -M_PI) d += 2.f * M_PI;
  return d;
}

float delta_r(float eta1, float phi1, float eta2, float phi2)
{
  const float de = eta1 - eta2;
  const float dp = dphi(phi1, phi2);
  return std::sqrt(de * de + dp * dp);
}

double weight_current(TH1D* h, double x)
{
  if (!h) return 1.0;
  const double y = h->GetBinContent(h->FindBin(x));
  return y > 0.0 ? y : 1.0;
}

double weight_guarded(TH1D* h, double x)
{
  if (!h) return 1.0;
  const int bin = h->FindBin(x);
  if (bin < 1 || bin > h->GetNbinsX()) return 1.0;
  const double y = h->GetBinContent(bin);
  return y > 0.0 ? y : 1.0;
}

TH1D* make_reco_hist(const char* name)
{
  TH1D* h = new TH1D(name, "", n_ptbinjet_calib_jettrig_pp, ptbinjet_calib_jettrig_pp);
  h->Sumw2();
  h->SetDirectory(nullptr);
  return h;
}

TH1D* make_purity_ratio(TH1D* mat, TH1D* den, const char* name)
{
  TH1D* h = static_cast<TH1D*>(mat->Clone(name));
  h->SetDirectory(nullptr);
  h->Divide(mat, den, 1.0, 1.0, "B");
  h->GetXaxis()->SetTitle("p_{T}^{reco, calib+smeared} [GeV]");
  h->GetYaxis()->SetTitle("Purity = matched reco / reco");
  h->SetMinimum(0.0);
  h->SetMaximum(1.05);
  h->SetLineWidth(2);
  return h;
}

void draw_compare(TH1D* h_raw, TH1D* h_truth, TH1D* h_reco)
{
  gStyle->SetOptStat(0);
  gSystem->mkdir("plots_purity_vz_pp", true);
  TCanvas c("c_weight_compare", "", 850, 650);
  c.SetLeftMargin(0.13);
  c.SetBottomMargin(0.12);

  TH1D* frame = static_cast<TH1D*>(h_raw->Clone("frame_weight_compare"));
  frame->Reset();
  frame->SetTitle("Baseline matching, weight comparison");
  frame->GetYaxis()->SetRangeUser(0.0, 1.05);
  frame->GetXaxis()->SetTitle("p_{T}^{reco, calib+smeared} [GeV]");
  frame->GetYaxis()->SetTitle("Purity = matched reco / reco");
  frame->Draw();

  h_raw->SetLineColor(kBlack);
  h_raw->SetMarkerColor(kBlack);
  h_raw->SetMarkerStyle(20);
  h_truth->SetLineColor(kRed + 1);
  h_truth->SetMarkerColor(kRed + 1);
  h_truth->SetMarkerStyle(24);
  h_reco->SetLineColor(kBlue + 1);
  h_reco->SetMarkerColor(kBlue + 1);
  h_reco->SetMarkerStyle(21);
  h_raw->Draw("E1 SAME");
  h_truth->Draw("E1 SAME");
  h_reco->Draw("E1 SAME");

  TLegend leg(0.16, 0.17, 0.72, 0.33);
  leg.SetBorderSize(0);
  leg.SetFillStyle(0);
  leg.AddEntry(h_raw, "stitch weight only", "lp");
  leg.AddEntry(h_truth, "current baseline: h_{vz}(truthvz)", "lp");
  leg.AddEntry(h_reco, "guarded h_{vz}(reco vz)", "lp");
  leg.Draw();

  c.SaveAs("plots_purity_vz_pp/baseline_weight_compare.png");
  c.SaveAs("plots_purity_vz_pp/baseline_weight_compare.pdf");
}

}  // namespace

void diagnostic_baseline_weight_compare_pp()
{
  TFile* fw = TFile::Open(UnfoldingWorkflowPP::weights_file(false), "READ");
  if (!fw || fw->IsZombie()) {
    std::cerr << "Cannot open " << UnfoldingWorkflowPP::weights_file(false) << std::endl;
    return;
  }
  TH1D* h_vz_in = static_cast<TH1D*>(fw->Get("h_vz_ratio"));
  if (!h_vz_in) {
    std::cerr << "Missing h_vz_ratio" << std::endl;
    fw->Close();
    return;
  }
  TH1D* h_vz = static_cast<TH1D*>(h_vz_in->Clone("h_vz_compare"));
  h_vz->SetDirectory(nullptr);
  fw->Close();

  TFile* f = TFile::Open(UnfoldingWorkflowPP::mc_tree_file(), "READ");
  if (!f || f->IsZombie()) {
    std::cerr << "Cannot open " << UnfoldingWorkflowPP::mc_tree_file() << std::endl;
    return;
  }
  TTree* tree = static_cast<TTree*>(f->Get("tree"));
  if (!tree) {
    std::cerr << "Missing tree" << std::endl;
    f->Close();
    return;
  }

  Float_t vz = 0.f;
  Float_t truthvz = 0.f;
  Double_t weight = 1.0;
  Bool_t isdijet = false;
  Int_t nJetsReco = 0;
  Int_t nJetsTruth = 0;
  Float_t re[kMaxJets] = {0.f};
  Float_t rptc[kMaxJets] = {0.f};
  Float_t reta[kMaxJets] = {0.f};
  Float_t rphi[kMaxJets] = {0.f};
  Float_t tpt[kMaxJets] = {0.f};
  Float_t teta[kMaxJets] = {0.f};
  Float_t tphi[kMaxJets] = {0.f};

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
  tree->SetBranchAddress("jet_reco_e", re);
  tree->SetBranchAddress("jet_reco_pt_calib", rptc);
  tree->SetBranchAddress("jet_reco_eta", reta);
  tree->SetBranchAddress("jet_reco_phi", rphi);
  tree->SetBranchAddress("nJetsTruth", &nJetsTruth);
  tree->SetBranchAddress("jet_truth_pt", tpt);
  tree->SetBranchAddress("jet_truth_eta", teta);
  tree->SetBranchAddress("jet_truth_phi", tphi);

  TH1D* den_raw = make_reco_hist("den_raw");
  TH1D* mat_raw = make_reco_hist("mat_raw");
  TH1D* den_truth = make_reco_hist("den_truth");
  TH1D* mat_truth = make_reco_hist("mat_truth");
  TH1D* den_reco = make_reco_hist("den_reco");
  TH1D* mat_reco = make_reco_hist("mat_reco");

  TRandom3 smear(1234);
  const double reco_lo = ptbinjet_calib_jettrig_pp[0];
  const double reco_hi = ptbinjet_calib_jettrig_pp[n_ptbinjet_calib_jettrig_pp];
  const double truth_lo = ptbinjet_truth_pp[0];
  const double truth_hi = ptbinjet_truth_pp[n_ptbinjet_truth_pp];

  auto fill = [&](TH1D* den, TH1D* mat, double w, const std::vector<int>& reco_ok,
                  const std::vector<Pair>& pairs, const Float_t* rs) {
    for (int ir : reco_ok) den->Fill(rs[ir], w);
    bool ru[kMaxJets] = {false};
    bool tu[kMaxJets] = {false};
    for (const Pair& p : pairs) {
      if (ru[p.ir] || tu[p.it]) continue;
      ru[p.ir] = true;
      tu[p.it] = true;
      mat->Fill(rs[p.ir], w);
    }
  };

  const Long64_t n = tree->GetEntries();
  std::cout << "diagnostic_baseline_weight_compare_pp: " << n << " entries" << std::endl;
  for (Long64_t i = 0; i < n; ++i) {
    tree->GetEntry(i);
    if (i % 500000 == 0) std::cout << "  entry " << i << " / " << n << std::endl;
    Float_t rs[kMaxJets] = {0.f};
    for (int j = 0; j < nJetsReco && j < kMaxJets; ++j) {
      const double s = rptc[j] * (1.0 + smear.Gaus(0.0, kAdditionalJERSmear));
      rs[j] = s > 0.0 ? static_cast<Float_t>(s) : 0.f;
    }

    if (!isdijet) continue;

    std::vector<int> reco_ok;
    std::vector<int> truth_ok;
    for (int j = 0; j < nJetsReco && j < kMaxJets; ++j) {
      if (re[j] < 0.f) continue;
      if (std::abs(static_cast<double>(reta[j])) >= kEta) continue;
      if (rs[j] < reco_lo || rs[j] >= reco_hi) continue;
      reco_ok.push_back(j);
    }
    for (int j = 0; j < nJetsTruth && j < kMaxJets; ++j) {
      if (std::abs(static_cast<double>(teta[j])) >= kEta) continue;
      if (tpt[j] < truth_lo || tpt[j] >= truth_hi) continue;
      truth_ok.push_back(j);
    }

    std::vector<Pair> pairs;
    pairs.reserve(reco_ok.size() * truth_ok.size());
    for (int ir : reco_ok) {
      for (int it : truth_ok) {
        const float r = delta_r(reta[ir], rphi[ir], teta[it], tphi[it]);
        if (r < kDR) pairs.push_back({ir, it, r});
      }
    }
    std::sort(pairs.begin(), pairs.end(), [](const Pair& a, const Pair& b) {
      return a.dr < b.dr;
    });

    fill(den_raw, mat_raw, weight, reco_ok, pairs, rs);
    fill(den_truth, mat_truth, weight * weight_current(h_vz, truthvz), reco_ok, pairs, rs);
    fill(den_reco, mat_reco, weight * weight_guarded(h_vz, vz), reco_ok, pairs, rs);
  }

  TH1D* p_raw = make_purity_ratio(mat_raw, den_raw, "p_raw");
  TH1D* p_truth = make_purity_ratio(mat_truth, den_truth, "p_truth");
  TH1D* p_reco = make_purity_ratio(mat_reco, den_reco, "p_reco");
  draw_compare(p_raw, p_truth, p_reco);

  TFile out("diagnostic_baseline_weight_compare_pp.root", "RECREATE");
  den_raw->Write(); mat_raw->Write(); p_raw->Write();
  den_truth->Write(); mat_truth->Write(); p_truth->Write();
  den_reco->Write(); mat_reco->Write(); p_reco->Write();
  out.Close();

  std::cout << "bin stitch_only current_truthvz corrected_recovz\n";
  for (int ib = 1; ib <= p_raw->GetNbinsX(); ++ib) {
    std::cout << p_raw->GetXaxis()->GetBinLowEdge(ib) << "-" << p_raw->GetXaxis()->GetBinUpEdge(ib)
              << " " << p_raw->GetBinContent(ib)
              << " " << p_truth->GetBinContent(ib)
              << " " << p_reco->GetBinContent(ib) << "\n";
  }

  f->Close();
}
