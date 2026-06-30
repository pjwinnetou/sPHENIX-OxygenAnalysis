#include <algorithm>
#include <cmath>
#include <iostream>
#include <vector>

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TPad.h"
#include "TRandom3.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TTree.h"

#include "../Headers/basicplotutils.h"
#include "unfolding_workflow_pp.h"

namespace {

constexpr int kMaxJetsNoVz = 300;
constexpr float kEtaNoVz = 0.7f;
constexpr float kMatchDRNoVz = 0.3f;

struct MatchNoVz {
  int ir = -1;
  int it = -1;
  float dr = 999.f;
};

float dphi_no_vz(float a, float b)
{
  float d = a - b;
  while (d > M_PI) d -= 2.f * M_PI;
  while (d < -M_PI) d += 2.f * M_PI;
  return d;
}

float match_metric_no_vz(float re, float rp, float te, float tp, float vz)
{
  const float de = re - te;
  const float dp = dphi_no_vz(rp, tp);
  if (vz > -990.f) return std::sqrt(de * de + dp * dp);
  return std::sqrt((de / 3.f) * (de / 3.f) + dp * dp);
}

TH1D* make_reco_no_vz(const char* name, const char* ytitle)
{
  TH1D* h = new TH1D(name, Form(";p_{T}^{reco, calib+smeared} [GeV];%s", ytitle),
                     n_ptbinjet_calib_jettrig_pp, ptbinjet_calib_jettrig_pp);
  h->Sumw2();
  h->SetDirectory(nullptr);
  return h;
}

TH1D* make_truth_no_vz(const char* name, const char* ytitle)
{
  TH1D* h = new TH1D(name, Form(";p_{T}^{truth} [GeV];%s", ytitle),
                     n_ptbinjet_truth_pp, ptbinjet_truth_pp);
  h->Sumw2();
  h->SetDirectory(nullptr);
  return h;
}

TH1D* make_ratio_no_vz(TH1D* num, TH1D* den, const char* name, const char* ytitle)
{
  TH1D* h = static_cast<TH1D*>(num->Clone(name));
  h->SetDirectory(nullptr);
  h->Divide(num, den, 1.0, 1.0, "B");
  h->GetYaxis()->SetTitle(ytitle);
  h->SetMinimum(0.0);
  h->SetMaximum(1.05);
  return h;
}

void draw_panel_no_vz(TH1D* total, TH1D* matched, TH1D* ratio,
                      const char* outname, const char* top_y,
                      const char* total_label, const char* matched_label)
{
  TCanvas c(Form("c_%s", outname), "", 850, 850);
  TPad p1("p1", "", 0, 0.32, 1, 1);
  TPad p2("p2", "", 0, 0, 1, 0.32);
  p1.SetLeftMargin(0.13); p1.SetRightMargin(0.04); p1.SetBottomMargin(0.02); p1.SetLogy();
  p2.SetLeftMargin(0.13); p2.SetRightMargin(0.04); p2.SetTopMargin(0.02); p2.SetBottomMargin(0.30); p2.SetGridy();
  c.cd(); p1.Draw(); p2.Draw();

  p1.cd();
  TH1D* ht = static_cast<TH1D*>(total->Clone(Form("ht_%s", outname)));
  TH1D* hm = static_cast<TH1D*>(matched->Clone(Form("hm_%s", outname)));
  ht->SetDirectory(nullptr);
  hm->SetDirectory(nullptr);
  ht->SetTitle("");
  ht->GetYaxis()->SetTitle(top_y);
  ht->GetXaxis()->SetLabelSize(0);
  ht->SetLineColor(kBlack); ht->SetMarkerColor(kBlack); ht->SetMarkerStyle(20); ht->SetLineWidth(2);
  hm->SetLineColor(kBlue + 1); hm->SetMarkerColor(kBlue + 1); hm->SetMarkerStyle(24); hm->SetLineWidth(2);
  const double ymax = std::max(ht->GetMaximum(), hm->GetMaximum());
  const double ymin = std::max(1e-12, std::min(ht->GetMinimum(1e-12), hm->GetMinimum(1e-12)) * 0.5);
  ht->GetYaxis()->SetRangeUser(ymin, ymax * 30.0);
  ht->Draw("E1");
  hm->Draw("E1 SAME");
  TLegend leg(0.17, 0.16, 0.55, 0.30);
  leg.SetBorderSize(0); leg.SetFillStyle(0);
  leg.AddEntry(ht, total_label, "lp");
  leg.AddEntry(hm, matched_label, "lp");
  leg.Draw();

  p2.cd();
  TH1D* hr = static_cast<TH1D*>(ratio->Clone(Form("hr_%s", outname)));
  hr->SetDirectory(nullptr);
  hr->SetTitle("");
  hr->SetLineColor(kRed + 1); hr->SetMarkerColor(kRed + 1); hr->SetMarkerStyle(20); hr->SetLineWidth(2);
  hr->GetYaxis()->SetRangeUser(0, 1.05);
  hr->GetXaxis()->SetTitleSize(0.10); hr->GetXaxis()->SetLabelSize(0.09);
  hr->GetYaxis()->SetTitleSize(0.09); hr->GetYaxis()->SetLabelSize(0.08); hr->GetYaxis()->SetTitleOffset(0.60);
  hr->Draw("E1");

  c.SaveAs(Form("plots_no_vz_weight_pp/%s.png", outname));
  c.SaveAs(Form("plots_no_vz_weight_pp/%s.pdf", outname));
}

}  // namespace

void make_purity_efficiency_no_vz_weight_pp()
{
  TFile f(UnfoldingWorkflowPP::mc_tree_file(), "READ");
  TTree* t = static_cast<TTree*>(f.Get("tree"));
  if (!t) {
    std::cerr << "Missing tree\n";
    return;
  }

  Float_t vz = 0.f;
  Double_t weight = 1.0;
  Bool_t isdijet = false;
  Int_t nR = 0;
  Int_t nT = 0;
  Float_t re[kMaxJetsNoVz] = {0.f};
  Float_t rptc[kMaxJetsNoVz] = {0.f};
  Float_t reta[kMaxJetsNoVz] = {0.f};
  Float_t rphi[kMaxJetsNoVz] = {0.f};
  Float_t tpt[kMaxJetsNoVz] = {0.f};
  Float_t teta[kMaxJetsNoVz] = {0.f};
  Float_t tphi[kMaxJetsNoVz] = {0.f};

  t->SetBranchStatus("*", 0);
  t->SetBranchStatus("vz", 1);
  t->SetBranchStatus("weight", 1);
  t->SetBranchStatus("isdijet", 1);
  t->SetBranchStatus("nJetsReco", 1);
  t->SetBranchStatus("jet_reco_e", 1);
  t->SetBranchStatus("jet_reco_pt_calib", 1);
  t->SetBranchStatus("jet_reco_eta", 1);
  t->SetBranchStatus("jet_reco_phi", 1);
  t->SetBranchStatus("nJetsTruth", 1);
  t->SetBranchStatus("jet_truth_pt", 1);
  t->SetBranchStatus("jet_truth_eta", 1);
  t->SetBranchStatus("jet_truth_phi", 1);
  t->SetBranchAddress("vz", &vz);
  t->SetBranchAddress("weight", &weight);
  t->SetBranchAddress("isdijet", &isdijet);
  t->SetBranchAddress("nJetsReco", &nR);
  t->SetBranchAddress("jet_reco_e", re);
  t->SetBranchAddress("jet_reco_pt_calib", rptc);
  t->SetBranchAddress("jet_reco_eta", reta);
  t->SetBranchAddress("jet_reco_phi", rphi);
  t->SetBranchAddress("nJetsTruth", &nT);
  t->SetBranchAddress("jet_truth_pt", tpt);
  t->SetBranchAddress("jet_truth_eta", teta);
  t->SetBranchAddress("jet_truth_phi", tphi);

  TH1D* h_reco_total = make_reco_no_vz("h_reco_total_mcweight", "MC-weighted reco jets");
  TH1D* h_reco_matched = make_reco_no_vz("h_reco_matched_mcweight", "MC-weighted reco jets");
  TH1D* h_truth_total = make_truth_no_vz("h_truth_total_mcweight", "MC-weighted truth jets");
  TH1D* h_truth_matched = make_truth_no_vz("h_truth_matched_mcweight", "MC-weighted truth jets");

  TRandom3 smear(1234);
  const double reco_lo = ptbinjet_calib_jettrig_pp[0];
  const double reco_hi = ptbinjet_calib_jettrig_pp[n_ptbinjet_calib_jettrig_pp];
  const double truth_lo = ptbinjet_truth_pp[0];
  const double truth_hi = ptbinjet_truth_pp[n_ptbinjet_truth_pp];

  const Long64_t n = t->GetEntries();
  std::cout << "make_purity_efficiency_no_vz_weight_pp: " << n << " entries\n";
  for (Long64_t i = 0; i < n; ++i) {
    if (i % 1000000 == 0) std::cout << "  entry " << i << " / " << n << std::endl;
    t->GetEntry(i);

    Float_t rs[kMaxJetsNoVz] = {0.f};
    for (int j = 0; j < nR && j < kMaxJetsNoVz; ++j) {
      const double s = rptc[j] * (1.0 + smear.Gaus(0.0, kAdditionalJERSmear));
      rs[j] = s > 0.0 ? static_cast<Float_t>(s) : 0.f;
    }

    std::vector<int> truth_ok;
    truth_ok.reserve(nT);
    for (int j = 0; j < nT && j < kMaxJetsNoVz; ++j) {
      if (std::abs(static_cast<double>(teta[j])) >= kEtaNoVz) continue;
      if (tpt[j] < truth_lo || tpt[j] >= truth_hi) continue;
      truth_ok.push_back(j);
      h_truth_total->Fill(tpt[j], weight);
    }

    if (!isdijet) continue;

    std::vector<int> reco_ok;
    reco_ok.reserve(nR);
    for (int j = 0; j < nR && j < kMaxJetsNoVz; ++j) {
      if (re[j] < 0.f) continue;
      if (std::abs(static_cast<double>(reta[j])) >= kEtaNoVz) continue;
      if (rs[j] < reco_lo || rs[j] >= reco_hi) continue;
      reco_ok.push_back(j);
    }

    std::vector<MatchNoVz> pairs;
    pairs.reserve(reco_ok.size() * truth_ok.size());
    for (int ir : reco_ok) {
      for (int it : truth_ok) {
        const float dr = match_metric_no_vz(reta[ir], rphi[ir], teta[it], tphi[it], vz);
        if (dr < kMatchDRNoVz) pairs.push_back({ir, it, dr});
      }
    }
    std::sort(pairs.begin(), pairs.end(), [](const MatchNoVz& a, const MatchNoVz& b) {
      return a.dr < b.dr;
    });

    bool reco_used[kMaxJetsNoVz] = {false};
    bool truth_used[kMaxJetsNoVz] = {false};
    for (const MatchNoVz& p : pairs) {
      if (reco_used[p.ir] || truth_used[p.it]) continue;
      reco_used[p.ir] = true;
      truth_used[p.it] = true;
      h_reco_matched->Fill(rs[p.ir], weight);
      h_truth_matched->Fill(tpt[p.it], weight);
    }
    for (int ir : reco_ok) h_reco_total->Fill(rs[ir], weight);
  }

  TH1D* h_purity = make_ratio_no_vz(h_reco_matched, h_reco_total, "h_purity_mcweight", "Purity");
  TH1D* h_efficiency = make_ratio_no_vz(h_truth_matched, h_truth_total, "h_efficiency_mcweight", "Efficiency");

  TFile out("purity_efficiency_no_vz_weight_pp.root", "RECREATE");
  h_reco_total->Write();
  h_reco_matched->Write();
  h_purity->Write();
  h_truth_total->Write();
  h_truth_matched->Write();
  h_efficiency->Write();
  out.Close();

  gStyle->SetOptStat(0);
  gSystem->mkdir("plots_no_vz_weight_pp", true);
  draw_panel_no_vz(h_reco_total, h_reco_matched, h_purity,
                   "purity_no_vz_weight", "MC-weighted reco jets", "all reco", "matched reco");
  draw_panel_no_vz(h_truth_total, h_truth_matched, h_efficiency,
                   "efficiency_no_vz_weight", "MC-weighted truth jets", "all truth", "matched truth");

  std::cout << "Purity\n";
  for (int ib = 1; ib <= h_purity->GetNbinsX(); ++ib) {
    std::cout << h_purity->GetXaxis()->GetBinLowEdge(ib) << "-"
              << h_purity->GetXaxis()->GetBinUpEdge(ib) << " "
              << h_purity->GetBinContent(ib) << "\n";
  }
  std::cout << "Efficiency\n";
  for (int ib = 1; ib <= h_efficiency->GetNbinsX(); ++ib) {
    std::cout << h_efficiency->GetXaxis()->GetBinLowEdge(ib) << "-"
              << h_efficiency->GetXaxis()->GetBinUpEdge(ib) << " "
              << h_efficiency->GetBinContent(ib) << "\n";
  }
}
