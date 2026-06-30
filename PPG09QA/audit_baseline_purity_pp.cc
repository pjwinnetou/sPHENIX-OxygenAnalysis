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

constexpr int kMaxJetsAudit = 300;
constexpr float kEtaAudit = 0.7f;
constexpr float kMatchDRAudit = 0.3f;

struct PairAudit {
  int ir = -1;
  int it = -1;
  float dr = 999.f;
};

float audit_dphi(float a, float b)
{
  float d = a - b;
  while (d > M_PI) d -= 2.f * M_PI;
  while (d < -M_PI) d += 2.f * M_PI;
  return d;
}

float audit_dr(float re, float rp, float te, float tp)
{
  const float de = re - te;
  const float dp = audit_dphi(rp, tp);
  return std::sqrt(de * de + dp * dp);
}

float audit_baseline_metric(float re, float rp, float te, float tp, float vz)
{
  const float de = re - te;
  const float dp = audit_dphi(rp, tp);
  if (vz > -990.f) return std::sqrt(de * de + dp * dp);
  return std::sqrt((de / 3.f) * (de / 3.f) + dp * dp);
}

double audit_vz_weight_current(TH1D* h, double x)
{
  if (!h) return 1.0;
  const double y = h->GetBinContent(h->FindBin(x));
  return y > 0.0 ? y : 1.0;
}

TH1D* audit_hist(const char* name)
{
  TH1D* h = new TH1D(name, "", n_ptbinjet_calib_jettrig_pp, ptbinjet_calib_jettrig_pp);
  h->Sumw2();
  h->SetDirectory(nullptr);
  return h;
}

TH1D* audit_ratio(TH1D* mat, TH1D* den, const char* name)
{
  TH1D* h = static_cast<TH1D*>(mat->Clone(name));
  h->SetDirectory(nullptr);
  h->Divide(mat, den, 1.0, 1.0, "B");
  h->GetXaxis()->SetTitle("p_{T}^{reco, calib+smeared} [GeV]");
  h->GetYaxis()->SetTitle("matched reco / all reco");
  h->SetMinimum(0.0);
  h->SetMaximum(1.05);
  h->SetLineWidth(2);
  return h;
}

void audit_fill(TH1D* den, TH1D* mat, double w, const std::vector<int>& reco_ok,
                const std::vector<PairAudit>& pairs, const Float_t* rs)
{
  for (int ir : reco_ok) den->Fill(rs[ir], w);

  bool reco_used[kMaxJetsAudit] = {false};
  bool truth_used[kMaxJetsAudit] = {false};
  for (const PairAudit& p : pairs) {
    if (reco_used[p.ir] || truth_used[p.it]) continue;
    reco_used[p.ir] = true;
    truth_used[p.it] = true;
    mat->Fill(rs[p.ir], w);
  }
}

void audit_style(TH1D* h, Color_t color, Style_t marker)
{
  h->SetLineColor(color);
  h->SetMarkerColor(color);
  h->SetMarkerStyle(marker);
  h->SetLineWidth(2);
}

}  // namespace

void audit_baseline_purity_pp()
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
  TH1D* h_vz = static_cast<TH1D*>(h_vz_in->Clone("h_vz_audit"));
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
  Int_t nR = 0;
  Int_t nT = 0;
  Float_t re[kMaxJetsAudit] = {0.f};
  Float_t rptc[kMaxJetsAudit] = {0.f};
  Float_t reta[kMaxJetsAudit] = {0.f};
  Float_t rphi[kMaxJetsAudit] = {0.f};
  Float_t tpt[kMaxJetsAudit] = {0.f};
  Float_t teta[kMaxJetsAudit] = {0.f};
  Float_t tphi[kMaxJetsAudit] = {0.f};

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
  tree->SetBranchAddress("nJetsReco", &nR);
  tree->SetBranchAddress("jet_reco_e", re);
  tree->SetBranchAddress("jet_reco_pt_calib", rptc);
  tree->SetBranchAddress("jet_reco_eta", reta);
  tree->SetBranchAddress("jet_reco_phi", rphi);
  tree->SetBranchAddress("nJetsTruth", &nT);
  tree->SetBranchAddress("jet_truth_pt", tpt);
  tree->SetBranchAddress("jet_truth_eta", teta);
  tree->SetBranchAddress("jet_truth_phi", tphi);

  TH1D* den_count = audit_hist("den_count");
  TH1D* mat_count = audit_hist("mat_count");
  TH1D* den_stitch = audit_hist("den_stitch");
  TH1D* mat_stitch = audit_hist("mat_stitch");
  TH1D* den_base_dr = audit_hist("den_base_dr");
  TH1D* mat_base_dr = audit_hist("mat_base_dr");
  TH1D* den_base_metric = audit_hist("den_base_metric");
  TH1D* mat_base_metric = audit_hist("mat_base_metric");
  TH1D* den_base_metric_goodvz = audit_hist("den_base_metric_goodvz");
  TH1D* mat_base_metric_goodvz = audit_hist("mat_base_metric_goodvz");
  TH1D* den_base_metric_badvz = audit_hist("den_base_metric_badvz");
  TH1D* mat_base_metric_badvz = audit_hist("mat_base_metric_badvz");

  TRandom3 smear(1234);
  const double reco_lo = ptbinjet_calib_jettrig_pp[0];
  const double reco_hi = ptbinjet_calib_jettrig_pp[n_ptbinjet_calib_jettrig_pp];
  const double truth_lo = ptbinjet_truth_pp[0];
  const double truth_hi = ptbinjet_truth_pp[n_ptbinjet_truth_pp];

  Long64_t n_dijet = 0;
  Long64_t n_dijet_bad_vz = 0;
  const Long64_t n = tree->GetEntries();
  std::cout << "audit_baseline_purity_pp: " << n << " entries" << std::endl;
  for (Long64_t i = 0; i < n; ++i) {
    tree->GetEntry(i);
    if (i % 500000 == 0) std::cout << "  entry " << i << " / " << n << std::endl;

    Float_t rs[kMaxJetsAudit] = {0.f};
    for (int j = 0; j < nR && j < kMaxJetsAudit; ++j) {
      const double s = rptc[j] * (1.0 + smear.Gaus(0.0, kAdditionalJERSmear));
      rs[j] = s > 0.0 ? static_cast<Float_t>(s) : 0.f;
    }

    const double w_base = weight * audit_vz_weight_current(h_vz, truthvz);
    if (w_base <= 0.0) continue;
    if (!isdijet) continue;
    ++n_dijet;
    const bool bad_vz = (vz <= -990.f);
    if (bad_vz) ++n_dijet_bad_vz;

    std::vector<int> reco_ok;
    std::vector<int> truth_ok;
    for (int j = 0; j < nR && j < kMaxJetsAudit; ++j) {
      if (re[j] < 0.f) continue;
      if (std::abs(static_cast<double>(reta[j])) >= kEtaAudit) continue;
      if (rs[j] < reco_lo || rs[j] >= reco_hi) continue;
      reco_ok.push_back(j);
    }
    for (int j = 0; j < nT && j < kMaxJetsAudit; ++j) {
      if (std::abs(static_cast<double>(teta[j])) >= kEtaAudit) continue;
      if (tpt[j] < truth_lo || tpt[j] >= truth_hi) continue;
      truth_ok.push_back(j);
    }

    std::vector<PairAudit> pairs_dr;
    std::vector<PairAudit> pairs_base_metric;
    pairs_dr.reserve(reco_ok.size() * truth_ok.size());
    pairs_base_metric.reserve(reco_ok.size() * truth_ok.size());
    for (int ir : reco_ok) {
      for (int it : truth_ok) {
        const float r_dr = audit_dr(reta[ir], rphi[ir], teta[it], tphi[it]);
        if (r_dr < kMatchDRAudit) pairs_dr.push_back({ir, it, r_dr});
        const float r_base = audit_baseline_metric(reta[ir], rphi[ir], teta[it], tphi[it], vz);
        if (r_base < kMatchDRAudit) pairs_base_metric.push_back({ir, it, r_base});
      }
    }
    std::sort(pairs_dr.begin(), pairs_dr.end(), [](const PairAudit& a, const PairAudit& b) {
      return a.dr < b.dr;
    });
    std::sort(pairs_base_metric.begin(), pairs_base_metric.end(), [](const PairAudit& a, const PairAudit& b) {
      return a.dr < b.dr;
    });

    audit_fill(den_count, mat_count, 1.0, reco_ok, pairs_dr, rs);
    audit_fill(den_stitch, mat_stitch, weight, reco_ok, pairs_dr, rs);
    audit_fill(den_base_dr, mat_base_dr, w_base, reco_ok, pairs_dr, rs);
    audit_fill(den_base_metric, mat_base_metric, w_base, reco_ok, pairs_base_metric, rs);
    if (bad_vz) {
      audit_fill(den_base_metric_badvz, mat_base_metric_badvz, w_base, reco_ok, pairs_base_metric, rs);
    } else {
      audit_fill(den_base_metric_goodvz, mat_base_metric_goodvz, w_base, reco_ok, pairs_base_metric, rs);
    }
  }

  TH1D* p_count = audit_ratio(mat_count, den_count, "p_count");
  TH1D* p_stitch = audit_ratio(mat_stitch, den_stitch, "p_stitch");
  TH1D* p_base_dr = audit_ratio(mat_base_dr, den_base_dr, "p_base_dr");
  TH1D* p_base_metric = audit_ratio(mat_base_metric, den_base_metric, "p_base_metric");
  TH1D* p_base_goodvz = audit_ratio(mat_base_metric_goodvz, den_base_metric_goodvz, "p_base_goodvz");
  TH1D* p_base_badvz = audit_ratio(mat_base_metric_badvz, den_base_metric_badvz, "p_base_badvz");

  gStyle->SetOptStat(0);
  gSystem->mkdir("plots_purity_audit_pp", true);
  TCanvas c("c_audit", "", 900, 700);
  c.SetLeftMargin(0.13);
  c.SetBottomMargin(0.12);
  TH1D* frame = static_cast<TH1D*>(p_count->Clone("frame_audit"));
  frame->Reset();
  frame->SetTitle("Purity audit: same reco/truth lists, controlled choices");
  frame->GetYaxis()->SetRangeUser(0.0, 1.05);
  frame->GetXaxis()->SetTitle("p_{T}^{reco, calib+smeared} [GeV]");
  frame->GetYaxis()->SetTitle("matched reco / all reco");
  frame->Draw();
  audit_style(p_count, kBlack, 20);
  audit_style(p_stitch, kGreen + 2, 21);
  audit_style(p_base_dr, kBlue + 1, 22);
  audit_style(p_base_metric, kRed + 1, 24);
  p_count->Draw("E1 SAME");
  p_stitch->Draw("E1 SAME");
  p_base_dr->Draw("E1 SAME");
  p_base_metric->Draw("E1 SAME");
  TLegend leg(0.16, 0.17, 0.72, 0.36);
  leg.SetBorderSize(0);
  leg.SetFillStyle(0);
  leg.AddEntry(p_count, "unweighted count, normal #DeltaR", "lp");
  leg.AddEntry(p_stitch, "stitch weight only, normal #DeltaR", "lp");
  leg.AddEntry(p_base_dr, "baseline weight h_{vz}(truthvz), normal #DeltaR", "lp");
  leg.AddEntry(p_base_metric, "baseline weight + actual baseline metric", "lp");
  leg.Draw();
  c.SaveAs("plots_purity_audit_pp/purity_audit_controlled.png");
  c.SaveAs("plots_purity_audit_pp/purity_audit_controlled.pdf");

  TCanvas c2("c_audit_vzsplit", "", 900, 700);
  c2.SetLeftMargin(0.13);
  c2.SetBottomMargin(0.12);
  TH1D* frame2 = static_cast<TH1D*>(p_base_metric->Clone("frame_audit_vzsplit"));
  frame2->Reset();
  frame2->SetTitle("Actual baseline metric split by vz sentinel");
  frame2->GetYaxis()->SetRangeUser(0.0, 1.05);
  frame2->GetXaxis()->SetTitle("p_{T}^{reco, calib+smeared} [GeV]");
  frame2->GetYaxis()->SetTitle("matched reco / all reco");
  frame2->Draw();
  audit_style(p_base_metric, kRed + 1, 24);
  audit_style(p_base_goodvz, kBlue + 1, 20);
  audit_style(p_base_badvz, kMagenta + 2, 25);
  p_base_metric->Draw("E1 SAME");
  p_base_goodvz->Draw("E1 SAME");
  p_base_badvz->Draw("E1 SAME");
  TLegend leg2(0.16, 0.17, 0.72, 0.32);
  leg2.SetBorderSize(0);
  leg2.SetFillStyle(0);
  leg2.AddEntry(p_base_metric, "all baseline events", "lp");
  leg2.AddEntry(p_base_goodvz, "vz > -990: normal #DeltaR", "lp");
  leg2.AddEntry(p_base_badvz, "vz <= -990: eta/3 fallback metric", "lp");
  leg2.Draw();
  c2.SaveAs("plots_purity_audit_pp/purity_audit_vzsentinel_split.png");
  c2.SaveAs("plots_purity_audit_pp/purity_audit_vzsentinel_split.pdf");

  TFile out("audit_baseline_purity_pp.root", "RECREATE");
  den_count->Write(); mat_count->Write(); p_count->Write();
  den_stitch->Write(); mat_stitch->Write(); p_stitch->Write();
  den_base_dr->Write(); mat_base_dr->Write(); p_base_dr->Write();
  den_base_metric->Write(); mat_base_metric->Write(); p_base_metric->Write();
  den_base_metric_goodvz->Write(); mat_base_metric_goodvz->Write(); p_base_goodvz->Write();
  den_base_metric_badvz->Write(); mat_base_metric_badvz->Write(); p_base_badvz->Write();
  out.Close();

  std::cout << "dijet=" << n_dijet << " bad_vz_sentinel=" << n_dijet_bad_vz
            << " frac=" << (n_dijet > 0 ? static_cast<double>(n_dijet_bad_vz) / n_dijet : 0.0) << "\n";
  std::cout << "bin count stitch base_dr base_actual goodvz_actual badvz_actual\n";
  for (int ib = 1; ib <= p_count->GetNbinsX(); ++ib) {
    std::cout << p_count->GetXaxis()->GetBinLowEdge(ib) << "-" << p_count->GetXaxis()->GetBinUpEdge(ib)
              << " " << p_count->GetBinContent(ib)
              << " " << p_stitch->GetBinContent(ib)
              << " " << p_base_dr->GetBinContent(ib)
              << " " << p_base_metric->GetBinContent(ib)
              << " " << p_base_goodvz->GetBinContent(ib)
              << " " << p_base_badvz->GetBinContent(ib) << "\n";
  }

  f->Close();
}
