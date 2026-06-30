// diagnostic_purity_notrutheta_baseline_pp.cc
//
// Compares two purity definitions using the same event loop and reco selection
// as makeunfolding_baseline_pp.cc:
//
//   standard   : match reco to truth where |eta_truth| < 0.7  (baseline behaviour)
//   notrutheta : match reco to truth with NO eta cut on truth (this study)
//
// Reco selection identical to baseline:
//   jet_reco_e >= 0, |eta_reco| < 0.7, check_bad_jet_eta, smeared pT in range.
// dR < 0.3, greedy 1-to-1, JER smear 10%, vz weight from truthvz.
//
// Supports parallel processing via fork (same pattern as makeunfolding_baseline_pp.cc).
// Usage: diagnostic_purity_notrutheta_baseline_pp(nworkers)

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <string>
#include <vector>
#include <sys/wait.h>
#include <unistd.h>

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TLine.h"
#include "TRandom3.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TTree.h"

#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "../Headers/basicplotutils.h"
#include "unfolding_workflow_pp.h"

namespace {

constexpr int   kDiagMaxJets  = 300;
constexpr float kDiagEtaCut   = 0.7f;
constexpr float kDiagMatchDR  = 0.3f;

struct DiagMatchPair {
  int ireco  = -1;
  int itruth = -1;
  float dr   = 999.f;
};

float diag_dphi(float a, float b)
{
  float d = a - b;
  while (d >  M_PI) d -= 2.0f * M_PI;
  while (d < -M_PI) d += 2.0f * M_PI;
  return d;
}

float diag_dR(float eta1, float phi1, float eta2, float phi2, float reco_vz)
{
  const float deta = eta1 - eta2;
  const float dphi = diag_dphi(phi1, phi2);
  if (reco_vz > -990.0f)
    return std::sqrt(deta * deta + dphi * dphi);
  const float deta_ell = deta / 3.0f;
  return std::sqrt(deta_ell * deta_ell + dphi * dphi);
}

double diag_vz_weight(TH1D* h, double x)
{
  if (!h) return 1.0;
  const int bin = h->FindBin(x);
  if (bin < 1 || bin > h->GetNbinsX()) return 1.0;
  const double w = h->GetBinContent(bin);
  return w > 0.0 ? w : 1.0;
}

struct DiagHistSet {
  TH1D* h_reco_total_std;
  TH1D* h_reco_match_std;
  TH1D* h_reco_total_nte;
  TH1D* h_reco_match_nte;
  TH1D* h_reco_total_dphi03; // no truth eta cut, accept if dR<0.3 OR |dphi|<0.3
  TH1D* h_reco_match_dphi03;
  TH1D* h_fake_nte_mindR;    // min dR to nearest truth jet for unmatched-nte reco jets
  TH1D* h_fake_nte_dphi;    // |dphi| to nearest truth jet for unmatched-nte reco jets
};

DiagHistSet book_diag_hists()
{
  auto mh = [](const char* name) -> TH1D* {
    TH1D* h = new TH1D(name, "", n_ptbinjet_calib_jettrig_pp, ptbinjet_calib_jettrig_pp);
    h->Sumw2();
    h->SetDirectory(nullptr);
    return h;
  };
  TH1D* h_mindR = new TH1D("h_fake_nte_mindR", ";min #DeltaR to nearest truth jet;weighted counts",
                             60, 0.0, 3.0);
  h_mindR->Sumw2();
  h_mindR->SetDirectory(nullptr);
  TH1D* h_dphi = new TH1D("h_fake_nte_dphi", ";|#Delta#phi| to nearest truth jet;weighted counts",
                            64, 0.0, M_PI);
  h_dphi->Sumw2(); h_dphi->SetDirectory(nullptr);
  return { mh("h_reco_total_std"),     mh("h_reco_match_std"),
           mh("h_reco_total_nte"),     mh("h_reco_match_nte"),
           mh("h_reco_total_dphi03"), mh("h_reco_match_dphi03"),
           h_mindR, h_dphi };
}

void write_diag_hists(TFile* f, DiagHistSet& hs)
{
  f->cd();
  hs.h_reco_total_std->Write();
  hs.h_reco_match_std->Write();
  hs.h_reco_total_nte->Write();
  hs.h_reco_match_nte->Write();
  hs.h_reco_total_dphi03->Write();
  hs.h_reco_match_dphi03->Write();
  hs.h_fake_nte_mindR->Write();
  hs.h_fake_nte_dphi->Write();
}

bool add_diag_hists(DiagHistSet& hs, TFile* fin)
{
  auto add = [&](TH1D* h, const char* name) -> bool {
    TH1D* src = static_cast<TH1D*>(fin->Get(name));
    if (!src) return false;
    h->Add(src);
    return true;
  };
  return add(hs.h_reco_total_std, "h_reco_total_std") &&
         add(hs.h_reco_match_std, "h_reco_match_std") &&
         add(hs.h_reco_total_nte, "h_reco_total_nte") &&
         add(hs.h_reco_match_nte, "h_reco_match_nte") &&
         add(hs.h_reco_total_dphi03, "h_reco_total_dphi03") &&
         add(hs.h_reco_match_dphi03, "h_reco_match_dphi03") &&
         add(hs.h_fake_nte_mindR,   "h_fake_nte_mindR") &&
         add(hs.h_fake_nte_dphi,    "h_fake_nte_dphi");
}

bool run_diag_range(const Long64_t start, const Long64_t end,
                    const Long64_t skip_gaus,
                    TH1D* h_vz_ratio, DiagHistSet& hs)
{
  const double reco_pt_lo  = ptbinjet_calib_jettrig_pp[0];
  const double reco_pt_hi  = ptbinjet_calib_jettrig_pp[n_ptbinjet_calib_jettrig_pp];
  const double truth_pt_lo = ptbinjet_truth_pp[0];
  const double truth_pt_hi = ptbinjet_truth_pp[n_ptbinjet_truth_pp];

  TFile* fmc = TFile::Open(UnfoldingWorkflowPP::mc_tree_file(), "READ");
  if (!fmc || fmc->IsZombie()) return false;
  TTree* tree = static_cast<TTree*>(fmc->Get("tree"));
  if (!tree) { fmc->Close(); return false; }

  Float_t  mc_vz = 0.f, mc_truthvz = 0.f;
  Double_t mc_weight = 1.0;
  Int_t    nJetsReco = 0, nJetsTruth = 0;
  Float_t  jet_reco_e[kDiagMaxJets]        = {0.f};
  Float_t  jet_reco_pt_calib[kDiagMaxJets] = {0.f};
  Float_t  jet_reco_eta[kDiagMaxJets]      = {0.f};
  Float_t  jet_reco_phi[kDiagMaxJets]      = {0.f};
  Float_t  jet_truth_pt[kDiagMaxJets]      = {0.f};
  Float_t  jet_truth_eta[kDiagMaxJets]     = {0.f};
  Float_t  jet_truth_phi[kDiagMaxJets]     = {0.f};

  tree->SetBranchStatus("*", 0);
  if (!tree->GetBranch("truthvz")) { fmc->Close(); return false; }
  tree->SetBranchStatus("vz",                1); tree->SetBranchAddress("vz",                &mc_vz);
  tree->SetBranchStatus("truthvz",           1); tree->SetBranchAddress("truthvz",           &mc_truthvz);
  tree->SetBranchStatus("weight",            1); tree->SetBranchAddress("weight",            &mc_weight);
  tree->SetBranchStatus("nJetsReco",         1); tree->SetBranchAddress("nJetsReco",         &nJetsReco);
  tree->SetBranchStatus("jet_reco_e",        1); tree->SetBranchAddress("jet_reco_e",        jet_reco_e);
  tree->SetBranchStatus("jet_reco_pt_calib", 1); tree->SetBranchAddress("jet_reco_pt_calib", jet_reco_pt_calib);
  tree->SetBranchStatus("jet_reco_eta",      1); tree->SetBranchAddress("jet_reco_eta",      jet_reco_eta);
  tree->SetBranchStatus("jet_reco_phi",      1); tree->SetBranchAddress("jet_reco_phi",      jet_reco_phi);
  tree->SetBranchStatus("nJetsTruth",        1); tree->SetBranchAddress("nJetsTruth",        &nJetsTruth);
  tree->SetBranchStatus("jet_truth_pt",      1); tree->SetBranchAddress("jet_truth_pt",      jet_truth_pt);
  tree->SetBranchStatus("jet_truth_eta",     1); tree->SetBranchAddress("jet_truth_eta",     jet_truth_eta);
  tree->SetBranchStatus("jet_truth_phi",     1); tree->SetBranchAddress("jet_truth_phi",     jet_truth_phi);

  TRandom3 rng(1234);
  for (Long64_t k = 0; k < skip_gaus; ++k) rng.Gaus(0.0, kAdditionalJERSmear);

  for (Long64_t i = start; i < end; ++i) {
    tree->GetEntry(i);

    Float_t pt_smeared[kDiagMaxJets] = {0.f};
    for (int j = 0; j < nJetsReco && j < kDiagMaxJets; ++j) {
      const double s = jet_reco_pt_calib[j] * (1.0 + rng.Gaus(0.0, kAdditionalJERSmear));
      pt_smeared[j] = (s > 0.0) ? static_cast<float>(s) : 0.0f;
    }

    const double w = mc_weight * diag_vz_weight(h_vz_ratio, static_cast<double>(mc_truthvz));
    if (w <= 0.0) continue;

    const float vz_for_etacut = (mc_vz < -990.f) ? 0.f : mc_vz;
    std::vector<int> reco_ok;
    reco_ok.reserve(nJetsReco);
    for (int j = 0; j < nJetsReco && j < kDiagMaxJets; ++j) {
      if (jet_reco_e[j] < 0.f) continue;
      if (std::abs(static_cast<double>(jet_reco_eta[j])) >= static_cast<double>(kDiagEtaCut)) continue;
      if (check_bad_jet_eta(jet_reco_eta[j], vz_for_etacut, 0.4f)) continue;
      const double pt_s = static_cast<double>(pt_smeared[j]);
      if (pt_s < reco_pt_lo || pt_s >= reco_pt_hi) continue;
      reco_ok.push_back(j);
    }

    // truth candidates: nte = all in pT range; std = also |eta| < 0.7
    std::vector<int> truth_std, truth_nte;
    truth_std.reserve(nJetsTruth);
    truth_nte.reserve(nJetsTruth);
    for (int j = 0; j < nJetsTruth && j < kDiagMaxJets; ++j) {
      if (jet_truth_pt[j] < truth_pt_lo || jet_truth_pt[j] >= truth_pt_hi) continue;
      truth_nte.push_back(j);
      if (std::abs(static_cast<double>(jet_truth_eta[j])) < static_cast<double>(kDiagEtaCut))
        truth_std.push_back(j);
    }

    auto fill_purity = [&](const std::vector<int>& truth_cands,
                           TH1D* h_total, TH1D* h_matched,
                           bool record_fake_mindR) {
      for (int ir : reco_ok)
        h_total->Fill(static_cast<double>(pt_smeared[ir]), w);

      std::vector<DiagMatchPair> pairs;
      pairs.reserve(reco_ok.size() * truth_cands.size());
      for (int ir : reco_ok) {
        for (int it : truth_cands) {
          const float metric = diag_dR(jet_reco_eta[ir], jet_reco_phi[ir],
                                       jet_truth_eta[it], jet_truth_phi[it], mc_vz);
          if (metric < kDiagMatchDR) pairs.push_back({ir, it, metric});
        }
      }
      std::sort(pairs.begin(), pairs.end(), [](const DiagMatchPair& a, const DiagMatchPair& b) {
        return a.dr < b.dr;
      });

      bool reco_used[kDiagMaxJets]  = {false};
      bool truth_used[kDiagMaxJets] = {false};
      for (const DiagMatchPair& p : pairs) {
        if (reco_used[p.ireco] || truth_used[p.itruth]) continue;
        reco_used[p.ireco]   = true;
        truth_used[p.itruth] = true;
        h_matched->Fill(static_cast<double>(pt_smeared[p.ireco]), w);
      }

      // For still-unmatched reco jets, find nearest truth (no pT/eta cut) and record dR + |dphi|
      if (record_fake_mindR) {
        for (int ir : reco_ok) {
          if (reco_used[ir]) continue;
          float min_dr = 999.f;
          int   nearest_jt = -1;
          for (int jt = 0; jt < nJetsTruth && jt < kDiagMaxJets; ++jt) {
            const float dr = diag_dR(jet_reco_eta[ir], jet_reco_phi[ir],
                                     jet_truth_eta[jt], jet_truth_phi[jt], mc_vz);
            if (dr < min_dr) { min_dr = dr; nearest_jt = jt; }
          }
          if (nearest_jt >= 0) {
            hs.h_fake_nte_mindR->Fill(static_cast<double>(min_dr), w);
            const float adphi = std::abs(diag_dphi(jet_reco_phi[ir], jet_truth_phi[nearest_jt]));
            hs.h_fake_nte_dphi->Fill(static_cast<double>(adphi), w);
          }
        }
      }
    };

    fill_purity(truth_std, hs.h_reco_total_std, hs.h_reco_match_std, false);
    fill_purity(truth_nte, hs.h_reco_total_nte, hs.h_reco_match_nte, true);

    // Third curve: no truth eta cut, accept if dR<0.3 OR |dphi|<0.3
    {
      for (int ir : reco_ok)
        hs.h_reco_total_dphi03->Fill(static_cast<double>(pt_smeared[ir]), w);

      std::vector<DiagMatchPair> pairs3;
      pairs3.reserve(reco_ok.size() * truth_nte.size());
      for (int ir : reco_ok) {
        for (int it : truth_nte) {
          const float dr   = diag_dR(jet_reco_eta[ir], jet_reco_phi[ir],
                                     jet_truth_eta[it], jet_truth_phi[it], mc_vz);
          const float adph = std::abs(diag_dphi(jet_reco_phi[ir], jet_truth_phi[it]));
          if (dr < kDiagMatchDR || adph < kDiagMatchDR)
            pairs3.push_back({ir, it, dr});
        }
      }
      std::sort(pairs3.begin(), pairs3.end(), [](const DiagMatchPair& a, const DiagMatchPair& b) {
        return a.dr < b.dr;
      });
      bool reco_used3[kDiagMaxJets]  = {false};
      bool truth_used3[kDiagMaxJets] = {false};
      for (const DiagMatchPair& p : pairs3) {
        if (reco_used3[p.ireco] || truth_used3[p.itruth]) continue;
        reco_used3[p.ireco]   = true;
        truth_used3[p.itruth] = true;
        hs.h_reco_match_dphi03->Fill(static_cast<double>(pt_smeared[p.ireco]), w);
      }
    }
  }

  fmc->Close();
  return true;
}

} // namespace

void diagnostic_purity_notrutheta_baseline_pp(int nworkers = 1)
{
  gStyle->SetOptStat(0);

  // --- vz reweight ---
  TFile* fvz = TFile::Open("b59_input_zvertexreweight.root", "READ");
  if (!fvz || fvz->IsZombie()) {
    std::cerr << "Cannot open b59_input_zvertexreweight.root" << std::endl;
    return;
  }
  TH1D* h_vz_ratio_in = static_cast<TH1D*>(fvz->Get("h_zvertex_reweight"));
  if (!h_vz_ratio_in) {
    std::cerr << "Missing h_zvertex_reweight" << std::endl;
    fvz->Close();
    return;
  }
  TH1D* h_vz_ratio = static_cast<TH1D*>(h_vz_ratio_in->Clone("h_vz_ratio_diagnte"));
  h_vz_ratio->SetDirectory(nullptr);
  fvz->Close();

  // --- Scan tree for entry count and RNG offsets ---
  TFile* fmc_scan = TFile::Open(UnfoldingWorkflowPP::mc_tree_file(), "READ");
  if (!fmc_scan || fmc_scan->IsZombie()) {
    std::cerr << "Cannot open MC tree" << std::endl;
    return;
  }
  TTree* tree_scan = static_cast<TTree*>(fmc_scan->Get("tree"));
  if (!tree_scan) {
    std::cerr << "Cannot find tree" << std::endl;
    fmc_scan->Close();
    return;
  }
  const Long64_t nentries = tree_scan->GetEntries();
  std::cout << "diagnostic_purity_notrutheta_baseline_pp: " << nentries << " entries, "
            << nworkers << " worker(s)" << std::endl;

  if (nworkers < 1) nworkers = 1;
  if (nworkers > nentries && nentries > 0) nworkers = static_cast<int>(nentries);

  std::vector<Long64_t> starts(nworkers), ends(nworkers), skip_gaus(nworkers, 0);
  for (int iw = 0; iw < nworkers; ++iw) {
    starts[iw] = (nentries * iw) / nworkers;
    ends[iw]   = (nentries * (iw + 1)) / nworkers;
  }

  DiagHistSet merged = book_diag_hists();

  if (nworkers == 1) {
    fmc_scan->Close();
    if (!run_diag_range(0, nentries, 0, h_vz_ratio, merged)) {
      std::cerr << "Serial processing failed" << std::endl;
      return;
    }
  } else {
    // Compute per-worker RNG offsets by scanning nJetsReco
    Int_t nJetsReco_scan = 0;
    tree_scan->SetBranchStatus("*", 0);
    tree_scan->SetBranchStatus("nJetsReco", 1);
    tree_scan->SetBranchAddress("nJetsReco", &nJetsReco_scan);

    Long64_t cumulative = 0;
    int next_worker = 1;
    for (Long64_t i = 0; i < nentries; ++i) {
      while (next_worker < nworkers && i == starts[next_worker]) {
        skip_gaus[next_worker] = cumulative;
        ++next_worker;
      }
      tree_scan->GetEntry(i);
      cumulative += std::min<Int_t>(nJetsReco_scan, kDiagMaxJets);
    }
    fmc_scan->Close();

    // Fork workers
    std::vector<pid_t> pids;
    std::vector<std::string> partial_files;
    for (int iw = 0; iw < nworkers; ++iw) {
      const std::string partial = Form("parallel_tmp_diag_notrutheta_worker%d.root", iw);
      partial_files.push_back(partial);
      const pid_t pid = fork();
      if (pid < 0) {
        std::cerr << "fork() failed for worker " << iw << std::endl;
        return;
      }
      if (pid == 0) {
        DiagHistSet worker = book_diag_hists();
        if (!run_diag_range(starts[iw], ends[iw], skip_gaus[iw], h_vz_ratio, worker))
          _exit(2);
        TFile* fpart = TFile::Open(partial.c_str(), "RECREATE");
        if (!fpart || fpart->IsZombie()) _exit(3);
        write_diag_hists(fpart, worker);
        fpart->Close();
        _exit(0);
      }
      pids.push_back(pid);
    }

    bool ok = true;
    for (pid_t pid : pids) {
      int status = 0;
      if (waitpid(pid, &status, 0) < 0 || !WIFEXITED(status) || WEXITSTATUS(status) != 0)
        ok = false;
    }
    if (!ok) {
      std::cerr << "At least one worker failed" << std::endl;
      return;
    }

    for (const std::string& partial : partial_files) {
      TFile* fpart = TFile::Open(partial.c_str(), "READ");
      if (!fpart || fpart->IsZombie() || !add_diag_hists(merged, fpart)) {
        std::cerr << "Failed to merge " << partial << std::endl;
        return;
      }
      fpart->Close();
      std::remove(partial.c_str());
    }
  }

  // --- Compute purity ---
  auto make_purity = [](TH1D* hmat, TH1D* htot, const char* name) -> TH1D* {
    TH1D* h = static_cast<TH1D*>(hmat->Clone(name));
    h->SetDirectory(nullptr);
    h->Divide(hmat, htot, 1.0, 1.0, "B");
    h->GetXaxis()->SetTitle("p_{T}^{reco calib.} [GeV]");
    h->GetYaxis()->SetTitle("Purity");
    h->SetMinimum(0.0);
    h->SetMaximum(1.05);
    h->SetMarkerSize(1.1);
    h->SetLineWidth(2);
    return h;
  };

  TH1D* h_purity_std    = make_purity(merged.h_reco_match_std,    merged.h_reco_total_std,    "h_purity_std");
  TH1D* h_purity_nte    = make_purity(merged.h_reco_match_nte,    merged.h_reco_total_nte,    "h_purity_notrutheta");
  TH1D* h_purity_dphi03 = make_purity(merged.h_reco_match_dphi03, merged.h_reco_total_dphi03, "h_purity_dphi03");

  h_purity_std->SetMarkerStyle(kFullCircle);
  h_purity_std->SetMarkerColor(kBlue + 1);
  h_purity_std->SetLineColor(kBlue + 1);

  h_purity_nte->SetMarkerStyle(kFullSquare);
  h_purity_nte->SetMarkerColor(kRed + 1);
  h_purity_nte->SetLineColor(kRed + 1);

  h_purity_dphi03->SetMarkerStyle(kFullCircle);
  h_purity_dphi03->SetMarkerColor(kGreen + 2);
  h_purity_dphi03->SetLineColor(kGreen + 2);

  // --- Draw ---
  gSystem->mkdir("plots_purity_notrutheta_pp", true);

  TCanvas* c = new TCanvas("c_purity_notrutheta", "", 850, 650);
  c->SetLeftMargin(0.13);
  c->SetBottomMargin(0.12);
  c->SetTicks(1, 1);

  h_purity_std->Draw("E1");
  h_purity_nte->Draw("E1 SAME");
  h_purity_dphi03->Draw("E1 SAME");

  TLine* lref = new TLine(h_purity_std->GetXaxis()->GetXmin(), 1.0,
                           h_purity_std->GetXaxis()->GetXmax(), 1.0);
  lref->SetLineStyle(2);
  lref->SetLineColor(kGray + 1);
  lref->Draw();

  TLegend* leg = new TLegend(0.15, 0.15, 0.75, 0.36);
  leg->SetBorderSize(0);
  leg->SetFillStyle(0);
  leg->SetTextSize(0.030);
  leg->AddEntry(h_purity_std,    "standard: truth |#eta| < 0.7 required for match", "lp");
  leg->AddEntry(h_purity_nte,    "no truth #eta cut: #DeltaR < 0.3", "lp");
  leg->AddEntry(h_purity_dphi03, "no truth #eta cut: #DeltaR < 0.3 OR |#Delta#phi| < 0.3", "lp");
  leg->Draw();

  c->SaveAs("plots_purity_notrutheta_pp/purity_notrutheta_compare.pdf");

  // --- min dR plot for unmatched-nte fakes ---
  TH1D* h_mindR = merged.h_fake_nte_mindR;
  h_mindR->SetMarkerStyle(kFullCircle);
  h_mindR->SetMarkerColor(kRed + 1);
  h_mindR->SetLineColor(kRed + 1);
  h_mindR->SetLineWidth(2);

  TCanvas* c2 = new TCanvas("c_fake_mindR", "", 850, 650);
  c2->SetLeftMargin(0.13);
  c2->SetBottomMargin(0.12);
  c2->SetTicks(1, 1);
  c2->SetLogy();
  h_mindR->Draw("E1");

  TLine* lmatch = new TLine(kDiagMatchDR, h_mindR->GetMinimum(0),
                             kDiagMatchDR, h_mindR->GetMaximum() * 1.5);
  lmatch->SetLineStyle(2);
  lmatch->SetLineColor(kGray + 2);
  lmatch->Draw();

  TLegend* leg2 = new TLegend(0.40, 0.72, 0.90, 0.88);
  leg2->SetBorderSize(0);
  leg2->SetFillStyle(0);
  leg2->SetTextSize(0.034);
  leg2->AddEntry(h_mindR, "unmatched reco jets (no truth #eta cut)", "lp");
  leg2->AddEntry(lmatch, "matching threshold #DeltaR = 0.3", "l");
  leg2->Draw();

  c2->SaveAs("plots_purity_notrutheta_pp/fake_nte_mindR.pdf");

  // --- stdout summary ---
  std::cout << "\nPurity comparison (standard vs no-truth-eta-cut):\n";
  std::cout << Form("%-12s  %8s  %8s  %8s  %8s\n", "pT bin", "std", "noeta", "den_std", "den_nte");
  for (int ib = 1; ib <= h_purity_std->GetNbinsX(); ++ib) {
    std::cout << Form("%-12s  %8.4f  %8.4f  %8.1f  %8.1f\n",
                      Form("%.0f-%.0f",
                           h_purity_std->GetXaxis()->GetBinLowEdge(ib),
                           h_purity_std->GetXaxis()->GetBinUpEdge(ib)),
                      h_purity_std->GetBinContent(ib),
                      h_purity_nte->GetBinContent(ib),
                      merged.h_reco_total_std->GetBinContent(ib),
                      merged.h_reco_total_nte->GetBinContent(ib));
  }

  delete lref;
  delete leg;
  delete c;
  delete lmatch;
  delete leg2;
  delete c2;

  // --- |dphi| to nearest truth for unmatched-nte fakes ---
  TH1D* h_dphi = merged.h_fake_nte_dphi;
  h_dphi->SetMarkerStyle(kFullCircle);
  h_dphi->SetMarkerColor(kRed + 1);
  h_dphi->SetLineColor(kRed + 1);
  h_dphi->SetLineWidth(2);

  TCanvas* c3 = new TCanvas("c_fake_dphi", "", 850, 650);
  c3->SetLeftMargin(0.13);
  c3->SetBottomMargin(0.12);
  c3->SetTicks(1, 1);
  c3->SetLogy();
  h_dphi->Draw("E1");

  TLegend* leg3 = new TLegend(0.15, 0.72, 0.72, 0.88);
  leg3->SetBorderSize(0);
  leg3->SetFillStyle(0);
  leg3->SetTextSize(0.034);
  leg3->AddEntry(h_dphi, "|#Delta#phi| to nearest truth jet (unmatched reco, no truth #eta cut)", "lp");
  leg3->Draw();

  c3->SaveAs("plots_purity_notrutheta_pp/fake_nte_dphi.pdf");

  // --- Print vz / truthvz for unmatched fakes with nearest truth |dphi| > 2 ---
  {
    TFile* fmc_print = TFile::Open(UnfoldingWorkflowPP::mc_tree_file(), "READ");
    TTree* tp = static_cast<TTree*>(fmc_print->Get("tree"));
    Float_t p_vz = 0.f, p_tvz = 0.f;
    Int_t   p_nReco = 0, p_nTruth = 0;
    Float_t p_reco_e[kDiagMaxJets]    = {0.f};
    Float_t p_reco_ptc[kDiagMaxJets]  = {0.f};
    Float_t p_reco_eta[kDiagMaxJets]  = {0.f};
    Float_t p_reco_phi[kDiagMaxJets]  = {0.f};
    Float_t p_truth_eta[kDiagMaxJets] = {0.f};
    Float_t p_truth_phi[kDiagMaxJets] = {0.f};
    Double_t p_w = 1.0;
    tp->SetBranchStatus("*", 0);
    tp->SetBranchStatus("vz",                1); tp->SetBranchAddress("vz",                &p_vz);
    tp->SetBranchStatus("truthvz",           1); tp->SetBranchAddress("truthvz",           &p_tvz);
    tp->SetBranchStatus("weight",            1); tp->SetBranchAddress("weight",            &p_w);
    tp->SetBranchStatus("nJetsReco",         1); tp->SetBranchAddress("nJetsReco",         &p_nReco);
    tp->SetBranchStatus("jet_reco_e",        1); tp->SetBranchAddress("jet_reco_e",        p_reco_e);
    tp->SetBranchStatus("jet_reco_pt_calib", 1); tp->SetBranchAddress("jet_reco_pt_calib", p_reco_ptc);
    tp->SetBranchStatus("jet_reco_eta",      1); tp->SetBranchAddress("jet_reco_eta",      p_reco_eta);
    tp->SetBranchStatus("jet_reco_phi",      1); tp->SetBranchAddress("jet_reco_phi",      p_reco_phi);
    tp->SetBranchStatus("nJetsTruth",        1); tp->SetBranchAddress("nJetsTruth",        &p_nTruth);
    tp->SetBranchStatus("jet_truth_eta",     1); tp->SetBranchAddress("jet_truth_eta",     p_truth_eta);
    tp->SetBranchStatus("jet_truth_phi",     1); tp->SetBranchAddress("jet_truth_phi",     p_truth_phi);

    const double reco_pt_lo = ptbinjet_calib_jettrig_pp[0];
    const double reco_pt_hi = ptbinjet_calib_jettrig_pp[n_ptbinjet_calib_jettrig_pp];
    const double truth_pt_lo = ptbinjet_truth_pp[0];
    const double truth_pt_hi = ptbinjet_truth_pp[n_ptbinjet_truth_pp];
    TRandom3 rng_p(1234);
    int nprinted = 0;
    const int nprint_max = 30;
    std::cout << "\n--- vz / truthvz for unmatched-nte fakes with nearest truth |dphi| > 2 ---\n";
    std::cout << Form("%-10s  %-10s  %-10s  %-10s  %-10s\n",
                      "vz", "truthvz", "reco_pt", "near_dphi", "near_dR");

    for (Long64_t i = 0; i < tp->GetEntries() && nprinted < nprint_max; ++i) {
      tp->GetEntry(i);
      Float_t pts[kDiagMaxJets] = {0.f};
      for (int j = 0; j < p_nReco && j < kDiagMaxJets; ++j) {
        const double s = p_reco_ptc[j] * (1.0 + rng_p.Gaus(0.0, kAdditionalJERSmear));
        pts[j] = s > 0.0 ? static_cast<float>(s) : 0.f;
      }
      const float vzec = (p_vz < -990.f) ? 0.f : p_vz;
      // build truth_nte (pT range, no eta cut)
      std::vector<int> tnte;
      for (int j = 0; j < p_nTruth && j < kDiagMaxJets; ++j) {
        // intentionally no pT cut here for truth_nte matching list
        tnte.push_back(j);
      }
      std::vector<int> reco_ok;
      for (int j = 0; j < p_nReco && j < kDiagMaxJets; ++j) {
        if (p_reco_e[j] < 0.f) continue;
        if (std::abs(p_reco_eta[j]) >= kDiagEtaCut) continue;
        if (check_bad_jet_eta(p_reco_eta[j], vzec, 0.4f)) continue;
        if (pts[j] < reco_pt_lo || pts[j] >= reco_pt_hi) continue;
        reco_ok.push_back(j);
      }
      // match with pT-range truth
      std::vector<int> tnte_pt;
      for (int j = 0; j < p_nTruth && j < kDiagMaxJets; ++j) {
        // use actual truth pT stored — but we didn't read it here, skip pT filter
        tnte_pt.push_back(j);
      }
      std::vector<DiagMatchPair> pairs;
      for (int ir : reco_ok)
        for (int it : tnte_pt) {
          const float dr = diag_dR(p_reco_eta[ir], p_reco_phi[ir], p_truth_eta[it], p_truth_phi[it], p_vz);
          if (dr < kDiagMatchDR) pairs.push_back({ir, it, dr});
        }
      std::sort(pairs.begin(), pairs.end(), [](const DiagMatchPair& a, const DiagMatchPair& b){ return a.dr < b.dr; });
      bool ru[kDiagMaxJets] = {false}, tu[kDiagMaxJets] = {false};
      for (auto& p : pairs) {
        if (ru[p.ireco] || tu[p.itruth]) continue;
        ru[p.ireco] = tu[p.itruth] = true;
      }
      for (int ir : reco_ok) {
        if (ru[ir]) continue;
        float min_dr = 999.f; int nearest = -1;
        for (int jt = 0; jt < p_nTruth && jt < kDiagMaxJets; ++jt) {
          const float dr = diag_dR(p_reco_eta[ir], p_reco_phi[ir], p_truth_eta[jt], p_truth_phi[jt], p_vz);
          if (dr < min_dr) { min_dr = dr; nearest = jt; }
        }
        if (nearest >= 0) {
          const float adphi = std::abs(diag_dphi(p_reco_phi[ir], p_truth_phi[nearest]));
          if (adphi > 2.0f) {
            std::cout << Form("%-10.2f  %-10.2f  %-10.2f  %-10.4f  %-10.4f\n",
                              static_cast<double>(p_vz), static_cast<double>(p_tvz),
                              static_cast<double>(pts[ir]),
                              static_cast<double>(adphi), static_cast<double>(min_dr));
            ++nprinted;
            if (nprinted >= nprint_max) break;
          }
        }
      }
    }
    fmc_print->Close();
  }

  TFile* fout = TFile::Open("diagnostic_purity_notrutheta_baseline_pp.root", "RECREATE");
  write_diag_hists(fout, merged);
  h_purity_std->Write();
  h_purity_nte->Write();
  h_purity_dphi03->Write();
  c3->Write();
  fout->Close();

  delete leg3;
  delete c3;
  delete h_purity_std;
  delete h_purity_nte;
  delete h_purity_dphi03;

  std::cout << "diagnostic_purity_notrutheta_baseline_pp: done\n"
            << "  -> plots_purity_notrutheta_pp/{purity_notrutheta_compare,fake_nte_mindR,fake_nte_dphi}.pdf\n"
            << "  -> diagnostic_purity_notrutheta_baseline_pp.root\n";
}
