#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>

#include "TF1.h"
#include "TFile.h"
#include "TH1D.h"
#include "TRandom3.h"
#include "TTree.h"

#include "../Headers/basicplotutils.h"
#include "unfolding_workflow_pp.h"

// pp MC tree constants
static const int    kMCMaxJets_wh = 300;
static const float  kEtaCut_wh    = 0.7f;
static const float  kEMFracCut_wh = 0.9f;

namespace
{
  double get_vz_weight_wh(TH1D* h, const double x)
  {
    if (!h) return 1.0;
    const int bin = h->FindBin(x);
    if (bin < 1 || bin > h->GetNbinsX()) return 1.0;
    const double y = h->GetBinContent(bin);
    return (y > 0.0) ? y : 1.0;
  }

  // Choose best fit by minimum chi2/ndf (excluding negative or invalid)
  TF1* choose_best_fit(TF1* f_pol1, TF1* f_pol2, TF1* f_expo,
                       TH1D* h, const double xmin, const double xmax)
  {
    TF1* best = f_pol1;
    double best_chi2ndf = 1e30;

    auto try_fit = [&](TF1* f) -> double {
      if (!f) return 1e30;
      h->Fit(f, "QR0N", "", xmin, xmax);
      const double ndf = f->GetNDF();
      if (ndf <= 0.0) return 1e30;
      const double c = f->GetChisquare() / ndf;
      return (c > 0.0) ? c : 1e30;
    };

    const double c1 = try_fit(f_pol1);
    const double c2 = try_fit(f_pol2);
    const double ce = try_fit(f_expo);

    if (c2 < best_chi2ndf && c2 > 0.0) { best = f_pol2; best_chi2ndf = c2; }
    if (ce < best_chi2ndf && ce > 0.0) { best = f_expo; best_chi2ndf = ce; }
    if (c1 < best_chi2ndf && c1 > 0.0) { best = f_pol1; }

    // Re-fit the chosen one properly
    best->SetLineWidth(2);
    h->Fit(best, "QR0", "", xmin, xmax);
    return best;
  }
}

void makeweighthist_pp(bool apply_reco_pt_reweight = true,
                       bool apply_reco_emfrac_cut = false)
{
  TRandom3 rng_smear(1234);

  // ---- 1. Open data vz histogram ----
  TFile* fbasic = TFile::Open(UnfoldingWorkflowPP::basichistdata_file(apply_reco_emfrac_cut), "READ");
  if (!fbasic || fbasic->IsZombie()) {
    std::cerr << "Cannot open " << UnfoldingWorkflowPP::basichistdata_file(apply_reco_emfrac_cut) << std::endl;
    return;
  }
  TH1D* hDataVz_in = static_cast<TH1D*>(fbasic->Get("h_vz"));
  if (!hDataVz_in) {
    std::cerr << "Cannot find h_vz in " << UnfoldingWorkflowPP::basichistdata_file(apply_reco_emfrac_cut) << std::endl;
    fbasic->Close();
    return;
  }
  TH1D* hDataVz = static_cast<TH1D*>(hDataVz_in->Clone("hDataVz"));
  hDataVz->SetDirectory(nullptr);
  fbasic->Close();

  // ---- 2. Open MC tree ----
  TFile* fmc = TFile::Open(UnfoldingWorkflowPP::mc_tree_file(), "READ");
  if (!fmc || fmc->IsZombie()) {
    std::cerr << "Cannot open MC tree file" << std::endl;
    return;
  }
  TTree* tree = static_cast<TTree*>(fmc->Get("tree"));
  if (!tree) {
    std::cerr << "Cannot find tree in MC file" << std::endl;
    fmc->Close();
    return;
  }

  Float_t  mc_vz = 0.f;
  Float_t  mc_truthvz = 0.f;
  Double_t mc_weight  = 1.0;
  Int_t    nJetsReco  = 0;
  Float_t  jet_reco_e[kMCMaxJets_wh]        = {0.f};
  Float_t  jet_reco_pt[kMCMaxJets_wh]       = {0.f};
  Float_t  jet_reco_pt_calib[kMCMaxJets_wh] = {0.f};
  Float_t  jet_reco_eta[kMCMaxJets_wh]      = {0.f};
  Float_t  jet_reco_emfrac[kMCMaxJets_wh]   = {0.f};
  tree->SetBranchStatus("*", 0);
  if (!tree->GetBranch("truthvz")) {
    std::cerr << "Missing truthvz branch in pp MC tree; cannot apply reco-vz weight on truth vz" << std::endl;
    fmc->Close();
    return;
  }
  tree->SetBranchStatus("vz",              1); tree->SetBranchAddress("vz",              &mc_vz);
  tree->SetBranchStatus("truthvz",         1); tree->SetBranchAddress("truthvz",         &mc_truthvz);
  tree->SetBranchStatus("weight",          1); tree->SetBranchAddress("weight",          &mc_weight);
  tree->SetBranchStatus("nJetsReco",       1); tree->SetBranchAddress("nJetsReco",       &nJetsReco);
  tree->SetBranchStatus("jet_reco_e",      1); tree->SetBranchAddress("jet_reco_e",      jet_reco_e);
  tree->SetBranchStatus("jet_reco_pt",     1); tree->SetBranchAddress("jet_reco_pt",     jet_reco_pt);
  tree->SetBranchStatus("jet_reco_pt_calib",1);tree->SetBranchAddress("jet_reco_pt_calib",jet_reco_pt_calib);
  tree->SetBranchStatus("jet_reco_eta",    1); tree->SetBranchAddress("jet_reco_eta",    jet_reco_eta);
  tree->SetBranchStatus("jet_reco_emfrac", 1); tree->SetBranchAddress("jet_reco_emfrac", jet_reco_emfrac);

  // MC vz histogram (same binning as data)
  TH1D* hMCVz = new TH1D("hMCVz", ";v_{z} [cm];Weighted counts",
                          hDataVz->GetNbinsX(),
	                          hDataVz->GetXaxis()->GetXmin(),
	                          hDataVz->GetXaxis()->GetXmax());
  hMCVz->Sumw2();
  hMCVz->SetDirectory(nullptr);

  const Long64_t nentries = tree->GetEntries();
  std::cout << "makeweighthist_pp: Loop 1 (vz), " << nentries << " entries" << std::endl;

  // Loop 1: fill MC vz
  for (Long64_t i = 0; i < nentries; ++i) {
    tree->GetEntry(i);
    if (i % 500000 == 0)
      std::cout << "  entry " << i << " / " << nentries << std::endl;

    if (nJetsReco == 0) continue;  // inclusive skim: nJetsReco=0 means non-dijet

    // Require at least one reco jet passing basic cuts
    bool has_good_reco = false;
    for (int j = 0; j < nJetsReco && j < kMCMaxJets_wh; ++j) {
      if (jet_reco_e[j] < 0.f) continue;
      if (std::abs(static_cast<double>(jet_reco_eta[j])) >= static_cast<double>(kEtaCut_wh)) continue;
      if (apply_reco_emfrac_cut && jet_reco_emfrac[j] >= kEMFracCut_wh) continue;
      has_good_reco = true;
      break;
    }
    if (!has_good_reco) continue;

    hMCVz->Fill(static_cast<double>(mc_vz), mc_weight);
  }

  // ---- 3. Compute vz ratio ----
  TH1D* h_vz_ratio = static_cast<TH1D*>(hDataVz->Clone("h_vz_ratio"));
  h_vz_ratio->SetDirectory(nullptr);
  {
    const double data_integral = hDataVz->Integral();
    const double mc_integral   = hMCVz->Integral();
    TH1D* hDataNorm = static_cast<TH1D*>(hDataVz->Clone("hDataVz_norm_tmp"));
    TH1D* hMCNorm   = static_cast<TH1D*>(hMCVz->Clone("hMCVz_norm_tmp"));
    hDataNorm->SetDirectory(nullptr);
    hMCNorm->SetDirectory(nullptr);
    if (data_integral > 0.0) hDataNorm->Scale(1.0 / data_integral);
    if (mc_integral   > 0.0) hMCNorm->Scale(1.0 / mc_integral);
    for (int ib = 1; ib <= h_vz_ratio->GetNbinsX(); ++ib) {
      const double mc_val = hMCNorm->GetBinContent(ib);
      const double da_val = hDataNorm->GetBinContent(ib);
      if (mc_val > 0.0)
        h_vz_ratio->SetBinContent(ib, da_val / mc_val);
      else
        h_vz_ratio->SetBinContent(ib, 1.0);
      h_vz_ratio->SetBinError(ib, 0.0);
    }
    h_vz_ratio->SetBinContent(0, 1.0);
    h_vz_ratio->SetBinError(0, 0.0);
    h_vz_ratio->SetBinContent(h_vz_ratio->GetNbinsX() + 1, 1.0);
    h_vz_ratio->SetBinError(h_vz_ratio->GetNbinsX() + 1, 0.0);
    delete hDataNorm;
    delete hMCNorm;
  }

  // ---- 4. If ptrecoweight: fill MC reco pT and compute ratio ----
  TH1D* h_mc_pt_calib_all    = nullptr;
  TF1*  f_pt_ratio_all_best  = nullptr;
  TF1*  f_pt_ratio_all_pol1  = nullptr;
  TF1*  f_pt_ratio_all_pol2  = nullptr;
  TF1*  f_pt_ratio_all_expo  = nullptr;
  TH1D* h_pt_ratio_all       = nullptr;

  if (apply_reco_pt_reweight) {
    // Load data pT histogram
    TFile* fdata_pt = TFile::Open(UnfoldingWorkflowPP::inputdata_file(apply_reco_emfrac_cut), "READ");
    if (!fdata_pt || fdata_pt->IsZombie()) {
      std::cerr << "Cannot open " << UnfoldingWorkflowPP::inputdata_file(apply_reco_emfrac_cut)
                << " for pt reweight" << std::endl;
      fmc->Close();
      return;
    }
    TH1D* h_data_pt_in = static_cast<TH1D*>(fdata_pt->Get("h_sub_jet_pt_calib_all"));
    if (!h_data_pt_in) {
      std::cerr << "Missing h_sub_jet_pt_calib_all in " << UnfoldingWorkflowPP::inputdata_file(apply_reco_emfrac_cut) << std::endl;
      fdata_pt->Close();
      fmc->Close();
      return;
    }
    TH1D* h_data_pt = static_cast<TH1D*>(h_data_pt_in->Clone("h_data_pt_calib_all"));
    h_data_pt->SetDirectory(nullptr);
    fdata_pt->Close();

    // MC pT histogram (same binning)
    h_mc_pt_calib_all = new TH1D("h_mc_pt_calib_all",
                                  ";p_{T}^{reco, calib} [GeV];Weighted counts",
                                  n_ptbinjet_calib_jettrig_pp, ptbinjet_calib_jettrig_pp);
    h_mc_pt_calib_all->Sumw2();
    h_mc_pt_calib_all->SetDirectory(nullptr);

    const double pt_lo = ptbinjet_calib_jettrig_pp[0];
    const double pt_hi = ptbinjet_calib_jettrig_pp[n_ptbinjet_calib_jettrig_pp];

    std::cout << "makeweighthist_pp: Loop 2 (pt reweight)" << std::endl;

    for (Long64_t i = 0; i < nentries; ++i) {
      tree->GetEntry(i);
      if (i % 500000 == 0)
        std::cout << "  entry " << i << " / " << nentries << std::endl;

      if (nJetsReco == 0) continue;  // inclusive skim: nJetsReco=0 means non-dijet

      // vz weight
      const double w_vz = get_vz_weight_wh(h_vz_ratio, static_cast<double>(mc_truthvz));
      const double w_event = mc_weight * w_vz;

      for (int j = 0; j < nJetsReco && j < kMCMaxJets_wh; ++j) {
        if (jet_reco_e[j] < 0.f) continue;
        if (std::abs(static_cast<double>(jet_reco_eta[j])) >= static_cast<double>(kEtaCut_wh)) continue;
        if (apply_reco_emfrac_cut && jet_reco_emfrac[j] >= kEMFracCut_wh) continue;

        const double pt_c = static_cast<double>(jet_reco_pt_calib[j]);
        const double pt_smeared = pt_c * (1.0 + rng_smear.Gaus(0.0, kAdditionalJERSmear));
        if (pt_smeared < pt_lo || pt_smeared >= pt_hi) continue;

        h_mc_pt_calib_all->Fill(pt_smeared, w_event);
      }
    }

    // Compute ratio histogram
    h_pt_ratio_all = static_cast<TH1D*>(h_data_pt->Clone("h_pt_ratio_all"));
    h_pt_ratio_all->SetDirectory(nullptr);
    {
      const double di = h_data_pt->Integral();
      const double mi = h_mc_pt_calib_all->Integral();
      TH1D* hdn = static_cast<TH1D*>(h_data_pt->Clone("h_data_pt_norm_tmp"));
      TH1D* hmn = static_cast<TH1D*>(h_mc_pt_calib_all->Clone("h_mc_pt_norm_tmp"));
      hdn->SetDirectory(nullptr);
      hmn->SetDirectory(nullptr);
      if (di > 0.0) hdn->Scale(1.0 / di);
      if (mi > 0.0) hmn->Scale(1.0 / mi);
      h_pt_ratio_all->Divide(hdn, hmn, 1.0, 1.0, "");
      // set bins where MC is zero to 1 (no reweighting)
      for (int ib = 1; ib <= h_pt_ratio_all->GetNbinsX(); ++ib) {
        if (hmn->GetBinContent(ib) <= 0.0) {
          h_pt_ratio_all->SetBinContent(ib, 1.0);
          h_pt_ratio_all->SetBinError(ib, 0.0);
        }
      }
      delete hdn;
      delete hmn;
    }

    // Determine fit range
    double fit_xmin = ptbinjet_calib_jettrig_pp[0];
    double fit_xmax = ptbinjet_calib_jettrig_pp[n_ptbinjet_calib_jettrig_pp];
    for (int ib = 1; ib <= h_pt_ratio_all->GetNbinsX(); ++ib) {
      if (h_pt_ratio_all->GetBinContent(ib) > 0.0) {
        fit_xmin = h_pt_ratio_all->GetXaxis()->GetBinLowEdge(ib);
        break;
      }
    }
    for (int ib = h_pt_ratio_all->GetNbinsX(); ib >= 1; --ib) {
      if (h_pt_ratio_all->GetBinContent(ib) > 0.0) {
        fit_xmax = h_pt_ratio_all->GetXaxis()->GetBinUpEdge(ib);
        break;
      }
    }

    f_pt_ratio_all_pol1 = new TF1("f_pt_ratio_all_pol1", "pol1",     fit_xmin, fit_xmax);
    f_pt_ratio_all_pol2 = new TF1("f_pt_ratio_all_pol2", "pol2",     fit_xmin, fit_xmax);
    f_pt_ratio_all_expo = new TF1("f_pt_ratio_all_expo", "[0]+exp([1]*x)", fit_xmin, fit_xmax);
    f_pt_ratio_all_expo->SetParameters(1.0, -0.01);

    // Fit each
    h_pt_ratio_all->Fit(f_pt_ratio_all_pol1, "QR0NW", "", fit_xmin, fit_xmax);
    h_pt_ratio_all->Fit(f_pt_ratio_all_pol2, "QR0NW", "", fit_xmin, fit_xmax);
    h_pt_ratio_all->Fit(f_pt_ratio_all_expo, "QR0NW", "", fit_xmin, fit_xmax);

    // Choose best by chi2/ndf
    TF1* best_candidate = f_pt_ratio_all_pol1;
    double best_chi2ndf = 1e30;
    auto eval_fit = [](TF1* f) -> double {
      if (!f) return 1e30;
      const double ndf = f->GetNDF();
      if (ndf <= 0.0) return 1e30;
      const double c = f->GetChisquare() / ndf;
      return (c > 0.0) ? c : 1e30;
    };
    const double c1 = eval_fit(f_pt_ratio_all_pol1);
    const double c2 = eval_fit(f_pt_ratio_all_pol2);
    const double ce = eval_fit(f_pt_ratio_all_expo);
    best_chi2ndf = c1;
    if (c2 < best_chi2ndf) { best_chi2ndf = c2; best_candidate = f_pt_ratio_all_pol2; }
    if (ce < best_chi2ndf) { best_candidate = f_pt_ratio_all_expo; }

    // Re-fit the best one with full verbosity off
    h_pt_ratio_all->Fit(best_candidate, "QR0W", "", fit_xmin, fit_xmax);

    f_pt_ratio_all_best = static_cast<TF1*>(best_candidate->Clone("f_pt_ratio_all_best"));
    f_pt_ratio_all_best->SetLineColor(kRed + 1);
    f_pt_ratio_all_best->SetLineWidth(2);

    std::cout << "makeweighthist_pp: pt reweight fit chosen = " << best_candidate->GetName()
              << " chi2/ndf = " << best_chi2ndf << std::endl;

    delete h_data_pt;
  }

  fmc->Close();

  // ---- 5. Write output ----
  const std::string outname = UnfoldingWorkflowPP::option_root("out_weights", apply_reco_pt_reweight, apply_reco_emfrac_cut);
  TFile* fout = TFile::Open(outname.c_str(), "RECREATE");
  if (!fout || fout->IsZombie()) {
    std::cerr << "Cannot create " << outname << std::endl;
    return;
  }

  fout->cd();
  hMCVz->Write("h_mc_vz");
  h_vz_ratio->Write("h_vz_ratio");

  if (apply_reco_pt_reweight && h_mc_pt_calib_all) {
    h_mc_pt_calib_all->Write();
    h_pt_ratio_all->Write();
    if (f_pt_ratio_all_pol1) f_pt_ratio_all_pol1->Write("f_pt_ratio_all_pol1");
    if (f_pt_ratio_all_pol2) f_pt_ratio_all_pol2->Write("f_pt_ratio_all_pol2");
    if (f_pt_ratio_all_expo) f_pt_ratio_all_expo->Write("f_pt_ratio_all_expo");
    if (f_pt_ratio_all_best) f_pt_ratio_all_best->Write("f_pt_ratio_all_best");
  }

  fout->Close();
  std::cout << "makeweighthist_pp: done -> " << outname << std::endl;
}
