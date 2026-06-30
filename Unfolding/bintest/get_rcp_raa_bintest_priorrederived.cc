// bintest — Phase B: re-do the truncated-reco unfolding using the
// bintest-derived prior (from redo_prior_bintest.cc) instead of the nominal
// prior. Implements per-truth-bin reweighting of the existing nominal
// TH2 response: column-j multiplied by f_bintest(yc_j) / f_nominal(yc_j).
//
// Reads:
//   ../unfolding_output_dijet0_ptrecoweight0.root   (nominal prior-weighted response)
//   ../baseline_prior_weights_dijet0_ptrecoweight0.root   (nominal prior TF1)
//   ./baseline_prior_weights_bintest_dijet0_ptrecoweight0.root (bintest prior TF1, from Phase A)
//   ../itertotal_dijet0_ptrecoweight0_bin3to9.root  (selected iter per centrality)
//   /sphenix/.../ppAnalysis/FinalSpectra/final_spectrum_pp.root (pp reference)
//
// Writes:
//   final_spectra_OO_bintest_priorrederived_dijet0_ptrecoweight0.root
//
// Caveat: column-j scaling assumes the prior-weight is approximately constant
// across each truth bin (truth bin widths are 5-10 GeV, prior functions are
// smooth) — exact per-event reweighting would require re-running the MC TTree
// pass.

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "RooUnfoldBayes.h"
#include "RooUnfoldResponse.h"
#include "TF1.h"
#include "TFile.h"
#include "TGraphAsymmErrors.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TParameter.h"

#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "../../Headers/basicplotutils.h"
#include "../../Headers/analysiscuts.h"

namespace
{
  const char* sel_label(const int isel) { return (isel == 0) ? "all" : Form("cent%d", isel - 1); }
  std::string sel_suffix(const int isel) { return (isel == 0) ? "" : Form("_cent%d", isel - 1); }

  TF1* load_prior(TFile* fp, const int isel, const char* clone_tag)
  {
    const char* lab = sel_label(isel);
    const char* candidates[] = {
        Form("f_prior_weight_%s_sigmoid", lab),
        Form("f_prior_weight_%s_poly2_gaus", lab),
        Form("f_prior_weight_%s_pol4", lab),
        Form("f_prior_weight_%s_pol3", lab)};
    for (auto cn : candidates) {
      TF1* f = dynamic_cast<TF1*>(fp->Get(cn));
      if (f) return static_cast<TF1*>(f->Clone(Form("%s_%s_%s", cn, lab, clone_tag)));
    }
    return nullptr;
  }

  TH1D* trunc_1d(const char* name, TH1D* src, const int n_keep)
  {
    std::vector<double> edges;
    for (int i = 1; i <= n_keep + 1; ++i) edges.push_back(src->GetBinLowEdge(i));
    TH1D* h = new TH1D(name, src->GetTitle(), n_keep, edges.data());
    h->Sumw2();
    for (int i = 1; i <= n_keep; ++i) {
      h->SetBinContent(i, src->GetBinContent(i));
      h->SetBinError(i, src->GetBinError(i));
    }
    return h;
  }
  TH2D* trunc_2d(const char* name, TH2D* src, const int n_keep_reco)
  {
    const int nY = src->GetNbinsY();
    std::vector<double> xe, ye;
    for (int i = 1; i <= n_keep_reco + 1; ++i) xe.push_back(src->GetXaxis()->GetBinLowEdge(i));
    for (int j = 1; j <= nY + 1; ++j) ye.push_back(src->GetYaxis()->GetBinLowEdge(j));
    TH2D* h = new TH2D(name, src->GetTitle(), n_keep_reco, xe.data(), nY, ye.data());
    h->Sumw2();
    for (int i = 1; i <= n_keep_reco; ++i)
      for (int j = 1; j <= nY; ++j) {
        h->SetBinContent(i, j, src->GetBinContent(i, j));
        h->SetBinError(i, j, src->GetBinError(i, j));
      }
    return h;
  }
}

void get_rcp_raa_bintest_priorrederived(int force_iter = -1)
{
  gStyle->SetOptStat(0);
  gStyle->SetEndErrorSize(0);

  TFile* funfold = TFile::Open("../unfolding_output_dijet0_ptrecoweight0.root", "READ");
  TFile* fnom_prior = TFile::Open("../baseline_prior_weights_dijet0_ptrecoweight0.root", "READ");
  TFile* fbin_prior = TFile::Open("baseline_prior_weights_bintest_dijet0_ptrecoweight0.root", "READ");
  TFile* fiter = TFile::Open("../itertotal_dijet0_ptrecoweight0_bin3to9.root", "READ");
  TFile* fpp = TFile::Open("/sphenix/user/jpark4/Analysis/Oxygen/sPHENIX-OxygenAnalysis/ppAnalysis/FinalSpectra/final_spectrum_pp.root", "READ");

  if (!funfold || funfold->IsZombie() || !fnom_prior || fnom_prior->IsZombie() ||
      !fbin_prior || fbin_prior->IsZombie() || !fpp || fpp->IsZombie()) {
    std::cerr << "Missing inputs (unfold, priors, or pp)" << std::endl;
    return;
  }

  const int nSelections = nCentBins + 1;
  int itersel[nSelections] = {1, 1, 1, 1, 1};
  if (fiter && !fiter->IsZombie()) {
    for (int isel = 0; isel < nSelections; ++isel) {
      TParameter<int>* p = dynamic_cast<TParameter<int>*>(
          fiter->Get(Form("selected_iter_total_metric_%s", sel_label(isel))));
      if (p && p->GetVal() > 0) itersel[isel] = p->GetVal();
    }
  }
  if (force_iter > 0) for (int isel = 0; isel < nSelections; ++isel) itersel[isel] = force_iter;

  TH1D* hunfolded[nSelections] = {nullptr};
  TH1D* h_oo_yield_per_event[nSelections] = {nullptr};
  TH1D* h_eff_t_all[nSelections] = {nullptr};
  int n_keep_reco = -1;

  for (int isel = 0; isel < nSelections; ++isel) {
    const std::string s = sel_suffix(isel);
    TH2D* h_response = dynamic_cast<TH2D*>(funfold->Get(Form("h_response%s_nominal", s.c_str())));
    TH1D* h_reco_total = dynamic_cast<TH1D*>(funfold->Get(Form("h_reco_total%s_nominal", s.c_str())));
    TH1D* h_truth_total = dynamic_cast<TH1D*>(funfold->Get(Form("h_truth_total%s_nominal", s.c_str())));
    TH1D* h_data = dynamic_cast<TH1D*>(funfold->Get(Form("h_data_reco%s", (isel == 0) ? "_all" : s.c_str())));
    if (!h_response || !h_reco_total || !h_truth_total || !h_data) {
      std::cerr << "Missing inputs for " << sel_label(isel) << std::endl;
      return;
    }
    TF1* f_nom = load_prior(fnom_prior, isel, "nom");
    TF1* f_bin = load_prior(fbin_prior, isel, "bin");
    if (!f_nom || !f_bin) {
      std::cerr << "Missing prior TF1 for " << sel_label(isel) << std::endl;
      return;
    }

    if (n_keep_reco < 0) n_keep_reco = h_reco_total->GetNbinsX() - 1;

    // 1) Per-column reweight of the existing nominal-prior response TH2.
    //    Column j (truth bin) scaled by r_j = f_bintest(yc_j) / f_nominal(yc_j).
    TH2D* h_response_rew = static_cast<TH2D*>(h_response->Clone(Form("h_response%s_rew", s.c_str())));
    h_response_rew->SetDirectory(nullptr);
    TH1D* h_truth_total_rew = static_cast<TH1D*>(h_truth_total->Clone(Form("h_truth_total%s_rew", s.c_str())));
    h_truth_total_rew->SetDirectory(nullptr);

    const int nReco = h_response->GetNbinsX();
    const int nTruth = h_response->GetNbinsY();
    std::vector<double> ratio(nTruth + 1, 1.0);
    for (int j = 1; j <= nTruth; ++j) {
      const double yc = h_response->GetYaxis()->GetBinCenter(j);
      const double fn = f_nom->Eval(yc);
      const double fb = f_bin->Eval(yc);
      ratio[j] = (fn > 0.0) ? fb / fn : 1.0;
    }
    for (int j = 1; j <= nTruth; ++j) {
      const double r = ratio[j];
      h_truth_total_rew->SetBinContent(j, h_truth_total->GetBinContent(j) * r);
      h_truth_total_rew->SetBinError(j, h_truth_total->GetBinError(j) * r);
      for (int i = 1; i <= nReco; ++i) {
        h_response_rew->SetBinContent(i, j, h_response->GetBinContent(i, j) * r);
        h_response_rew->SetBinError(i, j, h_response->GetBinError(i, j) * r);
      }
    }

    // 2) Rebuild h_reco_total under the new prior:
    //    fakes_i = h_reco_total_old - ProjX(h_response_old)
    //    h_reco_total_new = ProjX(h_response_rew) + fakes_i
    TH1D* projx_old = static_cast<TH1D*>(h_response->ProjectionX(Form("projx_old%s", s.c_str())));
    TH1D* projx_new = static_cast<TH1D*>(h_response_rew->ProjectionX(Form("projx_new%s", s.c_str())));
    TH1D* h_reco_total_rew = static_cast<TH1D*>(h_reco_total->Clone(Form("h_reco_total%s_rew", s.c_str())));
    h_reco_total_rew->SetDirectory(nullptr);
    for (int i = 1; i <= nReco; ++i) {
      const double fakes = h_reco_total->GetBinContent(i) - projx_old->GetBinContent(i);
      h_reco_total_rew->SetBinContent(i, projx_new->GetBinContent(i) + fakes);
      h_reco_total_rew->SetBinError(i, h_reco_total->GetBinError(i));
    }

    // 3) Truncate reco.
    TH2D* h_response_t = trunc_2d(Form("h_response%s_rew_trunc", s.c_str()), h_response_rew, n_keep_reco);
    TH1D* h_reco_total_t = trunc_1d(Form("h_reco_total%s_rew_trunc", s.c_str()), h_reco_total_rew, n_keep_reco);
    TH1D* h_data_t = trunc_1d(Form("h_data_reco_%s_trunc", sel_label(isel)), h_data, n_keep_reco);

    TH1D* h_reco_matched_t = static_cast<TH1D*>(h_response_t->ProjectionX(Form("h_reco_matched%s_rew_trunc", s.c_str())));
    TH1D* h_truth_matched_t = static_cast<TH1D*>(h_response_t->ProjectionY(Form("h_truth_matched%s_rew_trunc", s.c_str())));
    h_reco_matched_t->SetDirectory(nullptr);
    h_truth_matched_t->SetDirectory(nullptr);

    TH1D* h_purity_t = static_cast<TH1D*>(h_reco_matched_t->Clone(Form("h_purity%s_rew_trunc", s.c_str())));
    h_purity_t->SetDirectory(nullptr);
    h_purity_t->Divide(h_reco_total_t);

    TH1D* h_eff_t = static_cast<TH1D*>(h_truth_matched_t->Clone(Form("h_efficiency%s_rew_trunc", s.c_str())));
    h_eff_t->SetDirectory(nullptr);
    h_eff_t->Divide(h_truth_total_rew);
    h_eff_t_all[isel] = h_eff_t;

    // 4) Bayes unfolding using the bintest-prior response.
    RooUnfoldResponse response(h_reco_matched_t, h_truth_matched_t, h_response_t);
    TH1D* hpur_corr = static_cast<TH1D*>(h_data_t->Clone(Form("hpur_corr_%s_rew_trunc", sel_label(isel))));
    hpur_corr->SetDirectory(nullptr);
    hpur_corr->Multiply(h_purity_t);

    RooUnfoldBayes unfold(&response, hpur_corr, itersel[isel]);
    TH1D* h_stage = static_cast<TH1D*>(unfold.Hunfold());
    TH1D* h_unf = static_cast<TH1D*>(h_stage->Clone(Form("hunfolded%s_rew_trunc", s.c_str())));
    h_unf->SetDirectory(nullptr);
    h_unf->Divide(h_eff_t);
    h_unf->Scale(1.0 / kJetEtaAcceptance);
    TH1ScaleByWidth(h_unf);

    TH1D* h_yield = static_cast<TH1D*>(h_unf->Clone(Form("h_oo_yield_per_event%s_rew_trunc", s.c_str())));
    h_yield->SetDirectory(nullptr);
    h_yield->Scale(1.0 / OOSampledEventsForSelection(isel));

    h_unf->Scale(1.0 / OOCrossSectionNormForSelection(isel));

    hunfolded[isel] = h_unf;
    h_oo_yield_per_event[isel] = h_yield;
  }

  // pp reference
  TGraphAsymmErrors* gpp = nullptr;
  TH1D* hpp = dynamic_cast<TH1D*>(fpp->Get("h_cross_section_pp"));
  if (hpp) {
    gpp = new TGraphAsymmErrors();
    gpp->SetName("g_pp_xs");
    int ip = 0;
    for (int b = 3; b <= 9; ++b) {
      gpp->SetPoint(ip, hpp->GetBinCenter(b), hpp->GetBinContent(b));
      gpp->SetPointError(ip, 0.0, 0.0, hpp->GetBinError(b), hpp->GetBinError(b));
      ++ip;
    }
  }

  // RAA cent_all + per centrality
  TGraphAsymmErrors* graa = new TGraphAsymmErrors();
  graa->SetName("graa");
  TH1D* h_raa = static_cast<TH1D*>(hunfolded[0]->Clone("h_raa"));
  h_raa->Reset("ICES"); h_raa->SetDirectory(nullptr);
  if (gpp) {
    int ip = 0;
    for (int i = 0; i < h_raa->GetNbinsX(); ++i) {
      if (i < 2 || i >= 9) continue;
      const int j = i - 2;
      const double yoo = hunfolded[0]->GetBinContent(i + 1);
      const double yooerr = hunfolded[0]->GetBinError(i + 1);
      const double bw = hunfolded[0]->GetBinWidth(i + 1);
      const double ypp = gpp->GetPointY(j);
      const double ypperrh = gpp->GetErrorYhigh(j);
      const double ypperrl = gpp->GetErrorYlow(j);
      if (!(ypp > 0.0)) continue;
      const double ratio = yoo / ypp;
      const double rh = DivideError(yoo, yooerr, ypp, ypperrl);
      const double rl = DivideError(yoo, yooerr, ypp, ypperrh);
      h_raa->SetBinContent(i + 1, ratio);
      h_raa->SetBinError(i + 1, 0.5 * (rh + rl));
      graa->SetPoint(ip, gpp->GetPointX(j), ratio);
      graa->SetPointError(ip, bw / 2.0, bw / 2.0, rl, rh);
      ++ip;
    }
  }
  TGraphAsymmErrors* graa_cent[nCentBins] = {nullptr};
  for (int ic = 0; ic < nCentBins; ++ic) {
    const int isel = ic + 1;
    const double taa = OOTaaPbInvForSelection(isel);
    graa_cent[ic] = new TGraphAsymmErrors();
    graa_cent[ic]->SetName(Form("graa_cent%d", ic));
    if (!gpp) continue;
    int ip = 0;
    for (int ib = 0; ib < h_oo_yield_per_event[isel]->GetNbinsX(); ++ib) {
      if (ib < 2 || ib >= 9) continue;
      const int ipp = ib - 2;
      const double yoo = h_oo_yield_per_event[isel]->GetBinContent(ib + 1);
      const double yooerr = h_oo_yield_per_event[isel]->GetBinError(ib + 1);
      const double bw = h_oo_yield_per_event[isel]->GetBinWidth(ib + 1);
      const double ypp = gpp->GetPointY(ipp);
      const double ypperrh = gpp->GetErrorYhigh(ipp);
      const double ypperrl = gpp->GetErrorYlow(ipp);
      const double denom = taa * ypp;
      if (denom <= 0.0) continue;
      const double ratio = yoo / denom;
      const double rh = DivideError(yoo, yooerr, ypp, ypperrl) / taa;
      const double rl = DivideError(yoo, yooerr, ypp, ypperrh) / taa;
      graa_cent[ic]->SetPoint(ip, gpp->GetPointX(ipp), ratio);
      graa_cent[ic]->SetPointError(ip, bw / 2.0, bw / 2.0, rl, rh);
      ++ip;
    }
  }

  // RCP
  TH1D* h_rcp[nCentBins - 1] = {nullptr};
  for (int ic = 0; ic < nCentBins - 1; ++ic) {
    h_rcp[ic] = static_cast<TH1D*>(hunfolded[ic + 1]->Clone(Form("h_rcp_%d", ic)));
    h_rcp[ic]->SetDirectory(nullptr);
    h_rcp[ic]->Divide(hunfolded[nCentBins]);
    h_rcp[ic]->Scale(Ncoll[nCentBins - 1] / Ncoll[ic]);
  }

  // Write output
  TFile* fout = TFile::Open("final_spectra_OO_bintest_priorrederived_dijet0_ptrecoweight0.root", "RECREATE");
  for (int isel = 0; isel < nSelections; ++isel) {
    TParameter<int>(Form("selected_iter%s", sel_suffix(isel).c_str()), itersel[isel]).Write();
    hunfolded[isel]->Write(Form("h_cross_section%s", sel_suffix(isel).c_str()));
    h_oo_yield_per_event[isel]->Write(Form("h_oo_yield_per_event%s", sel_suffix(isel).c_str()));
    h_eff_t_all[isel]->Write(Form("h_efficiency%s_rew_trunc", sel_suffix(isel).c_str()));
  }
  if (graa) graa->Write("graa");
  if (h_raa) h_raa->Write("h_raa");
  for (int ic = 0; ic < nCentBins; ++ic) if (graa_cent[ic]) graa_cent[ic]->Write(Form("graa_cent%d", ic));
  for (int ic = 0; ic < nCentBins - 1; ++ic) h_rcp[ic]->Write(Form("h_rcp_%d", ic));
  fout->Close();

  // Print: RAA bintest (prior-fixed) vs bintest (original) at truth bin centers
  std::cout << "\n=== RAA (cent_all): bintest with re-derived prior ===\n";
  for (int i = 0; i < graa->GetN(); ++i) {
    std::cout << "  pT=" << graa->GetPointX(i)
              << "  RAA=" << graa->GetPointY(i)
              << " +/- " << 0.5 * (graa->GetErrorYhigh(i) + graa->GetErrorYlow(i)) << "\n";
  }
  std::cout << "\n=== RAA per centrality (bintest priorrederived) ===\n";
  for (int ic = 0; ic < nCentBins; ++ic) {
    std::cout << "  cent" << ic << ":";
    for (int i = 0; i < graa_cent[ic]->GetN(); ++i) {
      std::cout << "  pT=" << graa_cent[ic]->GetPointX(i)
                << " RAA=" << graa_cent[ic]->GetPointY(i)
                << "+/-" << 0.5 * (graa_cent[ic]->GetErrorYhigh(i) + graa_cent[ic]->GetErrorYlow(i));
    }
    std::cout << "\n";
  }
  std::cout << "\n=== RCP (bintest priorrederived) ===\n";
  for (int ic = 0; ic < nCentBins - 1; ++ic) {
    std::cout << "  cent" << ic << "/cent" << nCentBins - 1 << ":";
    for (int b = 3; b <= 9; ++b) {
      std::cout << "  [" << h_rcp[ic]->GetBinLowEdge(b) << ","
                << h_rcp[ic]->GetBinLowEdge(b + 1) << "]="
                << h_rcp[ic]->GetBinContent(b) << "+/-" << h_rcp[ic]->GetBinError(b);
    }
    std::cout << "\n";
  }

  funfold->Close();
  fnom_prior->Close();
  fbin_prior->Close();
  if (fiter) fiter->Close();
  fpp->Close();
  std::cout << "\nWrote final_spectra_OO_bintest_priorrederived_dijet0_ptrecoweight0.root\n";
}
