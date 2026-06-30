#include <iostream>
#include <string>
#include <vector>

#include "TFile.h"
#include "TF1.h"
#include "TH1D.h"
#include "TH2D.h"

#include "unfolding_workflow.h"

namespace
{
  void print_fit_values(TFile& f, const char* name, const std::vector<double>& pts)
  {
    TF1* fn = static_cast<TF1*>(f.Get(name));
    std::cout << name;
    if (!fn) {
      std::cout << " MISSING" << std::endl;
      return;
    }
    for (double x : pts) std::cout << " " << x << ":" << fn->Eval(x);
    std::cout << std::endl;
  }

  void print_fit_ratio(TFile& f0, TFile& f1, const char* name, const std::vector<double>& pts)
  {
    TF1* a = static_cast<TF1*>(f0.Get(name));
    TF1* b = static_cast<TF1*>(f1.Get(name));
    std::cout << name;
    if (!a || !b) {
      std::cout << " MISSING" << std::endl;
      return;
    }
    for (double x : pts) {
      const double va = a->Eval(x);
      const double vb = b->Eval(x);
      std::cout << " " << x << ":" << ((va != 0.0) ? vb / va : 0.0);
    }
    std::cout << std::endl;
  }

  void print_hist_ratio(TFile& f0, TFile& f1, const char* name)
  {
    TH1D* h0 = static_cast<TH1D*>(f0.Get(name));
    TH1D* h1 = static_cast<TH1D*>(f1.Get(name));
    std::cout << name << std::endl;
    if (!h0 || !h1) {
      std::cout << "  missing" << std::endl;
      return;
    }
    for (int ib = 1; ib <= h0->GetNbinsX(); ++ib) {
      const double a = h0->GetBinContent(ib);
      const double b = h1->GetBinContent(ib);
      std::cout << "  bin " << ib
                << " [" << h0->GetXaxis()->GetBinLowEdge(ib)
                << "," << h0->GetXaxis()->GetBinUpEdge(ib)
                << "): ratio=" << ((a != 0.0) ? b / a : 0.0)
                << " val0=" << a
                << " val1=" << b
                << std::endl;
    }
  }

  void print_iter1_ratio(TFile& f0, TFile& f1, const char* hist_name)
  {
    TH1D* h0 = static_cast<TH1D*>(f0.Get(hist_name));
    TH1D* h1 = static_cast<TH1D*>(f1.Get(hist_name));
    std::cout << hist_name << std::endl;
    if (!h0 || !h1) {
      std::cout << "  missing" << std::endl;
      return;
    }
    for (int ib = 1; ib <= h0->GetNbinsX(); ++ib) {
      const double a = h0->GetBinContent(ib);
      const double b = h1->GetBinContent(ib);
      std::cout << "  bin " << ib
                << " [" << h0->GetXaxis()->GetBinLowEdge(ib)
                << "," << h0->GetXaxis()->GetBinUpEdge(ib)
                << "): ratio=" << ((a != 0.0) ? b / a : 0.0)
                << " val0=" << a
                << " val1=" << b
                << std::endl;
    }
  }

  void print_response_row_shape_ratio(TFile& f0, TFile& f1, const char* hist_name)
  {
    TH2D* h0 = static_cast<TH2D*>(f0.Get(hist_name));
    TH2D* h1 = static_cast<TH2D*>(f1.Get(hist_name));
    std::cout << hist_name << std::endl;
    if (!h0 || !h1) {
      std::cout << "  missing" << std::endl;
      return;
    }
    for (int iy = 1; iy <= h0->GetNbinsY(); ++iy) {
      double s0 = 0.0;
      double s1 = 0.0;
      for (int ix = 1; ix <= h0->GetNbinsX(); ++ix) {
        s0 += h0->GetBinContent(ix, iy);
        s1 += h1->GetBinContent(ix, iy);
      }
      std::cout << "  truth bin " << iy
                << " [" << h0->GetYaxis()->GetBinLowEdge(iy)
                << "," << h0->GetYaxis()->GetBinUpEdge(iy)
                << ")";
      if (s0 <= 0.0 || s1 <= 0.0) {
        std::cout << " empty" << std::endl;
        continue;
      }
      std::cout << ":";
      for (int ix = 1; ix <= h0->GetNbinsX(); ++ix) {
        const double p0 = h0->GetBinContent(ix, iy) / s0;
        const double p1 = h1->GetBinContent(ix, iy) / s1;
        std::cout << " reco[" << h0->GetXaxis()->GetBinLowEdge(ix)
                  << "," << h0->GetXaxis()->GetBinUpEdge(ix)
                  << ")=" << ((p0 != 0.0) ? p1 / p0 : 0.0);
      }
      std::cout << std::endl;
    }
  }
}

void diagnose_pt_weighting_oo(const bool applyDijetCut = false,
                              const bool applyEmcalFracCut = true)
{
  const std::string corr_name =
      UnfoldingWorkflow::corrections_weight_file(applyDijetCut, applyEmcalFracCut);
  TFile fcorr(corr_name.c_str(), "READ");
  if (fcorr.IsZombie()) {
    std::cerr << "Failed to open corrections file: " << corr_name << std::endl;
    return;
  }

  std::cout << "=== Reco pT weight fits ===" << std::endl;
  const std::vector<double> pts = {20., 30., 40., 50., 60., 70.};
  for (const char* name : {"f_pt_ratio_all_best",
                           "f_pt_ratio_cent_0_best",
                           "f_pt_ratio_cent_1_best",
                           "f_pt_ratio_cent_2_best",
                           "f_pt_ratio_cent_3_best"}) {
    print_fit_values(fcorr, name, pts);
  }

  const std::string tag0 = UnfoldingWorkflow::option_tag(false, applyDijetCut, applyEmcalFracCut);
  const std::string tag1 = UnfoldingWorkflow::option_tag(true,  applyDijetCut, applyEmcalFracCut);

  TFile fprior0(UnfoldingWorkflow::option_root("baseline_prior_weights", false, applyDijetCut, applyEmcalFracCut).c_str(), "READ");
  TFile fprior1(UnfoldingWorkflow::option_root("baseline_prior_weights", true,  applyDijetCut, applyEmcalFracCut).c_str(), "READ");
  if (fprior0.IsZombie() || fprior1.IsZombie()) {
    std::cerr << "Failed to open baseline prior files" << std::endl;
    return;
  }

  std::cout << "\n=== Prior fit ratio: ptrecoweight1 / ptrecoweight0 ===" << std::endl;
  for (const char* name : {"f_prior_weight_all_pol4",
                           "f_prior_weight_cent0_pol4",
                           "f_prior_weight_cent1_pol4",
                           "f_prior_weight_cent2_pol4",
                           "f_prior_weight_cent3_pol4"}) {
    print_fit_ratio(fprior0, fprior1, name, pts);
  }

  TFile funf0(UnfoldingWorkflow::option_root("unfolding_output", false, applyDijetCut, applyEmcalFracCut).c_str(), "READ");
  TFile funf1(UnfoldingWorkflow::option_root("unfolding_output", true,  applyDijetCut, applyEmcalFracCut).c_str(), "READ");
  if (funf0.IsZombie() || funf1.IsZombie()) {
    std::cerr << "Failed to open unfolding output files" << std::endl;
    return;
  }

  std::cout << "\n=== Nominal histogram ratios: ptrecoweight1 / ptrecoweight0 ===" << std::endl;
  for (const char* name : {"h_purity_nominal",
                           "h_efficiency_nominal",
                           "h_truth_total_nominal",
                           "h_reco_total_nominal"}) {
    print_hist_ratio(funf0, funf1, name);
  }

  TFile fiter0(UnfoldingWorkflow::option_root("iter_stability", false, applyDijetCut, applyEmcalFracCut).c_str(), "READ");
  TFile fiter1(UnfoldingWorkflow::option_root("iter_stability", true,  applyDijetCut, applyEmcalFracCut).c_str(), "READ");
  if (fiter0.IsZombie() || fiter1.IsZombie()) {
    std::cerr << "Failed to open iter_stability files" << std::endl;
    return;
  }

  std::cout << "\n=== Iteration-1 unfolded spectrum ratio: ptrecoweight1 / ptrecoweight0 ===" << std::endl;
  for (const char* name : {"h_data_unfold_final_all_itercheck_iter1",
                           "h_data_unfold_final_cent0_itercheck_iter1",
                           "h_data_unfold_final_cent1_itercheck_iter1",
                           "h_data_unfold_final_cent2_itercheck_iter1",
                           "h_data_unfold_final_cent3_itercheck_iter1"}) {
    print_iter1_ratio(fiter0, fiter1, name);
  }

  std::cout << "\n=== Row-normalized response-shape ratio: ptrecoweight1 / ptrecoweight0 ===" << std::endl;
  for (const char* name : {"h_response_all_nominal",
                           "h_response_cent0_nominal",
                           "h_response_cent1_nominal",
                           "h_response_cent2_nominal",
                           "h_response_cent3_nominal"}) {
    print_response_row_shape_ratio(funf0, funf1, name);
  }
}
