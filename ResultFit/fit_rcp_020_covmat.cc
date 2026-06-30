// fit_rcp_020_covmat.cc
//
// Symmetric-covariance shortcut with D'Agostini iterative fix:
// fit R_CP (0-20% / 60-80%) to pol0 and pol1 using one symmetrized
// systematic covariance V_sym = 0.5 * (Cov+ + Cov-) instead of nuisance
// parameters.  Compare against the NP method in fit_rcp_020.cc.
//
// chi^2 = Delta^T V_total^{-1} Delta
//   Delta_i  = data_i - f(pT_i)
//   V_total  = V_stat + V_sys
//   V_stat   = diag(sigma_stat_i^2)
//   V_sys(i,j) = 0.5 * ( Cov+(i,j) + Cov-(i,j) ) * mu_i * mu_j
//
// D'Agostini iteration: scale relative covariance by mu_i * mu_j (the
// current model prediction) instead of data_i * data_j.  Removes the
// Peelle's Pertinent Puzzle bias that pulls the fit outside the data
// range when correlated systematics are present.  Iterate until the
// fitted parameters stabilize.
//
// Refs:
//   D'Agostini, NIM A346 (1994) 306  (covariance + Peelle's puzzle)
//   ATLAS+CMS top combination, arXiv:2205.13830  (symmetrize+correlate)

#include <iostream>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TF1.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TMath.h"
#include "TMatrixD.h"
#include "TMatrixDSym.h"
#include "TStyle.h"
#include "TSystem.h"

#include "Math/Factory.h"
#include "Math/Functor.h"
#include "Math/Minimizer.h"

#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"

namespace
{
  const std::string kFinalSpectra =
      "../FinalSpectra/final_spectra_OO_dijet0_ptrecoweight0.root";
  const std::string kCorrFile =
      "../Systematics/rcp_correlation_dijet0_ptrecoweight0.root";
  const double kPtMin = 19.0;
  const double kPtMax = 60.0;

  struct FitResult {
    std::vector<double> par;
    std::vector<double> err;
    double chi2;
    int ndf;
  };

  FitResult run_fit(int npar_model,
                    const std::vector<double>& pt,
                    const std::vector<double>& y,
                    const TMatrixDSym& Vinv,
                    const std::string& tag)
  {
    const int n_bins = static_cast<int>(pt.size());

    auto chi2_fn = [npar_model, n_bins, &pt, &y, &Vinv]
                   (const double* par) -> double {
      std::vector<double> delta(n_bins, 0.0);
      for (int i = 0; i < n_bins; ++i) {
        const double f_model = (npar_model == 1)
            ? par[0]
            : par[0] + par[1] * pt[i];
        delta[i] = y[i] - f_model;
      }
      double chi2 = 0.0;
      for (int i = 0; i < n_bins; ++i) {
        for (int j = 0; j < n_bins; ++j) {
          chi2 += delta[i] * Vinv(i, j) * delta[j];
        }
      }
      return chi2;
    };

    ROOT::Math::Minimizer* mini =
        ROOT::Math::Factory::CreateMinimizer("Minuit2", "Migrad");
    mini->SetMaxFunctionCalls(100000);
    mini->SetTolerance(0.001);
    mini->SetPrintLevel(0);

    ROOT::Math::Functor f(chi2_fn, npar_model);
    mini->SetFunction(f);

    if (npar_model == 1) {
      mini->SetVariable(0, "a", 0.5, 0.01);
    } else {
      mini->SetVariable(0, "a", 0.5, 0.01);
      mini->SetVariable(1, "b", 0.0, 0.001);
    }

    mini->Minimize();

    FitResult r;
    r.par.assign(mini->X(), mini->X() + npar_model);
    r.err.assign(mini->Errors(), mini->Errors() + npar_model);
    r.chi2 = mini->MinValue();
    r.ndf = n_bins - npar_model;

    std::cout << "\n=== " << tag
              << " fit  (symmetrized covariance) ===" << std::endl;
    if (npar_model == 1) {
      std::cout << "  a = " << r.par[0] << " +/- " << r.err[0] << std::endl;
    } else {
      std::cout << "  a = " << r.par[0] << " +/- " << r.err[0] << std::endl;
      std::cout << "  b = " << r.par[1] << " +/- " << r.err[1] << std::endl;
    }
    std::cout << "  chi2 / ndf = " << r.chi2 << " / " << r.ndf
              << "  =  " << r.chi2 / r.ndf << std::endl;
    std::cout << "  p-value    = " << TMath::Prob(r.chi2, r.ndf) << std::endl;

    delete mini;
    return r;
  }
}

void fit_rcp_020_covmat()
{
  gStyle->SetOptStat(0);

  TFile* fd = TFile::Open(kFinalSpectra.c_str(), "READ");
  TH1D* h_data = static_cast<TH1D*>(fd->Get("h_rcp_0"));
  h_data->SetDirectory(nullptr);

  TFile* fc = TFile::Open(kCorrFile.c_str(), "READ");
  TH2D* h_cov_pos = static_cast<TH2D*>(fc->Get("h_cov_pos_rcp_020"));
  TH2D* h_cov_neg = static_cast<TH2D*>(fc->Get("h_cov_neg_rcp_020"));
  if (!h_cov_pos || !h_cov_neg) {
    std::cerr << "Cannot read Cov+/Cov- from " << kCorrFile << std::endl;
    return;
  }
  h_cov_pos->SetDirectory(nullptr);
  h_cov_neg->SetDirectory(nullptr);

  std::vector<int> ibins;
  std::vector<double> pt, y, stat;
  for (int ib = 1; ib <= h_data->GetNbinsX(); ++ib) {
    const double p = h_data->GetBinCenter(ib);
    if (p < kPtMin || p > kPtMax) continue;
    ibins.push_back(ib);
    pt.push_back(p);
    y.push_back(h_data->GetBinContent(ib));
    stat.push_back(h_data->GetBinError(ib));
  }
  const int n_bins = static_cast<int>(ibins.size());
  std::cout << "Fit range: " << kPtMin << " - " << kPtMax << " GeV  ("
            << n_bins << " bins)" << std::endl;

  auto build_Vinv = [&](const std::vector<double>& mu) {
    TMatrixDSym V(n_bins);
    for (int i = 0; i < n_bins; ++i) {
      for (int j = 0; j < n_bins; ++j) {
        const double cov_pos = h_cov_pos->GetBinContent(ibins[i], ibins[j]);
        const double cov_neg = h_cov_neg->GetBinContent(ibins[i], ibins[j]);
        double Vij = 0.5 * (cov_pos + cov_neg) * mu[i] * mu[j];
        if (i == j) Vij += stat[i] * stat[i];
        V(i, j) = Vij;
      }
    }
    double det = 0.0;
    V.Invert(&det);
    return V;
  };

  auto eval_model = [&](int npar_model, const std::vector<double>& par) {
    std::vector<double> mu(n_bins, 0.0);
    for (int i = 0; i < n_bins; ++i) {
      mu[i] = (npar_model == 1) ? par[0] : par[0] + par[1] * pt[i];
    }
    return mu;
  };

  auto run_dagostini = [&](int npar_model, const std::string& tag) {
    std::vector<double> mu_curr = y;  // seed: data values
    FitResult r;
    const int max_iter = 30;
    const double tol = 1e-5;
    for (int it = 0; it < max_iter; ++it) {
      TMatrixDSym Vinv = build_Vinv(mu_curr);
      r = run_fit(npar_model, pt, y, Vinv, tag);
      std::vector<double> mu_new = eval_model(npar_model, r.par);
      double dmax = 0.0;
      for (int i = 0; i < n_bins; ++i) {
        dmax = std::max(dmax, std::abs(mu_new[i] - mu_curr[i]));
      }
      std::cout << "  D'Agostini iter " << it << "  max |mu_new - mu_curr| = "
                << dmax << std::endl;
      if (dmax < tol) {
        std::cout << "  converged after " << it + 1 << " iterations"
                  << std::endl;
        break;
      }
      mu_curr = mu_new;
    }
    return r;
  };

  FitResult r_pol0 = run_dagostini(1, "pol0");
  FitResult r_pol1 = run_dagostini(2, "pol1");

  TCanvas* c = new TCanvas("c_fit_rcp_020_covmat", "c_fit_rcp_020_covmat",
                            750, 650);
  c->SetTicks(1, 1);
  c->SetLeftMargin(0.13);
  c->SetRightMargin(0.05);
  c->SetTopMargin(0.06);
  c->SetBottomMargin(0.12);

  h_data->SetMarkerStyle(20);
  h_data->SetMarkerColor(kBlack);
  h_data->SetLineColor(kBlack);
  h_data->SetMarkerSize(1.1);
  h_data->GetXaxis()->SetRangeUser(kPtMin, kPtMax);
  h_data->SetMinimum(0.0);
  h_data->SetMaximum(1.4);
  h_data->SetTitle("");
  h_data->GetXaxis()->SetTitle("p_{T}^{jet} [GeV]");
  h_data->GetYaxis()->SetTitle("R_{CP}");
  h_data->GetXaxis()->CenterTitle();
  h_data->GetYaxis()->CenterTitle();
  h_data->Draw("E");

  TLine* l1 = new TLine(kPtMin, 1.0, kPtMax, 1.0);
  l1->SetLineStyle(2);
  l1->SetLineColor(kGray + 1);
  l1->Draw();

  TF1* f_pol0 = new TF1("f_pol0", "[0]", kPtMin, kPtMax);
  f_pol0->SetParameter(0, r_pol0.par[0]);
  f_pol0->SetLineColor(kBlue + 1);
  f_pol0->SetLineWidth(2);
  f_pol0->Draw("SAME");

  TF1* f_pol1 = new TF1("f_pol1", "[0]+[1]*x", kPtMin, kPtMax);
  f_pol1->SetParameter(0, r_pol1.par[0]);
  f_pol1->SetParameter(1, r_pol1.par[1]);
  f_pol1->SetLineColor(kRed + 1);
  f_pol1->SetLineWidth(2);
  f_pol1->Draw("SAME");

  h_data->Draw("E SAME");

  TLegend* leg = new TLegend(0.50, 0.65, 0.93, 0.88);
  SetLegendStyle(leg);
  leg->SetTextSize(0.030);
  leg->AddEntry(h_data, "R_{CP}  0-20% / 60-80%", "PE");
  leg->AddEntry(f_pol0,
                Form("pol0: a = %.3f #pm %.3f, #chi^{2}/ndf = %.2f/%d",
                     r_pol0.par[0], r_pol0.err[0], r_pol0.chi2, r_pol0.ndf),
                "L");
  leg->AddEntry(f_pol1,
                Form("pol1: a+b#timesp_{T}, #chi^{2}/ndf = %.2f/%d",
                     r_pol1.chi2, r_pol1.ndf),
                "L");
  leg->Draw();

  TLatex tx;
  tx.SetNDC();
  tx.SetTextFont(42);
  tx.SetTextSize(0.034);
  tx.DrawLatex(0.16, 0.90, "#bf{#it{sPHENIX}} Internal");
  tx.DrawLatex(0.16, 0.85, "O+O #sqrt{s_{NN}} = 200 GeV");
  tx.DrawLatex(0.16, 0.80, "anti-k_{t} #it{R}=0.4");
  tx.DrawLatex(0.16, 0.75, "V_{sys} = #frac{1}{2}(Cov^{+}+Cov^{#minus}) #upoint #mu_{i}#mu_{j} (D'Agostini)");

  gSystem->mkdir("plots", true);
  c->SaveAs("plots/c_fit_rcp_020_covmat.pdf");

  fd->Close();
  fc->Close();

  std::cout << "\nDone -> plots/c_fit_rcp_020_covmat.pdf" << std::endl;
}
