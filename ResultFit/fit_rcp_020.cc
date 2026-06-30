// fit_rcp_020.cc
//
// Profile-likelihood chi^2 fit of R_CP (0-20% / 60-80%) to pol0 (constant)
// and pol1 (linear in pT), with 6 nuisance parameters (JES, JER,
// Iter, Prior, MBDeff, Background) treated with bifurcated up/down handling.
//
// Statistics:
//   chi^2 = sum_i [ data_i - f(pT_i) * (1 + sum_k theta_k * delta_i,k(sign)) ]^2
//                / sigma_stat,i^2
//         + sum_k theta_k^2
//   delta_i,k(sign) = h_unc_rcp_<src>_up_020(i)    if theta_k >= 0
//                     h_unc_rcp_<src>_down_020(i)  if theta_k <  0
//
// Reference: PDG 2025 Statistics review (Ch. 40, G. Cowon), Sec. 40.2.6
// "Nuisance parameters" / 40.2.6.1 "Frequentist treatment".

#include <array>
#include <iostream>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TF1.h"
#include "TFile.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TMath.h"
#include "TStyle.h"
#include "TSystem.h"

#include "Math/Factory.h"
#include "Math/Functor.h"
#include "Math/Minimizer.h"

#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"

namespace
{
  const std::vector<std::string> kSources = {
      "jes", "jer", "unfold", "prior", "mbdeff", "background"};
  const std::vector<std::string> kSourceFiles = {
      "../Systematics/JES/jes_systematics_dijet0_ptrecoweight0.root",
      "../Systematics/JER/jer_systematics_dijet0_ptrecoweight0.root",
      "../Systematics/Unfolding/unfolding_systematics_dijet0_ptrecoweight0.root",
      "../Systematics/Prior/prior_systematics_dijet0_ptrecoweight0.root",
      "../Systematics/MBDEff/mbdeff_systematics_dijet0_ptrecoweight0.root",
      "../Systematics/Background/background_systematics_dijet0_ptrecoweight0.root",
  };
  const std::string kFinalSpectra =
      "../FinalSpectra/final_spectra_OO_dijet0_ptrecoweight0.root";
  const double kPtMin = 19.0;
  const double kPtMax = 60.0;

  struct FitResult {
    std::vector<double> par;
    std::vector<double> err;
    double chi2;
    int ndf;
  };

  FitResult run_fit(int npar_model,
                    const std::vector<int>& ibins,
                    TH1D* h_data,
                    const std::vector<TH1D*>& h_up,
                    const std::vector<TH1D*>& h_dn,
                    const std::string& tag)
  {
    const int n_src = static_cast<int>(kSources.size());
    const int n_bins = static_cast<int>(ibins.size());
    const int npar = npar_model + n_src;

    auto chi2_fn = [npar_model, n_src, n_bins, &ibins, h_data, &h_up, &h_dn]
                   (const double* par) -> double {
      double chi2 = 0.0;
      for (int idx = 0; idx < n_bins; ++idx) {
        const int ib = ibins[idx];
        const double pt = h_data->GetBinCenter(ib);
        const double dy = h_data->GetBinContent(ib);
        const double ds = h_data->GetBinError(ib);
        if (ds <= 0.0) continue;

        const double f_model = (npar_model == 1)
            ? par[0]
            : par[0] + par[1] * pt;

        double shift = 0.0;
        for (int k = 0; k < n_src; ++k) {
          const double th = par[npar_model + k];
          const double d_eff = (th >= 0.0)
              ? th * h_up[k]->GetBinContent(ib)
              : -th * h_dn[k]->GetBinContent(ib);
          shift += d_eff;
        }
        const double mu = f_model * (1.0 + shift);
        const double r = (dy - mu) / ds;
        chi2 += r * r;
      }
      for (int k = 0; k < n_src; ++k) {
        const double th = par[npar_model + k];
        chi2 += th * th;
      }
      return chi2;
    };

    ROOT::Math::Minimizer* mini =
        ROOT::Math::Factory::CreateMinimizer("Minuit2", "Migrad");
    mini->SetMaxFunctionCalls(200000);
    mini->SetTolerance(0.001);
    mini->SetPrintLevel(0);

    ROOT::Math::Functor f(chi2_fn, npar);
    mini->SetFunction(f);

    if (npar_model == 1) {
      mini->SetVariable(0, "a", 0.5, 0.01);
    } else {
      mini->SetVariable(0, "a", 0.5, 0.01);
      mini->SetVariable(1, "b", 0.0, 0.001);
    }
    for (int k = 0; k < n_src; ++k) {
      mini->SetVariable(npar_model + k,
                        Form("theta_%s", kSources[k].c_str()),
                        0.0, 0.1);
    }

    mini->Minimize();

    FitResult r;
    r.par.assign(mini->X(), mini->X() + npar);
    r.err.assign(mini->Errors(), mini->Errors() + npar);
    r.chi2 = mini->MinValue();
    r.ndf = n_bins - npar_model;

    std::cout << "\n=== " << tag
              << " fit  (R_CP 0-20% / 60-80%) ===" << std::endl;
    if (npar_model == 1) {
      std::cout << "  a = " << r.par[0] << " +/- " << r.err[0] << std::endl;
    } else {
      std::cout << "  a = " << r.par[0] << " +/- " << r.err[0] << std::endl;
      std::cout << "  b = " << r.par[1] << " +/- " << r.err[1] << std::endl;
    }
    for (int k = 0; k < n_src; ++k) {
      std::cout << "  theta_" << kSources[k] << " = "
                << r.par[npar_model + k] << " +/- "
                << r.err[npar_model + k] << std::endl;
    }
    std::cout << "  chi2 / ndf = " << r.chi2 << " / " << r.ndf
              << "  =  " << r.chi2 / r.ndf << std::endl;
    std::cout << "  p-value    = " << TMath::Prob(r.chi2, r.ndf) << std::endl;

    delete mini;
    return r;
  }
}

void fit_rcp_020()
{
  gStyle->SetOptStat(0);

  TFile* fd = TFile::Open(kFinalSpectra.c_str(), "READ");
  if (!fd || fd->IsZombie()) {
    std::cerr << "Cannot open " << kFinalSpectra << std::endl;
    return;
  }
  TH1D* h_data = static_cast<TH1D*>(fd->Get("h_rcp_0"));
  if (!h_data) {
    std::cerr << "Cannot find h_rcp_0" << std::endl;
    return;
  }
  h_data->SetDirectory(nullptr);

  std::vector<TFile*> f_src;
  std::vector<TH1D*> h_up, h_dn;
  for (size_t k = 0; k < kSources.size(); ++k) {
    TFile* f = TFile::Open(kSourceFiles[k].c_str(), "READ");
    if (!f || f->IsZombie()) {
      std::cerr << "Cannot open " << kSourceFiles[k] << std::endl;
      return;
    }
    f_src.push_back(f);
    TH1D* hu = static_cast<TH1D*>(
        f->Get(Form("h_unc_rcp_%s_up_020", kSources[k].c_str())));
    TH1D* hd = static_cast<TH1D*>(
        f->Get(Form("h_unc_rcp_%s_down_020", kSources[k].c_str())));
    if (!hu || !hd) {
      std::cerr << "Cannot find shift hists for " << kSources[k] << std::endl;
      return;
    }
    hu->SetDirectory(nullptr);
    hd->SetDirectory(nullptr);
    h_up.push_back(hu);
    h_dn.push_back(hd);
  }

  std::vector<int> ibins;
  for (int ib = 1; ib <= h_data->GetNbinsX(); ++ib) {
    const double pt = h_data->GetBinCenter(ib);
    if (pt >= kPtMin && pt <= kPtMax) ibins.push_back(ib);
  }
  std::cout << "Fit range: " << kPtMin << " - " << kPtMax << " GeV  ("
            << ibins.size() << " bins)" << std::endl;

  FitResult r_pol0 = run_fit(1, ibins, h_data, h_up, h_dn, "pol0");
  FitResult r_pol1 = run_fit(2, ibins, h_data, h_up, h_dn, "pol1");

  TCanvas* c = new TCanvas("c_fit_rcp_020", "c_fit_rcp_020", 750, 650);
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

  gSystem->mkdir("plots", true);
  c->SaveAs("plots/c_fit_rcp_020.pdf");

  fd->Close();
  for (auto* f : f_src) f->Close();

  std::cout << "\nDone -> plots/c_fit_rcp_020.pdf" << std::endl;
}
