// fit_raa_incl.cc
//
// Profile-likelihood chi^2 fit of inclusive R_AA to pol0 (constant) and
// pol1 (linear in pT), with 6 nuisance parameters (JES, JER, Iter, Prior,
// MBDeff, Background) treated with bifurcated up/down handling.
//
// Per-source RAA shifts are read from Systematics/systematics_combined_*
// (h_sys_<src>_{up,down}_raa_incl) which already encodes the OO x pp
// per-source combination (correlated for JES/JER, uncorrelated quad-sum
// for Iter/Prior, OO-only for MBDeff/Background).
//
// Reference: PDG 2025 Statistics review (Ch. 40, G. Cowan), Sec. 40.2.6.1.

#include <array>
#include <iostream>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TF1.h"
#include "TFile.h"
#include "TGraph.h"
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
  const std::string kSysFile =
      "../Systematics/systematics_combined_dijet0_ptrecoweight0.root";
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
      mini->SetVariable(0, "a", 0.8, 0.01);
    } else {
      mini->SetVariable(0, "a", 0.8, 0.01);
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

    std::cout << "\n=== " << tag << " fit  (R_AA inclusive) ===" << std::endl;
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

void fit_raa_incl()
{
  gStyle->SetOptStat(0);

  TFile* fd = TFile::Open(kFinalSpectra.c_str(), "READ");
  TH1D* h_data = static_cast<TH1D*>(fd->Get("h_raa"));
  if (!h_data) {
    std::cerr << "Cannot find h_raa" << std::endl;
    return;
  }
  h_data->SetDirectory(nullptr);

  TFile* fs = TFile::Open(kSysFile.c_str(), "READ");
  if (!fs || fs->IsZombie()) {
    std::cerr << "Cannot open " << kSysFile << std::endl;
    return;
  }

  std::vector<TH1D*> h_up, h_dn;
  for (const auto& s : kSources) {
    TH1D* hu = static_cast<TH1D*>(
        fs->Get(Form("h_sys_%s_up_raa_incl", s.c_str())));
    TH1D* hd = static_cast<TH1D*>(
        fs->Get(Form("h_sys_%s_down_raa_incl", s.c_str())));
    if (!hu || !hd) {
      std::cerr << "Cannot find raa shift hists for " << s << std::endl;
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

  TCanvas* c = new TCanvas("c_fit_raa_incl", "c_fit_raa_incl", 750, 650);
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
  h_data->GetYaxis()->SetTitle("R_{AA}");
  h_data->GetXaxis()->CenterTitle();
  h_data->GetYaxis()->CenterTitle();
  h_data->Draw("E");

  TLine* l1 = new TLine(kPtMin, 1.0, kPtMax, 1.0);
  l1->SetLineStyle(2);
  l1->SetLineColor(kGray + 1);
  l1->Draw();

  // Bare model lines: a (and a + b*pt) with all nuisances at zero.
  // These sit ABOVE the data because the fit pulled theta_k < 0 to
  // accommodate low data; the bare line is the central RAA estimate.
  TF1* f_pol0_bare = new TF1("f_pol0_bare", "[0]", kPtMin, kPtMax);
  f_pol0_bare->SetParameter(0, r_pol0.par[0]);
  f_pol0_bare->SetLineColor(kBlue + 1);
  f_pol0_bare->SetLineStyle(2);
  f_pol0_bare->SetLineWidth(2);
  f_pol0_bare->Draw("SAME");

  TF1* f_pol1_bare = new TF1("f_pol1_bare", "[0]+[1]*x", kPtMin, kPtMax);
  f_pol1_bare->SetParameter(0, r_pol1.par[0]);
  f_pol1_bare->SetParameter(1, r_pol1.par[1]);
  f_pol1_bare->SetLineColor(kRed + 1);
  f_pol1_bare->SetLineStyle(2);
  f_pol1_bare->SetLineWidth(2);
  f_pol1_bare->Draw("SAME");

  // Post-fit prediction mu_i = f(pt_i) * (1 + sum_k theta_k * delta_k,i).
  // This is the quantity actually compared to data in the chi2 -- it
  // passes through the points.
  auto build_postfit = [&](const FitResult& r, int npar_model) {
    const int n = static_cast<int>(ibins.size());
    auto* g = new TGraph(n);
    for (int idx = 0; idx < n; ++idx) {
      const int ib = ibins[idx];
      const double pt = h_data->GetBinCenter(ib);
      const double f_model = (npar_model == 1)
          ? r.par[0]
          : r.par[0] + r.par[1] * pt;
      double shift = 0.0;
      for (int k = 0; k < static_cast<int>(kSources.size()); ++k) {
        const double th = r.par[npar_model + k];
        const double d_eff = (th >= 0.0)
            ? th * h_up[k]->GetBinContent(ib)
            : -th * h_dn[k]->GetBinContent(ib);
        shift += d_eff;
      }
      g->SetPoint(idx, pt, f_model * (1.0 + shift));
    }
    return g;
  };

  TGraph* g_pol0_pf = build_postfit(r_pol0, 1);
  g_pol0_pf->SetLineColor(kBlue + 1);
  g_pol0_pf->SetLineWidth(3);
  g_pol0_pf->SetMarkerColor(kBlue + 1);
  g_pol0_pf->SetMarkerStyle(24);
  g_pol0_pf->Draw("L SAME");

  TGraph* g_pol1_pf = build_postfit(r_pol1, 2);
  g_pol1_pf->SetLineColor(kRed + 1);
  g_pol1_pf->SetLineWidth(3);
  g_pol1_pf->SetMarkerColor(kRed + 1);
  g_pol1_pf->SetMarkerStyle(25);
  g_pol1_pf->Draw("L SAME");

  h_data->Draw("E SAME");

  TLegend* leg = new TLegend(0.40, 0.58, 0.93, 0.88);
  SetLegendStyle(leg);
  leg->SetTextSize(0.026);
  leg->AddEntry(h_data, "R_{AA} inclusive (0-100%)", "PE");
  leg->AddEntry(g_pol0_pf,
                Form("pol0 post-fit #mu_{i} (#chi^{2}/ndf = %.2f/%d)",
                     r_pol0.chi2, r_pol0.ndf),
                "L");
  leg->AddEntry(f_pol0_bare,
                Form("pol0 bare a = %.3f #pm %.3f (#theta_{k}=0)",
                     r_pol0.par[0], r_pol0.err[0]),
                "L");
  leg->AddEntry(g_pol1_pf,
                Form("pol1 post-fit #mu_{i} (#chi^{2}/ndf = %.2f/%d)",
                     r_pol1.chi2, r_pol1.ndf),
                "L");
  leg->AddEntry(f_pol1_bare,
                Form("pol1 bare a+b#timesp_{T} (#theta_{k}=0)"),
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
  c->SaveAs("plots/c_fit_raa_incl.pdf");

  fd->Close();
  fs->Close();

  std::cout << "\nDone -> plots/c_fit_raa_incl.pdf" << std::endl;
}
