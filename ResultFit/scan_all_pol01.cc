// scan_all_pol01.cc
//
// Runs pol0 and pol1 fits on all 5 RAA + 5 RCP observables, with both
// methods (NP profile-likelihood, 1/2*(Cov+ + Cov-) symmetric covariance
// with D'Agostini iteration).
//
// For each observable and each method, reports:
//   chi2_pol0/ndf,  chi2_pol1/ndf,  Delta_chi2,  significance = sqrt(Delta_chi2)
//
// The significance is the Wilks 1-dof n-sigma in favor of pol1 over pol0.

#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TF1.h"
#include "TFile.h"
#include "TGraph.h"
#include "TGraphAsymmErrors.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TMath.h"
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
  const std::vector<std::string> kSources = {
      "jes", "jer", "unfold", "prior", "mbdeff", "background"};
  const std::string kSysFile =
      "../Systematics/systematics_combined_dijet0_ptrecoweight0.root";
  const std::string kFinalSpectra =
      "../FinalSpectra/final_spectra_OO_dijet0_ptrecoweight0.root";
  const std::string kRaaCorrFile =
      "../Systematics/raa_correlation_dijet0_ptrecoweight0.root";
  const std::string kRcpCorrFile =
      "../Systematics/rcp_correlation_dijet0_ptrecoweight0.root";
  const double kPtMin = 19.0;
  const double kPtMax = 60.0;

  struct Observable {
    std::string key;        // e.g. "raa_incl", "rcp_020"
    std::string data_hist;  // e.g. "h_raa", "h_rcp_0"
    std::string corr_file;  // raa or rcp correlation file
    std::string y_label;    // "R_{AA}" or "R_{CP}"
    std::string cent_label; // shown on canvas, e.g. "0-100%"
  };

  struct FitOut {
    double a;
    double sa;
    double b;
    double sb;
    double chi2;
    int    ndf;
    std::vector<double> theta;  // NP nuisance pulls (size = n_sources); empty for Cov fit
  };

  // ---------- NP profile-likelihood fit ----------
  FitOut np_fit(int npar_model,
                const std::vector<int>& ibins,
                TH1D* h_data,
                const std::vector<TH1D*>& h_up,
                const std::vector<TH1D*>& h_dn,
                double a_seed)
  {
    const int n_src = static_cast<int>(kSources.size());
    const int n_bins = static_cast<int>(ibins.size());
    const int npar = npar_model + n_src;

    auto chi2_fn = [&](const double* par) -> double {
      double chi2 = 0.0;
      for (int idx = 0; idx < n_bins; ++idx) {
        const int ib = ibins[idx];
        const double pt = h_data->GetBinCenter(ib);
        const double dy = h_data->GetBinContent(ib);
        const double ds = h_data->GetBinError(ib);
        if (ds <= 0.0) continue;
        const double f_model = (npar_model == 1)
            ? par[0] : par[0] + par[1] * pt;
        double shift = 0.0;
        for (int k = 0; k < n_src; ++k) {
          const double th = par[npar_model + k];
          shift += (th >= 0.0)
              ? th * h_up[k]->GetBinContent(ib)
              : -th * h_dn[k]->GetBinContent(ib);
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
      mini->SetVariable(0, "a", a_seed, 0.01);
    } else {
      mini->SetVariable(0, "a", a_seed, 0.01);
      mini->SetVariable(1, "b", 0.0, 0.001);
    }
    for (int k = 0; k < n_src; ++k) {
      mini->SetVariable(npar_model + k,
                        Form("theta_%s", kSources[k].c_str()),
                        0.0, 0.1);
    }
    mini->Minimize();

    FitOut o{};
    o.a = mini->X()[0];
    o.sa = mini->Errors()[0];
    if (npar_model == 2) {
      o.b = mini->X()[1];
      o.sb = mini->Errors()[1];
    }
    o.chi2 = mini->MinValue();
    o.ndf = n_bins - npar_model;
    o.theta.resize(n_src);
    for (int k = 0; k < n_src; ++k) o.theta[k] = mini->X()[npar_model + k];
    delete mini;
    return o;
  }

  // ---------- 1/2*(Cov+ + Cov-) D'Agostini fit ----------
  FitOut cov_fit(int npar_model,
                 const std::vector<double>& pt,
                 const std::vector<double>& y,
                 const std::vector<double>& stat,
                 const std::vector<int>&    ibins,
                 TH2D* h_cov_pos,
                 TH2D* h_cov_neg,
                 double a_seed)
  {
    const int n_bins = static_cast<int>(pt.size());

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

    auto eval_model = [&](int npm, const std::vector<double>& par) {
      std::vector<double> mu(n_bins, 0.0);
      for (int i = 0; i < n_bins; ++i)
        mu[i] = (npm == 1) ? par[0] : par[0] + par[1] * pt[i];
      return mu;
    };

    auto one_fit = [&](const TMatrixDSym& Vinv) {
      auto chi2_fn = [&](const double* par) -> double {
        std::vector<double> delta(n_bins, 0.0);
        for (int i = 0; i < n_bins; ++i) {
          const double f_model = (npar_model == 1)
              ? par[0] : par[0] + par[1] * pt[i];
          delta[i] = y[i] - f_model;
        }
        double chi2 = 0.0;
        for (int i = 0; i < n_bins; ++i)
          for (int j = 0; j < n_bins; ++j)
            chi2 += delta[i] * Vinv(i, j) * delta[j];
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
        mini->SetVariable(0, "a", a_seed, 0.01);
      } else {
        mini->SetVariable(0, "a", a_seed, 0.01);
        mini->SetVariable(1, "b", 0.0, 0.001);
      }
      mini->Minimize();
      FitOut o{};
      o.a = mini->X()[0];
      o.sa = mini->Errors()[0];
      if (npar_model == 2) {
        o.b = mini->X()[1];
        o.sb = mini->Errors()[1];
      }
      o.chi2 = mini->MinValue();
      o.ndf = n_bins - npar_model;
      delete mini;
      return o;
    };

    std::vector<double> mu_curr = y;
    FitOut r{};
    const int max_iter = 30;
    const double tol = 1e-5;
    for (int it = 0; it < max_iter; ++it) {
      TMatrixDSym Vinv = build_Vinv(mu_curr);
      r = one_fit(Vinv);
      std::vector<double> mu_new = eval_model(npar_model,
                                              (npar_model == 1)
                                                  ? std::vector<double>{r.a}
                                                  : std::vector<double>{r.a, r.b});
      double dmax = 0.0;
      for (int i = 0; i < n_bins; ++i)
        dmax = std::max(dmax, std::abs(mu_new[i] - mu_curr[i]));
      if (dmax < tol) break;
      mu_curr = mu_new;
    }
    return r;
  }

  // Unified draw: pol0 and pol1 are drawn as their BARE model curves (flat / linear).
  // Data points get a sys uncertainty band (source quadrature, asymmetric) so the
  // viewer can see whether the line is consistent with the data within total error.
  // The chi2/Delta-chi2 quoted are from the proper correlated fit (NP or Cov).
  void draw_fit(const Observable& ob,
                TH1D* h_data,
                const std::vector<int>& ibins,
                const std::vector<TH1D*>& h_up,
                const std::vector<TH1D*>& h_dn,
                const FitOut& f0, const FitOut& f1,
                const std::string& method_label,
                const std::string& tag)
  {
    const int n_src = static_cast<int>(kSources.size());
    const int n_bins = static_cast<int>(ibins.size());

    gStyle->SetOptStat(0);
    TCanvas* c = new TCanvas(Form("c_fit_%s_%s", ob.key.c_str(), tag.c_str()),
                             "", 750, 650);
    c->SetTicks(1, 1);
    c->SetLeftMargin(0.13);
    c->SetRightMargin(0.05);
    c->SetTopMargin(0.06);
    c->SetBottomMargin(0.12);

    TH1D* hd = static_cast<TH1D*>(h_data->Clone(Form("hd_draw_%s_%s",
                                                      ob.key.c_str(),
                                                      tag.c_str())));
    hd->SetDirectory(nullptr);
    hd->SetMarkerStyle(20);
    hd->SetMarkerColor(kBlack);
    hd->SetLineColor(kBlack);
    hd->SetMarkerSize(1.1);
    hd->GetXaxis()->SetRangeUser(kPtMin, kPtMax);
    hd->SetMinimum(0.0);
    hd->SetMaximum(1.6);
    hd->SetTitle("");
    hd->GetXaxis()->SetTitle("p_{T}^{jet} [GeV]");
    hd->GetYaxis()->SetTitle(ob.y_label.c_str());
    hd->GetXaxis()->CenterTitle();
    hd->GetYaxis()->CenterTitle();
    hd->Draw("E");

    // sys band from source quadrature (asymmetric).
    TGraphAsymmErrors* g_sys = new TGraphAsymmErrors(n_bins);
    for (int i = 0; i < n_bins; ++i) {
      const int ib = ibins[i];
      const double pT = h_data->GetBinCenter(ib);
      const double y_i = h_data->GetBinContent(ib);
      const double xw = h_data->GetBinWidth(ib) * 0.5;
      double up2 = 0.0, dn2 = 0.0;
      for (int k = 0; k < n_src; ++k) {
        const double u = h_up[k]->GetBinContent(ib);
        const double d = h_dn[k]->GetBinContent(ib);
        const double su = std::max({u, -d, 0.0});
        const double sd = std::max({-u, d, 0.0});
        up2 += su * su;
        dn2 += sd * sd;
      }
      g_sys->SetPoint(i, pT, y_i);
      g_sys->SetPointError(i, xw, xw,
                           std::sqrt(dn2) * y_i,
                           std::sqrt(up2) * y_i);
    }
    g_sys->SetFillColorAlpha(kGray + 1, 0.35);
    g_sys->SetLineColor(kGray + 1);
    g_sys->SetMarkerStyle(0);
    g_sys->Draw("E2 SAME");

    TLine* l1 = new TLine(kPtMin, 1.0, kPtMax, 1.0);
    l1->SetLineStyle(2);
    l1->SetLineColor(kGray + 1);
    l1->Draw();

    TF1* fp0 = new TF1(Form("fp0_%s_%s", ob.key.c_str(), tag.c_str()),
                       "[0]", kPtMin, kPtMax);
    fp0->SetParameter(0, f0.a);
    fp0->SetLineColor(kBlue + 1);
    fp0->SetLineWidth(2);
    fp0->Draw("SAME");

    TF1* fp1 = new TF1(Form("fp1_%s_%s", ob.key.c_str(), tag.c_str()),
                       "[0]+[1]*x", kPtMin, kPtMax);
    fp1->SetParameter(0, f1.a);
    fp1->SetParameter(1, f1.b);
    fp1->SetLineColor(kRed + 1);
    fp1->SetLineWidth(2);
    fp1->Draw("SAME");

    hd->Draw("E SAME");

    const double dchi2 = std::max(0.0, f0.chi2 - f1.chi2);
    const double nsig = std::sqrt(dchi2);

    TLegend* leg = new TLegend(0.46, 0.60, 0.94, 0.90);
    SetLegendStyle(leg);
    leg->SetTextSize(0.028);
    leg->AddEntry(hd, Form("%s  %s", ob.y_label.c_str(), ob.cent_label.c_str()), "PE");
    leg->AddEntry(g_sys, "total sys (source quadrature)", "F");
    leg->AddEntry(fp0,
                  Form("pol0: a = %.3f #pm %.3f, #chi^{2}/ndf = %.2f/%d",
                       f0.a, f0.sa, f0.chi2, f0.ndf),
                  "L");
    leg->AddEntry(fp1,
                  Form("pol1: a = %.3f, b = %.4f, #chi^{2}/ndf = %.2f/%d",
                       f1.a, f1.b, f1.chi2, f1.ndf),
                  "L");
    leg->AddEntry((TObject*)nullptr,
                  Form("#Delta#chi^{2} = %.2f  (%.2f #sigma)", dchi2, nsig),
                  "");
    leg->Draw();

    TLatex tx;
    tx.SetNDC();
    tx.SetTextFont(42);
    tx.SetTextSize(0.034);
    tx.DrawLatex(0.16, 0.90, "#bf{#it{sPHENIX}} Internal");
    tx.DrawLatex(0.16, 0.85, "O+O #sqrt{s_{NN}} = 200 GeV");
    tx.DrawLatex(0.16, 0.80, "anti-k_{t} #it{R}=0.4");
    tx.DrawLatex(0.16, 0.75, method_label.c_str());

    gSystem->mkdir("plots", true);
    c->SaveAs(Form("plots/c_fit_%s_%s.pdf",
                   ob.key.c_str(), tag.c_str()));
    delete c;
  }
}

void scan_all_pol01()
{
  const std::vector<Observable> obs = {
      {"raa_incl", "h_raa",       kRaaCorrFile, "R_{AA}", "0-100%"},
      {"raa_020",  "h_raa_cent0", kRaaCorrFile, "R_{AA}", "0-20%"},
      {"raa_2040", "h_raa_cent1", kRaaCorrFile, "R_{AA}", "20-40%"},
      {"raa_4060", "h_raa_cent2", kRaaCorrFile, "R_{AA}", "40-60%"},
      {"raa_6080", "h_raa_cent3", kRaaCorrFile, "R_{AA}", "60-80%"},
      {"rcp_020",          "h_rcp_0",         kRcpCorrFile, "R_{CP}", "0-20% / 60-80%"},
      {"rcp_2040",         "h_rcp_1",         kRcpCorrFile, "R_{CP}", "20-40% / 60-80%"},
      {"rcp_4060",         "h_rcp_2",         kRcpCorrFile, "R_{CP}", "40-60% / 60-80%"},
      {"rcp_lowcent_020",  "h_rcp_lowcent_0", kRcpCorrFile, "R_{CP}", "0-20% / lowcent"},
      {"rcp_lowcent_2040", "h_rcp_lowcent_1", kRcpCorrFile, "R_{CP}", "20-40% / lowcent"},
  };

  TFile* fd = TFile::Open(kFinalSpectra.c_str(), "READ");
  if (!fd || fd->IsZombie()) { std::cerr << "Cannot open " << kFinalSpectra << std::endl; return; }
  TFile* fs = TFile::Open(kSysFile.c_str(), "READ");
  if (!fs || fs->IsZombie()) { std::cerr << "Cannot open " << kSysFile << std::endl; return; }

  std::ofstream tbl("scan_all_pol01_results.txt");
  auto emit = [&](const std::string& s) {
    std::cout << s << std::endl;
    tbl << s << "\n";
  };

  emit("");
  emit("pol1-vs-pol0 significance (n_sigma = sqrt(Dchi2), 1-dof Wilks).  Higher = pol1 favored.");
  emit("");
  emit("                         NP                  |        1/2 Cov");
  emit("  Observable           Dchi2    n_sigma      |   Dchi2    n_sigma");
  emit("  --------------------------------------------------------------------");

  for (const auto& ob : obs) {
    TH1D* h_data = static_cast<TH1D*>(fd->Get(ob.data_hist.c_str()));
    if (!h_data) { emit(Form("  %-18s | MISSING DATA HIST %s", ob.key.c_str(), ob.data_hist.c_str())); continue; }
    h_data->SetDirectory(nullptr);

    std::vector<TH1D*> h_up, h_dn;
    bool ok = true;
    for (const auto& s : kSources) {
      TH1D* hu = static_cast<TH1D*>(
          fs->Get(Form("h_sys_%s_up_%s", s.c_str(), ob.key.c_str())));
      TH1D* hd = static_cast<TH1D*>(
          fs->Get(Form("h_sys_%s_down_%s", s.c_str(), ob.key.c_str())));
      if (!hu || !hd) { ok = false; break; }
      hu->SetDirectory(nullptr); hd->SetDirectory(nullptr);
      h_up.push_back(hu); h_dn.push_back(hd);
    }
    if (!ok) { emit(Form("  %-18s | MISSING SYS HISTS for %s", ob.key.c_str(), ob.key.c_str())); continue; }

    std::vector<int> ibins;
    std::vector<double> pt, y, stat;
    for (int ib = 1; ib <= h_data->GetNbinsX(); ++ib) {
      const double p = h_data->GetBinCenter(ib);
      const double e = h_data->GetBinError(ib);
      if (p < kPtMin || p > kPtMax) continue;
      if (e <= 0.0) continue;
      ibins.push_back(ib);
      pt.push_back(p);
      y.push_back(h_data->GetBinContent(ib));
      stat.push_back(e);
    }
    if (ibins.empty()) { emit(Form("  %-18s | NO BINS IN RANGE", ob.key.c_str())); continue; }

    double y_mean = 0.0;
    for (double v : y) y_mean += v;
    y_mean /= y.size();
    const double a_seed = y_mean;

    // NP
    FitOut np0 = np_fit(1, ibins, h_data, h_up, h_dn, a_seed);
    FitOut np1 = np_fit(2, ibins, h_data, h_up, h_dn, a_seed);
    const double np_d  = std::max(0.0, np0.chi2 - np1.chi2);
    const double np_sig = std::sqrt(np_d);

    // 1/2 Cov
    TFile* fc = TFile::Open(ob.corr_file.c_str(), "READ");
    if (!fc || fc->IsZombie()) { emit(Form("  %-18s | CANNOT OPEN %s", ob.key.c_str(), ob.corr_file.c_str())); continue; }
    TH2D* h_cov_pos = static_cast<TH2D*>(
        fc->Get(Form("h_cov_pos_%s", ob.key.c_str())));
    TH2D* h_cov_neg = static_cast<TH2D*>(
        fc->Get(Form("h_cov_neg_%s", ob.key.c_str())));
    if (!h_cov_pos || !h_cov_neg) { emit(Form("  %-18s | MISSING COV HISTS", ob.key.c_str())); fc->Close(); continue; }
    h_cov_pos->SetDirectory(nullptr); h_cov_neg->SetDirectory(nullptr);

    FitOut cv0 = cov_fit(1, pt, y, stat, ibins, h_cov_pos, h_cov_neg, a_seed);
    FitOut cv1 = cov_fit(2, pt, y, stat, ibins, h_cov_pos, h_cov_neg, a_seed);
    const double cv_d  = std::max(0.0, cv0.chi2 - cv1.chi2);
    const double cv_sig = std::sqrt(cv_d);
    fc->Close();

    const char* np_flag = (np_sig >= 3.0) ? "  ***"
                                          : (np_sig >= 2.0) ? "  **"
                                          : (np_sig >= 1.0) ? "  *" : "";
    const char* cv_flag = (cv_sig >= 3.0) ? "  ***"
                                          : (cv_sig >= 2.0) ? "  **"
                                          : (cv_sig >= 1.0) ? "  *" : "";
    emit(Form("  %-20s   %5.2f    %4.2f%-5s    |   %5.2f    %4.2f%-5s",
              ob.key.c_str(),
              np_d, np_sig, np_flag,
              cv_d, cv_sig, cv_flag));

    draw_fit(ob, h_data, ibins, h_up, h_dn, np0, np1,
             "NP profile likelihood", "np");
    draw_fit(ob, h_data, ibins, h_up, h_dn, cv0, cv1,
             "#frac{1}{2}(Cov^{+}+Cov^{#minus}) (D'Agostini)", "covmat");
  }

  emit("  --------------------------------------------------------------------");
  emit("  Flags:  *  >=1 sigma     **  >=2 sigma     ***  >=3 sigma");
  emit("  6 bins in 19 < pT < 60 GeV.  Dchi2 = chi2_pol0 - chi2_pol1 (1-dof).");

  fd->Close();
  fs->Close();
  std::cout << "\nWrote scan_all_pol01_results.txt" << std::endl;
}
