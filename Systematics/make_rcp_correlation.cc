// make_rcp_correlation.cc
//
// Builds bin-by-bin covariance (Cov+, Cov-) and Pearson correlation
// (rho+, rho-) matrices for each RCP observable, summed across the
// per-source systematics already written under Systematics/<FAMILY>/.
//
// Per source s, per bin i:
//   d+_s(i) = max( up_s(i), down_s(i), 0 )
//   d-_s(i) = min( up_s(i), down_s(i), 0 )
//
// Cov+(i,j) = sum_s d+_s(i) * d+_s(j)
// Cov-(i,j) = sum_s d-_s(i) * d-_s(j)
// rho(i,j)  = Cov(i,j) / sqrt(Cov(i,i) * Cov(j,j))
//
// Reads:
//   Systematics/<FAMILY>/<family>_systematics_dijet0_ptrecoweight0.root
// Writes:
//   Systematics/rcp_correlation_dijet0_ptrecoweight0.root
//   Systematics/plots/dijet0/correlation/c_{cov,corr}_{pos,neg}_<obs>.pdf

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TKey.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TSystem.h"

#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"

namespace
{
  struct SysSource {
    std::string name;
    std::string file;
  };

  struct Observable {
    std::string key;
    std::string label;
  };

  std::string get_rcp_histname(const std::string& src,
                               const std::string& obs,
                               const std::string& var)
  {
    if (obs.substr(0, 12) == "rcp_lowcent_") {
      return Form("h_unc_rcp_lowcent_%s_%s_%s",
                  src.c_str(), var.c_str(), obs.substr(12).c_str());
    }
    return Form("h_unc_rcp_%s_%s_%s",
                src.c_str(), var.c_str(), obs.substr(4).c_str());
  }

  void draw_matrix(TH2D* h,
                   const std::string& obs_label,
                   const std::string& z_label,
                   const std::string& plot_dir,
                   double zmin, double zmax)
  {
    gStyle->SetOptStat(0);
    gStyle->SetPalette(kBird);

    TCanvas* c = new TCanvas(Form("c_%s", h->GetName()),
                             h->GetName(), 750, 650);
    c->SetLeftMargin(0.13);
    c->SetRightMargin(0.17);
    c->SetTopMargin(0.07);
    c->SetBottomMargin(0.12);

    h->SetTitle("");
    h->GetXaxis()->SetTitle("p_{T}^{jet} bin i [GeV]");
    h->GetYaxis()->SetTitle("p_{T}^{jet} bin j [GeV]");
    h->GetZaxis()->SetTitle(z_label.c_str());
    h->GetXaxis()->CenterTitle();
    h->GetYaxis()->CenterTitle();
    h->GetXaxis()->SetRangeUser(19, 60);
    h->GetYaxis()->SetRangeUser(19, 60);
    if (zmin != zmax) {
      h->SetMinimum(zmin);
      h->SetMaximum(zmax);
    }
    h->Draw("COLZ");

    TLatex tx;
    tx.SetNDC();
    tx.SetTextFont(42);
    tx.SetTextSize(0.034);
    tx.DrawLatex(0.14, 0.95, "#bf{#it{sPHENIX}} Internal");
    tx.SetTextAlign(31);
    tx.DrawLatex(0.83, 0.95, obs_label.c_str());

    c->SaveAs(Form("%s/c_%s.pdf", plot_dir.c_str(), h->GetName()));
    delete c;
  }

  void process_observable(const Observable& obs,
                          const std::vector<SysSource>& sources,
                          const std::vector<TFile*>& f_src,
                          TFile* fout,
                          const std::string& plot_dir)
  {
    const size_t S = sources.size();
    std::vector<TH1D*> h_up(S, nullptr);
    std::vector<TH1D*> h_dn(S, nullptr);
    TH1D* href = nullptr;

    for (size_t is = 0; is < S; ++is) {
      h_up[is] = static_cast<TH1D*>(
          f_src[is]->Get(get_rcp_histname(sources[is].name, obs.key, "up").c_str()));
      h_dn[is] = static_cast<TH1D*>(
          f_src[is]->Get(get_rcp_histname(sources[is].name, obs.key, "down").c_str()));
      if (!h_up[is] || !h_dn[is]) {
        std::cerr << "make_rcp_correlation: missing " << sources[is].name
                  << " for " << obs.key << std::endl;
        return;
      }
      if (!href) href = h_up[is];
    }

    const int nb = href->GetNbinsX();
    std::vector<double> edges(nb + 1);
    for (int i = 0; i <= nb; ++i) edges[i] = href->GetXaxis()->GetBinLowEdge(i + 1);

    TH2D* cov_p = new TH2D(Form("h_cov_pos_%s", obs.key.c_str()), obs.label.c_str(),
                           nb, edges.data(), nb, edges.data());
    TH2D* cov_n = new TH2D(Form("h_cov_neg_%s", obs.key.c_str()), obs.label.c_str(),
                           nb, edges.data(), nb, edges.data());
    TH2D* rho_p = new TH2D(Form("h_corr_pos_%s", obs.key.c_str()), obs.label.c_str(),
                           nb, edges.data(), nb, edges.data());
    TH2D* rho_n = new TH2D(Form("h_corr_neg_%s", obs.key.c_str()), obs.label.c_str(),
                           nb, edges.data(), nb, edges.data());

    std::vector<std::vector<double>> dp(S, std::vector<double>(nb, 0.0));
    std::vector<std::vector<double>> dn(S, std::vector<double>(nb, 0.0));
    for (size_t is = 0; is < S; ++is) {
      for (int ib = 1; ib <= nb; ++ib) {
        const double u = h_up[is]->GetBinContent(ib);
        const double d = h_dn[is]->GetBinContent(ib);
        dp[is][ib - 1] = std::max({u, d, 0.0});
        dn[is][ib - 1] = std::min({u, d, 0.0});
      }
    }

    for (int i = 1; i <= nb; ++i) {
      for (int j = 1; j <= nb; ++j) {
        double sp = 0.0, sn = 0.0;
        for (size_t is = 0; is < S; ++is) {
          sp += dp[is][i - 1] * dp[is][j - 1];
          sn += dn[is][i - 1] * dn[is][j - 1];
        }
        cov_p->SetBinContent(i, j, sp);
        cov_n->SetBinContent(i, j, sn);
      }
    }

    for (int i = 1; i <= nb; ++i) {
      const double dp_ii = cov_p->GetBinContent(i, i);
      const double dn_ii = cov_n->GetBinContent(i, i);
      for (int j = 1; j <= nb; ++j) {
        const double dp_jj = cov_p->GetBinContent(j, j);
        const double dn_jj = cov_n->GetBinContent(j, j);
        const double rp = (dp_ii > 0.0 && dp_jj > 0.0)
            ? cov_p->GetBinContent(i, j) / std::sqrt(dp_ii * dp_jj) : 0.0;
        const double rn = (dn_ii > 0.0 && dn_jj > 0.0)
            ? cov_n->GetBinContent(i, j) / std::sqrt(dn_ii * dn_jj) : 0.0;
        rho_p->SetBinContent(i, j, rp);
        rho_n->SetBinContent(i, j, rn);
      }
    }

    fout->cd();
    cov_p->Write();
    cov_n->Write();
    rho_p->Write();
    rho_n->Write();

    draw_matrix(cov_p, obs.label, "Cov^{+}", plot_dir, 0, 0);
    draw_matrix(cov_n, obs.label, "Cov^{#minus}", plot_dir, 0, 0);
    draw_matrix(rho_p, obs.label, "#rho^{+}", plot_dir, 0, 1);
    draw_matrix(rho_n, obs.label, "#rho^{#minus}", plot_dir, 0, 1);
  }
}

void make_rcp_correlation(bool applyDijetCut = false)
{
  gStyle->SetOptStat(0);

  const int dijet_num = applyDijetCut ? 1 : 0;
  const std::string plot_dir = Form("plots/dijet%d/correlation", dijet_num);
  gSystem->mkdir(plot_dir.c_str(), true);

  std::vector<SysSource> sources = {
    {"jes",    Form("JES/jes_systematics_dijet%d_ptrecoweight0.root", dijet_num)},
    {"jer",    Form("JER/jer_systematics_dijet%d_ptrecoweight0.root", dijet_num)},
    {"unfold", Form("Unfolding/unfolding_systematics_dijet%d_ptrecoweight0.root", dijet_num)},
    {"prior",  Form("Prior/prior_systematics_dijet%d_ptrecoweight0.root", dijet_num)},
    {"mbdeff", Form("MBDEff/mbdeff_systematics_dijet%d_ptrecoweight0.root", dijet_num)},
  };
  if (!applyDijetCut) {
    sources.push_back({"background",
        Form("Background/background_systematics_dijet%d_ptrecoweight0.root", dijet_num)});
  }

  std::vector<TFile*> f_src;
  for (const auto& src : sources) {
    TFile* f = TFile::Open(src.file.c_str(), "READ");
    if (!f || f->IsZombie()) {
      std::cerr << "make_rcp_correlation: cannot open " << src.file << std::endl;
      return;
    }
    f_src.push_back(f);
  }

  const std::string fout_name = Form("rcp_correlation_dijet%d_ptrecoweight0.root", dijet_num);
  TFile* fout = TFile::Open(fout_name.c_str(), "RECREATE");
  if (!fout || fout->IsZombie()) {
    std::cerr << "make_rcp_correlation: cannot create " << fout_name << std::endl;
    return;
  }

  const std::vector<Observable> observables = {
    {"rcp_020",          "R_{CP}  0-20% / 60-80%"},
    {"rcp_2040",         "R_{CP} 20-40% / 60-80%"},
    {"rcp_4060",         "R_{CP} 40-60% / 60-80%"},
    {"rcp_lowcent_020",  "R_{CP}  0-20% / 40-60%"},
    {"rcp_lowcent_2040", "R_{CP} 20-40% / 40-60%"},
  };

  for (const auto& obs : observables) {
    process_observable(obs, sources, f_src, fout, plot_dir);
  }

  fout->Close();
  for (auto* f : f_src) f->Close();

  std::cout << "Done -> " << fout_name
            << " + " << plot_dir << "/c_*.pdf" << std::endl;
}
