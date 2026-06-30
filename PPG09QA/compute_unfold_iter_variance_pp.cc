#include <algorithm>
#include <cmath>
#include <cstring>
#include <iostream>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TFile.h"
#include "TGraph.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TLegend.h"
#include "TPad.h"
#include "TStyle.h"
#include "TSystem.h"

#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "/sphenix/user/jpark4/Utility/commonUtility.h"

#include "../Headers/basicplotutils.h"
#include "unfold_iter_check_utils_pp.h"
#include "unfolding_workflow_pp.h"

namespace
{
  using namespace IterCheckUtils;

  void draw_label_pp(const double x = 0.20)
  {
    drawText("#bf{#it{sPHENIX}} Internal",              x, 0.86, 1, 22);
    drawText("p+p #sqrt{#it{s}} = 200 GeV",            x, 0.80, 1, 20);
    drawText("Nominal iteration uncertainty",           x, 0.73, 1, 17);
    drawText("|#eta^{jet}| < 0.7",                     x, 0.66, 1, 17);
  }

  void style_frame_axes(TH1* h, const char* ytitle)
  {
    h->SetTitle("");
    h->GetXaxis()->SetTitle("Iteration N");
    h->GetYaxis()->SetTitle(ytitle);
    h->GetXaxis()->CenterTitle(); h->GetYaxis()->CenterTitle();
    h->GetXaxis()->SetTitleSize(0.048); h->GetYaxis()->SetTitleSize(0.044);
    h->GetXaxis()->SetLabelSize(0.040); h->GetYaxis()->SetLabelSize(0.040);
    h->GetYaxis()->SetTitleOffset(1.75);
  }

  void style_graph(TGraph* g, const int color, const int marker)
  {
    g->SetLineColor(color); g->SetMarkerColor(color);
    g->SetMarkerStyle(marker); g->SetLineWidth(2); g->SetMarkerSize(1.2);
  }

  void draw_two_graphs(TGraph* g1, TGraph* g2, const char* outname,
                       const char* ytitle, const char* leg1, const char* leg2,
                       const double ymin = 0.0)
  {
    const bool long_y = std::strlen(ytitle) > 28;
    const double lm = long_y ? 0.19 : 0.16;
    const double lx = long_y ? 0.24 : 0.20;
    TCanvas* c = new TCanvas(Form("c_%s", g1->GetName()), "", 750, 650);
    c->SetTopMargin(0.08); c->SetBottomMargin(0.13);
    c->SetLeftMargin(lm);  c->SetRightMargin(0.05);
    c->SetTicks(1, 1);
    double ymax = 0.0;
    for (int i = 0; i < g1->GetN(); ++i) {
      double x = 0.0, y1 = 0.0, y2 = 0.0;
      g1->GetPoint(i, x, y1); g2->GetPoint(i, x, y2);
      ymax = std::max(ymax, std::max(y1, y2));
    }
    TH1D* frame = new TH1D(Form("hframe_%s", g1->GetName()), "", 100, 0.5, g1->GetN() + 0.5);
    style_frame_axes(frame, ytitle);
    frame->GetYaxis()->SetRangeUser(ymin, std::max(1e-12, ymax * 1.35));
    frame->Draw();
    g1->Draw("PL SAME"); g2->Draw("PL SAME");
    TLegend* leg = new TLegend(0.56, 0.18, 0.86, 0.32);
    SetLegendStyle(leg); leg->SetTextSize(0.035);
    leg->AddEntry(g1, leg1, "lp"); leg->AddEntry(g2, leg2, "lp");
    leg->Draw();
    draw_label_pp(lx);
    c->SaveAs(outname);
    delete c;
  }

  void draw_one_graph(TGraph* g, const char* outname,
                      const char* ytitle, const int color, const int marker,
                      const double ymin = 0.0)
  {
    const bool long_y = std::strlen(ytitle) > 28;
    const double lm = long_y ? 0.19 : 0.16;
    const double lx = long_y ? 0.24 : 0.20;
    TCanvas* c = new TCanvas(Form("c_%s", g->GetName()), "", 750, 650);
    c->SetTopMargin(0.08); c->SetBottomMargin(0.13);
    c->SetLeftMargin(lm);  c->SetRightMargin(0.05);
    c->SetTicks(1, 1);
    style_graph(g, color, marker);
    double ymax = 0.0;
    for (int i = 0; i < g->GetN(); ++i) {
      double x = 0.0, y = 0.0; g->GetPoint(i, x, y);
      ymax = std::max(ymax, y);
    }
    TH1D* frame = new TH1D(Form("hframe_%s", g->GetName()), "", 100, 0.5, g->GetN() + 0.5);
    style_frame_axes(frame, ytitle);
    frame->GetYaxis()->SetRangeUser(ymin, std::max(1e-12, ymax * 1.35));
    frame->Draw();
    g->Draw("PL SAME");
    draw_label_pp(lx);
    c->SaveAs(outname);
    delete c;
  }

  void fractional_uncertainty_summary(const TMatrixD& cov, TH1D* h, double& avg, double& maxv)
  {
    avg = 0.0; maxv = 0.0; int nused = 0;
    const int nbins = std::min(h->GetNbinsX(), cov.GetNrows());
    for (int ib = 1; ib <= nbins; ++ib) {
      const double val = std::abs(h->GetBinContent(ib));
      if (val <= 0.0) continue;
      const double frac = std::sqrt(std::max(0.0, cov(ib - 1, ib - 1))) / val;
      avg += frac; maxv = std::max(maxv, frac); ++nused;
    }
    if (nused > 0) avg /= static_cast<double>(nused);
  }

  double fractional_covariance_scalar(const TMatrixD& cov, TH1D* h)
  {
    double sum_u = 0.0;
    const int nbins = std::min(h->GetNbinsX(), cov.GetNrows());
    for (int ib = 1; ib <= nbins; ++ib) sum_u += h->GetBinContent(ib);
    return (sum_u > 0.0) ? covariance_sum_scalar(cov) / sum_u : 0.0;
  }
} // namespace

void compute_unfold_iter_variance_pp(const bool apply_reco_pt_reweight = true)
{
  using namespace IterCheckUtils;
  constexpr int kDataCovToys = 1000;

  gStyle->SetOptStat(0);
  const std::string output_dir = UnfoldingWorkflowPP::option_dir("plots_unfolding_itervariance", apply_reco_pt_reweight);
  gSystem->mkdir(output_dir.c_str(), true);

  TFile* fnom  = TFile::Open(UnfoldingWorkflowPP::option_root("unfolding_output",      apply_reco_pt_reweight).c_str(), "READ");
  TFile* fdata = TFile::Open(UnfoldingWorkflowPP::inputdata_file(), "READ");
  TFile* ftoy  = TFile::Open(UnfoldingWorkflowPP::option_root("unfold_response_toys",  apply_reco_pt_reweight).c_str(), "READ");
  if (!fnom || fnom->IsZombie() || !fdata || fdata->IsZombie() || !ftoy || ftoy->IsZombie()) {
    std::cerr << "Failed to open inputs for iteration variance computation" << std::endl;
    return;
  }

  TFile* fout = TFile::Open(UnfoldingWorkflowPP::option_root("unfold_iter_variance", apply_reco_pt_reweight).c_str(), "RECREATE");
  if (!fout || fout->IsZombie()) {
    std::cerr << "Failed to create unfold_iter_variance file" << std::endl;
    ftoy->Close(); fdata->Close(); fnom->Close();
    return;
  }

  // pp: only isel == 0 ("all")
  for (int isel = 0; isel < kSelections; ++isel) {
    const std::string slabel = selection_label(isel);

    TH1D* h_data_input   = load_histmaker_data(fdata, isel, Form("h_data_reco_%s_varinput", slabel.c_str()));
    RooUnfoldResponse* response  = static_cast<RooUnfoldResponse*>(fnom->Get("response_nominal"));
    TH1D* h_purity       = static_cast<TH1D*>(fnom->Get("h_purity_nominal"));
    TH1D* h_efficiency   = static_cast<TH1D*>(fnom->Get("h_efficiency_nominal"));

    if (!h_data_input || !response || !h_purity || !h_efficiency) {
      std::cerr << "Missing variance inputs for " << slabel << std::endl;
      continue;
    }

    std::vector<TMatrixD> v_data, v_resp, v_tot;
    v_data.reserve(kIterations); v_resp.reserve(kIterations); v_tot.reserve(kIterations);

    TH1D* h_unc_data_diag      = new TH1D(Form("h_unc_data_diag_%s", slabel.c_str()),      ";Iteration N;#sqrt{#Sigma diag(V_{data})}", kIterations, 0.5, kIterations + 0.5);
    TH1D* h_unc_resp_diag      = new TH1D(Form("h_unc_resp_diag_%s", slabel.c_str()),      ";Iteration N;#sqrt{#Sigma diag(V_{resp})}", kIterations, 0.5, kIterations + 0.5);
    TH1D* h_unc_tot_diag       = new TH1D(Form("h_unc_tot_diag_%s",  slabel.c_str()),      ";Iteration N;#sqrt{#Sigma diag(V_{tot})}",  kIterations, 0.5, kIterations + 0.5);
    TH1D* h_unc_tot_cov        = new TH1D(Form("h_unc_tot_cov_%s",   slabel.c_str()),      ";Iteration N;#sqrt{#Sigma_{ij}V_{tot,ij}}", kIterations, 0.5, kIterations + 0.5);
    TH1D* h_unc_tot_cov_growth = new TH1D(Form("h_unc_tot_cov_growth_%s", slabel.c_str()), ";Iteration N;variance_{cov}(N+1)/variance_{cov}(N)", kIterations - 1, 0.5, kIterations - 0.5);
    TH1D* h_rel_data_avg       = new TH1D(Form("h_rel_data_avg_%s",  slabel.c_str()),      ";Iteration N;<#sigma_{data,i}/U_{i}>",      kIterations, 0.5, kIterations + 0.5);
    TH1D* h_rel_resp_avg       = new TH1D(Form("h_rel_resp_avg_%s",  slabel.c_str()),      ";Iteration N;<#sigma_{resp,i}/U_{i}>",      kIterations, 0.5, kIterations + 0.5);
    TH1D* h_rel_tot_avg        = new TH1D(Form("h_rel_tot_avg_%s",   slabel.c_str()),      ";Iteration N;<#sigma_{tot,i}/U_{i}>",       kIterations, 0.5, kIterations + 0.5);
    TH1D* h_rel_tot_cov        = new TH1D(Form("h_rel_tot_cov_%s",   slabel.c_str()),      ";Iteration N;#sqrt{#Sigma_{ij}V_{tot,ij}}/#Sigma_{i}U_{i}", kIterations, 0.5, kIterations + 0.5);
    TH1D* h_rel_tot_avg_vs1    = new TH1D(Form("h_rel_tot_avg_vs_iter1_%s", slabel.c_str()), ";Iteration N;relative avg(N)/relative avg(1)", kIterations, 0.5, kIterations + 0.5);
    TH1D* h_rel_tot_cov_vs1    = new TH1D(Form("h_rel_tot_cov_vs_iter1_%s", slabel.c_str()), ";Iteration N;relative cov(N)/relative cov(1)", kIterations, 0.5, kIterations + 0.5);
    TH1D* h_rel_tot_avg_growth = new TH1D(Form("h_rel_tot_avg_growth_%s", slabel.c_str()), ";Iteration N;relative avg(N+1)/relative avg(N)", kIterations - 1, 0.5, kIterations - 0.5);
    TH1D* h_rel_tot_cov_growth = new TH1D(Form("h_rel_tot_cov_growth_%s", slabel.c_str()), ";Iteration N;relative cov(N+1)/relative cov(N)", kIterations - 1, 0.5, kIterations - 0.5);

    h_unc_data_diag->SetDirectory(nullptr);  h_unc_resp_diag->SetDirectory(nullptr);
    h_unc_tot_diag->SetDirectory(nullptr);   h_unc_tot_cov->SetDirectory(nullptr);
    h_unc_tot_cov_growth->SetDirectory(nullptr);
    h_rel_data_avg->SetDirectory(nullptr);   h_rel_resp_avg->SetDirectory(nullptr);
    h_rel_tot_avg->SetDirectory(nullptr);    h_rel_tot_cov->SetDirectory(nullptr);
    h_rel_tot_avg_vs1->SetDirectory(nullptr); h_rel_tot_cov_vs1->SetDirectory(nullptr);
    h_rel_tot_avg_growth->SetDirectory(nullptr); h_rel_tot_cov_growth->SetDirectory(nullptr);

    for (int iter = 1; iter <= kIterations; ++iter) {
      UnfoldResult result = run_full_chain(response, h_data_input, h_purity, h_efficiency, iter,
                                           Form("%s_nominal_iter%d_variance", slabel.c_str(), iter));
      TMatrixD cov_data = data_covariance_from_toys(response, h_data_input, h_purity, h_efficiency, iter, kDataCovToys);

      TMatrixD* cov_resp_ptr = static_cast<TMatrixD*>(ftoy->Get(Form("m_toy_cov_%s_iter%d", slabel.c_str(), iter)));
      if (!cov_resp_ptr) {
        std::cerr << "Missing toy covariance for " << slabel << " iter " << iter << std::endl;
        delete result.raw; delete result.puritycorr; delete result.stage; delete result.final;
        continue;
      }

      TMatrixD cov_resp(*cov_resp_ptr);
      TMatrixD cov_tot(cov_data);
      cov_tot += cov_resp;

      v_data.push_back(cov_data);
      v_resp.push_back(cov_resp);
      v_tot.push_back(cov_tot);

      h_unc_data_diag->SetBinContent(iter, covariance_diagonal_scalar(cov_data));
      h_unc_resp_diag->SetBinContent(iter, covariance_diagonal_scalar(cov_resp));
      h_unc_tot_diag->SetBinContent(iter,  covariance_diagonal_scalar(cov_tot));
      h_unc_tot_cov->SetBinContent(iter,   covariance_sum_scalar(cov_tot));

      double rel_avg = 0.0, rel_max = 0.0;
      fractional_uncertainty_summary(cov_data, result.final, rel_avg, rel_max);
      h_rel_data_avg->SetBinContent(iter, rel_avg);
      fractional_uncertainty_summary(cov_resp, result.final, rel_avg, rel_max);
      h_rel_resp_avg->SetBinContent(iter, rel_avg);
      fractional_uncertainty_summary(cov_tot, result.final, rel_avg, rel_max);
      h_rel_tot_avg->SetBinContent(iter, rel_avg);
      h_rel_tot_cov->SetBinContent(iter, fractional_covariance_scalar(cov_tot, result.final));

      TH1D* h_cd = make_cov_diag_hist(cov_data, Form("h_covdiag_data_%s_iter%d", slabel.c_str(), iter));
      TH1D* h_cr = make_cov_diag_hist(cov_resp, Form("h_covdiag_resp_%s_iter%d", slabel.c_str(), iter));
      TH1D* h_ct = make_cov_diag_hist(cov_tot,  Form("h_covdiag_tot_%s_iter%d",  slabel.c_str(), iter));
      TH2D* h_c2 = make_cov_hist2d(cov_tot,     Form("h_cov_tot_%s_iter%d",      slabel.c_str(), iter));

      fout->cd();
      result.final->Write(Form("h_data_unfold_final_%s_variance_iter%d", slabel.c_str(), iter));
      h_cd->Write(); h_cr->Write(); h_ct->Write(); h_c2->Write();
      cov_tot.Write(Form("m_cov_tot_%s_iter%d", slabel.c_str(), iter));

      delete result.raw; delete result.puritycorr; delete result.stage;
      delete h_cd; delete h_cr; delete h_ct; delete h_c2;
    }

    // vs-iter1 and growth
    fout->cd();
    h_unc_data_diag->Write(); h_unc_resp_diag->Write();
    h_unc_tot_diag->Write();  h_unc_tot_cov->Write();
    h_rel_data_avg->Write();  h_rel_resp_avg->Write();
    h_rel_tot_avg->Write();   h_rel_tot_cov->Write();

    const double rel_avg_iter1 = h_rel_tot_avg->GetBinContent(1);
    const double rel_cov_iter1 = h_rel_tot_cov->GetBinContent(1);
    for (int iter = 1; iter <= kIterations; ++iter) {
      const double ra = h_rel_tot_avg->GetBinContent(iter);
      const double rc = h_rel_tot_cov->GetBinContent(iter);
      h_rel_tot_avg_vs1->SetBinContent(iter, (rel_avg_iter1 > 0.0) ? ra / rel_avg_iter1 : 0.0);
      h_rel_tot_cov_vs1->SetBinContent(iter, (rel_cov_iter1 > 0.0) ? rc / rel_cov_iter1 : 0.0);
    }
    h_rel_tot_avg_vs1->Write(); h_rel_tot_cov_vs1->Write();

    for (int iter = 1; iter < kIterations; ++iter) {
      const double cur  = h_unc_tot_cov->GetBinContent(iter);
      const double next = h_unc_tot_cov->GetBinContent(iter + 1);
      h_unc_tot_cov_growth->SetBinContent(iter, (cur > 0.0) ? next / cur : 0.0);

      const double ac = h_rel_tot_avg->GetBinContent(iter);
      const double an = h_rel_tot_avg->GetBinContent(iter + 1);
      h_rel_tot_avg_growth->SetBinContent(iter, (ac > 0.0) ? an / ac : 0.0);

      const double cc = h_rel_tot_cov->GetBinContent(iter);
      const double cn = h_rel_tot_cov->GetBinContent(iter + 1);
      h_rel_tot_cov_growth->SetBinContent(iter, (cc > 0.0) ? cn / cc : 0.0);
    }
    h_unc_tot_cov_growth->Write();
    h_rel_tot_avg_growth->Write(); h_rel_tot_cov_growth->Write();

    // Build graphs for plots
    TGraph* g_diag   = new TGraph(kIterations);  g_diag->SetName(Form("g_unc_diag_%s",   slabel.c_str()));
    TGraph* g_cov    = new TGraph(kIterations);  g_cov->SetName(Form("g_unc_cov_%s",     slabel.c_str()));
    TGraph* g_cov_gr = new TGraph(kIterations - 1); g_cov_gr->SetName(Form("g_unc_cov_growth_%s", slabel.c_str()));
    style_graph(g_diag,   kBlue + 1, 20); style_graph(g_cov, kRed + 1, 24);
    style_graph(g_cov_gr, kBlue + 1, 20);

    TGraph* g_data_diag = new TGraph(kIterations); g_data_diag->SetName(Form("g_unc_data_diag_%s", slabel.c_str()));
    TGraph* g_data_cov  = new TGraph(kIterations); g_data_cov->SetName(Form("g_unc_data_cov_%s",  slabel.c_str()));
    TGraph* g_resp_diag = new TGraph(kIterations); g_resp_diag->SetName(Form("g_unc_resp_diag_%s", slabel.c_str()));
    TGraph* g_resp_cov  = new TGraph(kIterations); g_resp_cov->SetName(Form("g_unc_resp_cov_%s",  slabel.c_str()));
    TGraph* g_tot_diag  = new TGraph(kIterations); g_tot_diag->SetName(Form("g_unc_tot_diag_only_%s", slabel.c_str()));
    TGraph* g_tot_cov   = new TGraph(kIterations); g_tot_cov->SetName(Form("g_unc_tot_cov_only_%s",   slabel.c_str()));
    TGraph* g_rel_d     = new TGraph(kIterations); g_rel_d->SetName(Form("g_rel_data_avg_%s",  slabel.c_str()));
    TGraph* g_rel_r     = new TGraph(kIterations); g_rel_r->SetName(Form("g_rel_resp_avg_%s",  slabel.c_str()));
    TGraph* g_rel_t_avg = new TGraph(kIterations); g_rel_t_avg->SetName(Form("g_rel_tot_avg_%s", slabel.c_str()));
    TGraph* g_rel_t_cov = new TGraph(kIterations); g_rel_t_cov->SetName(Form("g_rel_tot_cov_%s", slabel.c_str()));
    TGraph* g_rel_t_avg_vs1 = new TGraph(kIterations); g_rel_t_avg_vs1->SetName(Form("g_rel_tot_avg_vs_iter1_%s", slabel.c_str()));
    TGraph* g_rel_t_cov_vs1 = new TGraph(kIterations); g_rel_t_cov_vs1->SetName(Form("g_rel_tot_cov_vs_iter1_%s", slabel.c_str()));
    TGraph* g_rel_t_avg_gr  = new TGraph(kIterations - 1); g_rel_t_avg_gr->SetName(Form("g_rel_tot_avg_growth_%s", slabel.c_str()));
    TGraph* g_rel_t_cov_gr  = new TGraph(kIterations - 1); g_rel_t_cov_gr->SetName(Form("g_rel_tot_cov_growth_%s", slabel.c_str()));

    style_graph(g_data_diag, kBlue + 1, 20); style_graph(g_data_cov, kRed + 1, 24);
    style_graph(g_resp_diag, kBlue + 1, 20); style_graph(g_resp_cov, kRed + 1, 24);
    style_graph(g_tot_diag,  kBlue + 1, 20); style_graph(g_tot_cov,  kRed + 1, 24);
    style_graph(g_rel_d,     kBlue + 1, 20); style_graph(g_rel_r,    kBlue + 1, 20);
    style_graph(g_rel_t_avg, kBlue + 1, 20); style_graph(g_rel_t_cov, kGreen + 2, 25);
    style_graph(g_rel_t_avg_vs1, kBlue + 1, 20); style_graph(g_rel_t_cov_vs1, kGreen + 2, 25);
    style_graph(g_rel_t_avg_gr, kBlue + 1, 20);  style_graph(g_rel_t_cov_gr, kGreen + 2, 25);

    for (int iter = 1; iter <= kIterations; ++iter) {
      g_diag->SetPoint(iter - 1, iter, h_unc_tot_diag->GetBinContent(iter));
      g_cov->SetPoint(iter - 1,  iter, h_unc_tot_cov->GetBinContent(iter));
      g_data_diag->SetPoint(iter - 1, iter, covariance_diagonal_scalar(v_data[iter - 1]));
      g_data_cov->SetPoint(iter - 1,  iter, covariance_sum_scalar(v_data[iter - 1]));
      g_resp_diag->SetPoint(iter - 1, iter, covariance_diagonal_scalar(v_resp[iter - 1]));
      g_resp_cov->SetPoint(iter - 1,  iter, covariance_sum_scalar(v_resp[iter - 1]));
      g_tot_diag->SetPoint(iter - 1,  iter, h_unc_tot_diag->GetBinContent(iter));
      g_tot_cov->SetPoint(iter - 1,   iter, h_unc_tot_cov->GetBinContent(iter));
      g_rel_d->SetPoint(iter - 1,     iter, h_rel_data_avg->GetBinContent(iter));
      g_rel_r->SetPoint(iter - 1,     iter, h_rel_resp_avg->GetBinContent(iter));
      g_rel_t_avg->SetPoint(iter - 1, iter, h_rel_tot_avg->GetBinContent(iter));
      g_rel_t_cov->SetPoint(iter - 1, iter, h_rel_tot_cov->GetBinContent(iter));
      g_rel_t_avg_vs1->SetPoint(iter - 1, iter, h_rel_tot_avg_vs1->GetBinContent(iter));
      g_rel_t_cov_vs1->SetPoint(iter - 1, iter, h_rel_tot_cov_vs1->GetBinContent(iter));
    }
    for (int iter = 1; iter < kIterations; ++iter) {
      g_cov_gr->SetPoint(iter - 1,      iter, h_unc_tot_cov_growth->GetBinContent(iter));
      g_rel_t_avg_gr->SetPoint(iter - 1, iter, h_rel_tot_avg_growth->GetBinContent(iter));
      g_rel_t_cov_gr->SetPoint(iter - 1, iter, h_rel_tot_cov_growth->GetBinContent(iter));
    }

    draw_two_graphs(g_diag, g_cov,
        Form("%s/c_uncertainty_total_compare_%s.pdf", output_dir.c_str(), slabel.c_str()),
        "Iteration uncertainty scalar", "Diagonal sum", "Covariance sum");
    draw_two_graphs(g_data_diag, g_data_cov,
        Form("%s/c_uncertainty_data_compare_%s.pdf", output_dir.c_str(), slabel.c_str()),
        "2-1) data uncertainty scalar", "Diagonal sum", "Covariance sum");
    draw_two_graphs(g_resp_diag, g_resp_cov,
        Form("%s/c_uncertainty_response_compare_%s.pdf", output_dir.c_str(), slabel.c_str()),
        "2-2) response uncertainty scalar", "Diagonal sum", "Covariance sum");

    draw_one_graph(g_data_diag, Form("%s/c_uncertainty_data_diag_%s.pdf",     output_dir.c_str(), slabel.c_str()), "2-1) data uncertainty scalar",      kBlue + 1, 20);
    draw_one_graph(g_data_cov,  Form("%s/c_uncertainty_data_cov_%s.pdf",      output_dir.c_str(), slabel.c_str()), "2-1) data uncertainty scalar",      kRed + 1, 24);
    draw_one_graph(g_resp_diag, Form("%s/c_uncertainty_response_diag_%s.pdf", output_dir.c_str(), slabel.c_str()), "2-2) response uncertainty scalar",  kBlue + 1, 20);
    draw_one_graph(g_resp_cov,  Form("%s/c_uncertainty_response_cov_%s.pdf",  output_dir.c_str(), slabel.c_str()), "2-2) response uncertainty scalar",  kRed + 1, 24);
    draw_one_graph(g_tot_diag,  Form("%s/c_uncertainty_total_diag_%s.pdf",    output_dir.c_str(), slabel.c_str()), "Total uncertainty scalar",          kBlue + 1, 20);
    draw_one_graph(g_tot_cov,   Form("%s/c_uncertainty_total_cov_%s.pdf",     output_dir.c_str(), slabel.c_str()), "Total uncertainty scalar",          kRed + 1, 24);
    draw_one_graph(g_cov_gr,    Form("%s/c_uncertainty_total_cov_growth_%s.pdf", output_dir.c_str(), slabel.c_str()), "variance_{cov}(N+1)/variance_{cov}(N)", kBlue + 1, 20);
    draw_one_graph(g_rel_d,     Form("%s/c_relative_uncertainty_data_avg_%s.pdf",     output_dir.c_str(), slabel.c_str()), "2-1) average relative uncertainty", kBlue + 1, 20);
    draw_one_graph(g_rel_r,     Form("%s/c_relative_uncertainty_response_avg_%s.pdf", output_dir.c_str(), slabel.c_str()), "2-2) average relative uncertainty", kBlue + 1, 20);
    draw_one_graph(g_rel_t_avg, Form("%s/c_relative_uncertainty_total_avg_%s.pdf",    output_dir.c_str(), slabel.c_str()), "Total average relative uncertainty", kBlue + 1, 20);
    draw_one_graph(g_rel_t_cov, Form("%s/c_relative_uncertainty_total_cov_%s.pdf",    output_dir.c_str(), slabel.c_str()), "#sqrt{#Sigma_{ij}V_{tot,ij}}/#Sigma_{i}U_{i}", kGreen + 2, 25);
    draw_one_graph(g_rel_t_avg_vs1, Form("%s/c_relative_uncertainty_total_avg_vs_iter1_%s.pdf", output_dir.c_str(), slabel.c_str()), "relative avg(N)/relative avg(1)", kBlue + 1, 20, 1.0);
    draw_one_graph(g_rel_t_cov_vs1, Form("%s/c_relative_uncertainty_total_cov_vs_iter1_%s.pdf", output_dir.c_str(), slabel.c_str()), "relative cov(N)/relative cov(1)", kGreen + 2, 25, 1.0);
    draw_one_graph(g_rel_t_avg_gr,  Form("%s/c_relative_uncertainty_total_avg_growth_%s.pdf",   output_dir.c_str(), slabel.c_str()), "relative avg(N+1)/relative avg(N)", kBlue + 1, 20);
    draw_one_graph(g_rel_t_cov_gr,  Form("%s/c_relative_uncertainty_total_cov_growth_%s.pdf",   output_dir.c_str(), slabel.c_str()), "relative cov(N+1)/relative cov(N)", kGreen + 2, 25);

    std::cout << "Variance summary " << slabel << ":" << std::endl;
    for (int iter = 1; iter <= kIterations; ++iter) {
      std::cout << "  iter " << iter
                << " data=" << h_unc_data_diag->GetBinContent(iter)
                << " resp=" << h_unc_resp_diag->GetBinContent(iter)
                << " tot_diag=" << h_unc_tot_diag->GetBinContent(iter)
                << " tot_cov=" << h_unc_tot_cov->GetBinContent(iter)
                << " rel_tot_avg=" << h_rel_tot_avg->GetBinContent(iter)
                << " rel_tot_cov=" << h_rel_tot_cov->GetBinContent(iter)
                << std::endl;
    }

    delete h_unc_data_diag;  delete h_unc_resp_diag; delete h_unc_tot_diag;
    delete h_unc_tot_cov;    delete h_unc_tot_cov_growth;
    delete h_rel_data_avg;   delete h_rel_resp_avg;  delete h_rel_tot_avg;
    delete h_rel_tot_cov;    delete h_rel_tot_avg_vs1; delete h_rel_tot_cov_vs1;
    delete h_rel_tot_avg_growth; delete h_rel_tot_cov_growth;
    delete g_diag; delete g_cov; delete g_cov_gr;
    delete g_data_diag; delete g_data_cov; delete g_resp_diag; delete g_resp_cov;
    delete g_tot_diag;  delete g_tot_cov;
    delete g_rel_d; delete g_rel_r; delete g_rel_t_avg; delete g_rel_t_cov;
    delete g_rel_t_avg_vs1; delete g_rel_t_cov_vs1;
    delete g_rel_t_avg_gr;  delete g_rel_t_cov_gr;
    delete h_data_input;
  }

  fout->Close();
  ftoy->Close();
  fdata->Close();
  fnom->Close();

  std::cout << "compute_unfold_iter_variance_pp: done -> " << output_dir << "/" << std::endl;
}
