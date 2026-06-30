#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TLegend.h"
#include "TLine.h"
#include "TParameter.h"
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
    drawText("#bf{#it{sPHENIX}} Internal",     x, 0.86, 1, 24);
    drawText("p+p #sqrt{#it{s}} = 200 GeV",   x, 0.80, 1, 22);
    drawText("|#eta^{jet}| < 0.7",             x, 0.72, 1, 18);
  }

  void style_metric_hist(TH1D* h, const int col)
  {
    h->SetLineColor(col);
    h->SetMarkerColor(col);
    h->SetMarkerStyle(20);
    h->SetLineWidth(2);
    h->SetMarkerSize(1.1);
  }

  void draw_iteration_overlay_stability(const std::vector<TH1D*>& hists,
                                        const char* outname)
  {
    if (hists.empty()) return;
    TCanvas* c = new TCanvas(Form("c_overlay_%s", hists.front()->GetName()), "", 800, 800);
    TPad* pad1 = new TPad("pad1_ov", "", 0.0, 0.32, 1.0, 1.0);
    TPad* pad2 = new TPad("pad2_ov", "", 0.0, 0.0,  1.0, 0.32);
    pad1->SetTopMargin(0.08);  pad1->SetBottomMargin(0.0);
    pad1->SetLeftMargin(0.14); pad1->SetRightMargin(0.04);
    pad1->SetTicks(1, 1);      pad1->SetLogy();
    pad2->SetTopMargin(0.0);   pad2->SetBottomMargin(0.32);
    pad2->SetLeftMargin(0.14); pad2->SetRightMargin(0.04);
    pad2->SetTicks(1, 1);      pad2->SetGridy();
    c->cd(); pad1->Draw(); pad2->Draw();

    pad1->cd();
    TH1D* hframe = clone_hist(hists.front(), Form("%s_frame", hists.front()->GetName()));
    hframe->SetTitle("");
    hframe->GetXaxis()->SetLabelSize(0.0); hframe->GetXaxis()->SetTitleSize(0.0);
    hframe->GetYaxis()->SetTitle("Counts"); hframe->GetYaxis()->CenterTitle();
    hframe->GetYaxis()->SetLabelSize(0.05); hframe->GetYaxis()->SetTitleSize(0.05);
    hframe->GetYaxis()->SetTitleOffset(1.2);
    double ymax = 0.0, ymin = 1e30;
    for (TH1D* h : hists) {
      for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
        const double v = h->GetBinContent(ib);
        if (v <= 0.0) continue;
        ymax = std::max(ymax, v); ymin = std::min(ymin, v);
      }
    }
    if (ymax <= 0.0) ymax = 1.0;
    if (ymin >= ymax) ymin = ymax * 1e-2;
    hframe->GetYaxis()->SetRangeUser(std::max(1e-10, ymin * 0.5), ymax * 50.0);
    hframe->Draw("E");

    TLegend* leg = new TLegend(0.18, 0.14, 0.48, 0.44);
    SetLegendStyle(leg); leg->SetTextSize(0.035);
    for (int k = 0; k < (int)hists.size(); ++k) {
      const int col = 1 + (k % 9);
      style_metric_hist(hists[k], col == 5 ? kOrange + 7 : col);
      hists[k]->Draw("E SAME");
      leg->AddEntry(hists[k], Form("Iter %d", k + 1), "lep");
    }
    leg->Draw();
    draw_label_pp();

    pad2->cd();
    TH1D* hrframe = clone_hist(hists.front(), Form("%s_ratio_frame", hists.front()->GetName()));
    hrframe->Reset();
    hrframe->GetXaxis()->SetTitle("p_{T}^{truth} [GeV]");
    hrframe->GetYaxis()->SetTitle("Iter / Iter1");
    hrframe->GetYaxis()->SetRangeUser(0.4, 1.6);
    hrframe->GetYaxis()->SetNdivisions(505);
    hrframe->GetXaxis()->CenterTitle(); hrframe->GetYaxis()->CenterTitle();
    hrframe->GetXaxis()->SetLabelSize(0.10); hrframe->GetYaxis()->SetLabelSize(0.09);
    hrframe->GetXaxis()->SetTitleSize(0.10); hrframe->GetYaxis()->SetTitleSize(0.10);
    hrframe->GetXaxis()->SetTitleOffset(1.1); hrframe->GetYaxis()->SetTitleOffset(0.55);
    hrframe->Draw();
    TLine* line = new TLine(ptbinjet_truth_pp[0], 1.0, ptbinjet_truth_pp[n_ptbinjet_truth_pp], 1.0);
    line->SetLineStyle(2); line->Draw();
    for (int k = 1; k < (int)hists.size(); ++k) {
      TH1D* hr = clone_hist(hists[k], Form("%s_ratio_iter%d", hists[k]->GetName(), k + 1));
      hr->Divide(hists.front());
      const int col = 1 + (k % 9);
      style_metric_hist(hr, col == 5 ? kOrange + 7 : col);
      hr->Draw("E SAME");
    }
    c->SaveAs(outname);
    delete c;
  }

  void draw_metric(const TH1D* h, const char* outname, const char* ytitle,
                   const bool right_label = false)
  {
    TCanvas* c = new TCanvas(Form("c_metric_%s", h->GetName()), "", 750, 650);
    c->SetTopMargin(0.08); c->SetBottomMargin(0.13);
    c->SetLeftMargin(0.15); c->SetRightMargin(0.05);
    c->SetTicks(1, 1);
    TH1D* hd = clone_hist(const_cast<TH1D*>(h), Form("%s_draw", h->GetName()));
    style_metric_hist(hd, kBlue + 1);
    hd->SetTitle("");
    hd->GetXaxis()->SetTitle("Iteration N"); hd->GetYaxis()->SetTitle(ytitle);
    hd->GetXaxis()->CenterTitle(); hd->GetYaxis()->CenterTitle();
    hd->GetXaxis()->SetTitleSize(0.05); hd->GetYaxis()->SetTitleSize(0.05);
    hd->GetYaxis()->SetTitleOffset(1.4);
    hd->GetYaxis()->SetRangeUser(0.0, std::max(1e-12, hd->GetMaximum() * 1.35));
    hd->Draw("PL");
    draw_label_pp(right_label ? 0.62 : 0.20);
    c->SaveAs(outname);
    delete c;
  }

  void draw_metric_points(const TH1D* h, const char* outname, const char* ytitle,
                          const double line_y = -1.0, const double ymax_override = -1.0)
  {
    TCanvas* c = new TCanvas(Form("c_mpt_%s", h->GetName()), "", 750, 650);
    c->SetTopMargin(0.08); c->SetBottomMargin(0.13);
    c->SetLeftMargin(0.15); c->SetRightMargin(0.05);
    c->SetTicks(1, 1);
    TH1D* hd = clone_hist(const_cast<TH1D*>(h), Form("%s_pts_draw", h->GetName()));
    style_metric_hist(hd, kBlue + 1);
    for (int ib = 1; ib <= hd->GetNbinsX(); ++ib) hd->SetBinError(ib, 0.0);
    hd->SetTitle("");
    hd->GetXaxis()->SetTitle("Iteration N"); hd->GetYaxis()->SetTitle(ytitle);
    hd->GetXaxis()->CenterTitle(); hd->GetYaxis()->CenterTitle();
    hd->GetXaxis()->SetTitleSize(0.05); hd->GetYaxis()->SetTitleSize(0.05);
    hd->GetYaxis()->SetTitleOffset(1.4);
    const double ymax = (ymax_override > 0.0) ? ymax_override : std::max(1e-12, hd->GetMaximum() * 1.35);
    hd->GetYaxis()->SetRangeUser(0.0, ymax);
    hd->Draw("PL");
    if (line_y >= 0.0) {
      TLine* l = new TLine(0.5, line_y, hd->GetNbinsX() + 0.5, line_y);
      l->SetLineStyle(2); l->SetLineColor(kRed + 1); l->SetLineWidth(2);
      l->Draw();
    }
    draw_label_pp();
    c->SaveAs(outname);
    delete c;
  }

  void draw_compare_metric(const TH1D* h1, const TH1D* h2, const char* outname,
                           const char* ytitle, const char* leg1, const char* leg2,
                           const bool no_errors = false,
                           const double line_y = -1.0, const double ymax_override = -1.0,
                           const bool right_label = false)
  {
    TCanvas* c = new TCanvas(Form("c_cmp_%s", h1->GetName()), "", 750, 650);
    c->SetTopMargin(0.08); c->SetBottomMargin(0.13);
    c->SetLeftMargin(0.15); c->SetRightMargin(0.05);
    c->SetTicks(1, 1);
    TH1D* hd1 = clone_hist(const_cast<TH1D*>(h1), Form("%s_cmp_draw", h1->GetName()));
    TH1D* hd2 = clone_hist(const_cast<TH1D*>(h2), Form("%s_cmp_draw", h2->GetName()));
    style_metric_hist(hd1, kBlue + 1);
    style_metric_hist(hd2, kRed + 1);
    hd2->SetMarkerStyle(24);
    if (no_errors) {
      for (int ib = 1; ib <= hd1->GetNbinsX(); ++ib) hd1->SetBinError(ib, 0.0);
      for (int ib = 1; ib <= hd2->GetNbinsX(); ++ib) hd2->SetBinError(ib, 0.0);
    }
    hd1->SetTitle("");
    hd1->GetXaxis()->SetTitle("Iteration N"); hd1->GetYaxis()->SetTitle(ytitle);
    hd1->GetXaxis()->CenterTitle(); hd1->GetYaxis()->CenterTitle();
    hd1->GetXaxis()->SetTitleSize(0.05); hd1->GetYaxis()->SetTitleSize(0.05);
    hd1->GetYaxis()->SetTitleOffset(1.4);
    const double ymax = (ymax_override > 0.0) ? ymax_override
                        : std::max({1e-12, hd1->GetMaximum(), hd2->GetMaximum()}) * 1.35;
    hd1->GetYaxis()->SetRangeUser(0.0, ymax);
    hd1->Draw(no_errors ? "PL" : "E");
    hd2->Draw(no_errors ? "PL SAME" : "E SAME");
    if (line_y >= 0.0) {
      TLine* l = new TLine(0.5, line_y, hd1->GetNbinsX() + 0.5, line_y);
      l->SetLineStyle(2); l->SetLineColor(kRed + 1); l->SetLineWidth(2);
      l->Draw();
    }
    TLegend* leg = new TLegend(0.18, 0.70, 0.46, 0.84);
    SetLegendStyle(leg); leg->SetTextSize(0.035);
    leg->AddEntry(hd1, leg1, "lep");
    leg->AddEntry(hd2, leg2, "lep");
    leg->Draw();
    draw_label_pp(right_label ? 0.62 : 0.20);
    c->SaveAs(outname);
    delete c;
  }

  int first_stable_iteration(const TH1D* h_pvalue, const double threshold)
  {
    if (!h_pvalue) return 1;
    for (int ib = 1; ib <= h_pvalue->GetNbinsX(); ++ib) {
      if (h_pvalue->GetBinContent(ib) >= threshold)
        return static_cast<int>(h_pvalue->GetBinCenter(ib));
    }
    return static_cast<int>(h_pvalue->GetNbinsX());
  }
} // namespace

void check_unfold_iter_stability_pp(const bool apply_reco_pt_reweight = false)
{
  using namespace IterCheckUtils;
  gStyle->SetOptStat(0);

  const std::string output_dir = UnfoldingWorkflowPP::option_dir("plots_unfolding_itercheck", apply_reco_pt_reweight);
  gSystem->mkdir(output_dir.c_str(), true);

  TFile* fnom  = TFile::Open(UnfoldingWorkflowPP::option_root("unfolding_output",  apply_reco_pt_reweight).c_str(), "READ");
  TFile* fiter = TFile::Open(UnfoldingWorkflowPP::option_root("unfold_iter_hists", apply_reco_pt_reweight).c_str(), "READ");
  TFile* fdata = TFile::Open(UnfoldingWorkflowPP::inputdata_file(), "READ");
  if (!fnom || fnom->IsZombie() || !fiter || fiter->IsZombie() || !fdata || fdata->IsZombie()) {
    std::cerr << "Failed to open required inputs for stability check" << std::endl;
    return;
  }

  TFile* fout = TFile::Open(UnfoldingWorkflowPP::option_root("iter_stability", apply_reco_pt_reweight).c_str(), "RECREATE");
  if (!fout || fout->IsZombie()) {
    std::cerr << "Failed to create iter_stability file" << std::endl;
    fiter->Close(); fnom->Close(); fdata->Close();
    return;
  }

  // pp: only isel == 0 ("all")
  for (int isel = 0; isel < kSelections; ++isel) {
    const std::string slabel = selection_label(isel);

    TH1D* h_data_input   = load_histmaker_data(fdata, isel, Form("h_data_reco_%s_input", slabel.c_str()));
    TH1D* h_data_nominal = static_cast<TH1D*>(fnom->Get("h_data_reco_all"));
    RooUnfoldResponse* response  = static_cast<RooUnfoldResponse*>(fnom->Get("response_nominal"));
    TH1D* h_purity       = static_cast<TH1D*>(fnom->Get("h_purity_nominal"));
    TH1D* h_efficiency   = static_cast<TH1D*>(fnom->Get("h_efficiency_nominal"));

    if (!h_data_input || !h_data_nominal || !response || !h_purity || !h_efficiency) {
      std::cerr << "Missing stability inputs for " << slabel << std::endl;
      continue;
    }

    double max_data_delta = 0.0;
    for (int ib = 1; ib <= h_data_input->GetNbinsX(); ++ib)
      max_data_delta = std::max(max_data_delta, std::abs(h_data_input->GetBinContent(ib) - h_data_nominal->GetBinContent(ib)));
    std::cout << "Stability cross-check " << slabel
              << ": max |HistMaker data - nominal stored data| = " << max_data_delta << std::endl;

    std::vector<TH1D*> h_final(kIterations, nullptr);
    std::vector<TMatrixD> cov_final;
    cov_final.reserve(kIterations);

    fout->cd();
    h_data_input->Write(Form("h_data_reco_%s_itercheck", slabel.c_str()));

    for (int iter = 1; iter <= kIterations; ++iter) {
      const std::string tag = Form("%s_nominal_iter%d", slabel.c_str(), iter);
      UnfoldResult result = run_full_chain(response, h_data_input, h_purity, h_efficiency, iter, tag);

      result.raw->Write(Form("h_data_reco_raw_%s_itercheck_iter%d",        slabel.c_str(), iter));
      result.puritycorr->Write(Form("h_data_reco_puritycorr_%s_itercheck_iter%d", slabel.c_str(), iter));
      result.stage->Write(Form("h_data_unfold_stage_%s_itercheck_iter%d",  slabel.c_str(), iter));
      result.final->Write(Form("h_data_unfold_final_%s_itercheck_iter%d",  slabel.c_str(), iter));

      TH1D* h_cov_diag = make_cov_diag_hist(result.cov_final,
          Form("h_data_unfold_final_covdiag_%s_itercheck_iter%d", slabel.c_str(), iter));
      h_cov_diag->Write();
      TH2D* h_cov2 = make_cov_hist2d(result.cov_final,
          Form("h_data_unfold_final_cov_%s_itercheck_iter%d", slabel.c_str(), iter));
      h_cov2->Write();

      TH1D* h_existing = static_cast<TH1D*>(fiter->Get(
          Form("h_data_unfold_final_%s_nominal_iter%d", slabel.c_str(), iter)));
      if (h_existing) {
        double max_delta = 0.0;
        for (int ib = 1; ib <= h_existing->GetNbinsX(); ++ib)
          max_delta = std::max(max_delta, std::abs(h_existing->GetBinContent(ib) - result.final->GetBinContent(ib)));
        std::cout << "Iteration cross-check " << slabel << " iter " << iter
                  << ": max |rebuilt - existing nominal| = " << max_delta << std::endl;
      }

      h_final[iter - 1] = result.final;
      cov_final.push_back(result.cov_final);
      delete result.raw;
      delete result.puritycorr;
      delete result.stage;
      delete h_cov_diag;
      delete h_cov2;
    }

    // Build metric histograms
    TH1D* h_metric_diag       = new TH1D(Form("h_iter_stability_diag_%s", slabel.c_str()),
                                          ";Iteration N;#sqrt{#Sigma_{bins}(U_{N+1}-U_{N})^{2}}",
                                          kIterations - 1, 0.5, kIterations - 0.5);
    TH1D* h_metric_diag_nl    = new TH1D(Form("h_iter_stability_diag_nolastbin_%s", slabel.c_str()),
                                          ";Iteration N;#sqrt{#Sigma_{bins<last}(U_{N+1}-U_{N})^{2}}",
                                          kIterations - 1, 0.5, kIterations - 0.5);
    TH1D* h_metric_diag_nl2   = new TH1D(Form("h_iter_stability_diag_nolast2bin_%s", slabel.c_str()),
                                          ";Iteration N;#sqrt{#Sigma_{bins<last-1}(U_{N+1}-U_{N})^{2}}",
                                          kIterations - 1, 0.5, kIterations - 0.5);
    TH1D* h_metric_cov        = new TH1D(Form("h_iter_stability_cov_chi2ndf_%s", slabel.c_str()),
                                          ";Iteration N;#chi^{2}/ndf",
                                          kIterations - 1, 0.5, kIterations - 0.5);
    TH1D* h_metric_cov_nl     = new TH1D(Form("h_iter_stability_cov_chi2ndf_nolastbin_%s", slabel.c_str()),
                                          ";Iteration N;#chi^{2}/ndf (no last bin)",
                                          kIterations - 1, 0.5, kIterations - 0.5);
    TH1D* h_metric_cov_nl2    = new TH1D(Form("h_iter_stability_cov_chi2ndf_nolast2bin_%s", slabel.c_str()),
                                          ";Iteration N;#chi^{2}/ndf (no last 2 bins)",
                                          kIterations - 1, 0.5, kIterations - 0.5);
    TH1D* h_metric_pvalue     = new TH1D(Form("h_iter_stability_cov_pvalue_%s", slabel.c_str()),
                                          ";Iteration N;p-value(N vs N+1)",
                                          kIterations - 1, 0.5, kIterations - 0.5);
    TH1D* h_metric_pvalue_nl  = new TH1D(Form("h_iter_stability_cov_pvalue_nolastbin_%s", slabel.c_str()),
                                          ";Iteration N;p-value(N vs N+1), no last bin",
                                          kIterations - 1, 0.5, kIterations - 0.5);
    TH1D* h_metric_pvalue_nl2 = new TH1D(Form("h_iter_stability_cov_pvalue_nolast2bin_%s", slabel.c_str()),
                                          ";Iteration N;p-value(N vs N+1), no last 2 bins",
                                          kIterations - 1, 0.5, kIterations - 0.5);
    h_metric_diag->SetDirectory(nullptr);    h_metric_diag_nl->SetDirectory(nullptr);
    h_metric_diag_nl2->SetDirectory(nullptr); h_metric_cov->SetDirectory(nullptr);
    h_metric_cov_nl->SetDirectory(nullptr);  h_metric_cov_nl2->SetDirectory(nullptr);
    h_metric_pvalue->SetDirectory(nullptr);  h_metric_pvalue_nl->SetDirectory(nullptr);
    h_metric_pvalue_nl2->SetDirectory(nullptr);

    for (int iter = 1; iter < kIterations; ++iter) {
      const double dm  = quadrature_difference_metric(h_final[iter - 1], h_final[iter]);
      const double dm1 = quadrature_difference_metric_nbins(h_final[iter - 1], h_final[iter], n_ptbinjet_truth_pp - 1);
      const double dm2 = quadrature_difference_metric_nbins(h_final[iter - 1], h_final[iter], n_ptbinjet_truth_pp - 2);
      TMatrixD cov_diff = cov_final[iter - 1];
      cov_diff += cov_final[iter];
      const double cm  = covariance_chi2_ndf_metric(h_final[iter - 1], h_final[iter], cov_diff);
      const double cm1 = covariance_chi2_ndf_metric(h_final[iter - 1], h_final[iter], cov_diff, n_ptbinjet_truth_pp - 1);
      const double cm2 = covariance_chi2_ndf_metric(h_final[iter - 1], h_final[iter], cov_diff, n_ptbinjet_truth_pp - 2);
      const double pm  = covariance_pvalue_metric(h_final[iter - 1], h_final[iter], cov_diff);
      const double pm1 = covariance_pvalue_metric(h_final[iter - 1], h_final[iter], cov_diff, n_ptbinjet_truth_pp - 1);
      const double pm2 = covariance_pvalue_metric(h_final[iter - 1], h_final[iter], cov_diff, n_ptbinjet_truth_pp - 2);
      h_metric_diag->SetBinContent(iter, dm);    h_metric_diag->SetBinError(iter, 0.0);
      h_metric_diag_nl->SetBinContent(iter, dm1); h_metric_diag_nl->SetBinError(iter, 0.0);
      h_metric_diag_nl2->SetBinContent(iter, dm2); h_metric_diag_nl2->SetBinError(iter, 0.0);
      h_metric_cov->SetBinContent(iter, cm);    h_metric_cov->SetBinError(iter, 0.0);
      h_metric_cov_nl->SetBinContent(iter, cm1);  h_metric_cov_nl->SetBinError(iter, 0.0);
      h_metric_cov_nl2->SetBinContent(iter, cm2); h_metric_cov_nl2->SetBinError(iter, 0.0);
      h_metric_pvalue->SetBinContent(iter, pm);    h_metric_pvalue->SetBinError(iter, 0.0);
      h_metric_pvalue_nl->SetBinContent(iter, pm1);  h_metric_pvalue_nl->SetBinError(iter, 0.0);
      h_metric_pvalue_nl2->SetBinContent(iter, pm2); h_metric_pvalue_nl2->SetBinError(iter, 0.0);
    }

    fout->cd();
    h_metric_diag->Write();     h_metric_diag_nl->Write();   h_metric_diag_nl2->Write();
    h_metric_cov->Write();      h_metric_cov_nl->Write();    h_metric_cov_nl2->Write();
    h_metric_pvalue->Write();   h_metric_pvalue_nl->Write(); h_metric_pvalue_nl2->Write();

    constexpr double kPValueThreshold = 0.05;
    const int sel_iter = first_stable_iteration(h_metric_pvalue_nl, kPValueThreshold);
    TH1D* h_sel = new TH1D(Form("h_selected_iter_nolastbin_pvalue_%s", slabel.c_str()),
                            ";selection;selected iteration", 1, 0.5, 1.5);
    h_sel->SetDirectory(nullptr);
    h_sel->GetXaxis()->SetBinLabel(1, slabel.c_str());
    h_sel->SetBinContent(1, sel_iter); h_sel->SetBinError(1, 0.0);
    h_sel->Write();
    TParameter<int>(Form("selected_iter_nolastbin_pvalue_%s", slabel.c_str()), sel_iter).Write();
    TParameter<double>(Form("selected_iter_nolastbin_pvalue_threshold_%s", slabel.c_str()), kPValueThreshold).Write();
    std::cout << "Selected iteration for " << slabel << " = " << sel_iter
              << " (threshold " << kPValueThreshold << ")" << std::endl;
    delete h_sel;

    // Plots
    draw_iteration_overlay_stability(h_final,
        Form("%s/c_iteration_overlay_%s.pdf", output_dir.c_str(), slabel.c_str()));
    draw_metric(h_metric_diag,
        Form("%s/c_stability_diag_%s.pdf", output_dir.c_str(), slabel.c_str()),
        "#sqrt{#Sigma_{bins}(U_{N+1}-U_{N})^{2}}");
    draw_metric(h_metric_diag_nl,
        Form("%s/c_stability_diag_nolastbin_%s.pdf", output_dir.c_str(), slabel.c_str()),
        "#sqrt{#Sigma_{bins<last}(U_{N+1}-U_{N})^{2}}");
    draw_metric(h_metric_diag_nl2,
        Form("%s/c_stability_diag_nolast2bin_%s.pdf", output_dir.c_str(), slabel.c_str()),
        "#sqrt{#Sigma_{bins<last-1}(U_{N+1}-U_{N})^{2}}");
    draw_metric(h_metric_cov,
        Form("%s/c_stability_cov_%s.pdf", output_dir.c_str(), slabel.c_str()),
        "#chi^{2}/ndf");
    draw_metric(h_metric_cov_nl,
        Form("%s/c_stability_cov_nolastbin_%s.pdf", output_dir.c_str(), slabel.c_str()),
        "#chi^{2}/ndf", true);
    draw_metric(h_metric_cov_nl2,
        Form("%s/c_stability_cov_nolast2bin_%s.pdf", output_dir.c_str(), slabel.c_str()),
        "#chi^{2}/ndf", true);
    draw_metric_points(h_metric_pvalue,
        Form("%s/c_stability_pvalue_%s.pdf", output_dir.c_str(), slabel.c_str()),
        "p-value(N vs N+1)", 0.05, 1.0);
    draw_metric_points(h_metric_pvalue_nl,
        Form("%s/c_stability_pvalue_nolastbin_%s.pdf", output_dir.c_str(), slabel.c_str()),
        "p-value(N vs N+1)", 0.05, 1.0);
    draw_metric_points(h_metric_pvalue_nl2,
        Form("%s/c_stability_pvalue_nolast2bin_%s.pdf", output_dir.c_str(), slabel.c_str()),
        "p-value(N vs N+1)", 0.05, 1.0);
    draw_compare_metric(h_metric_diag, h_metric_diag_nl,
        Form("%s/c_stability_diag_compare_%s.pdf", output_dir.c_str(), slabel.c_str()),
        "Diagonal stability scalar", "Full range", "No last bin");
    draw_compare_metric(h_metric_diag, h_metric_diag_nl2,
        Form("%s/c_stability_diag_compare_nolast2_%s.pdf", output_dir.c_str(), slabel.c_str()),
        "Diagonal stability scalar", "Full range", "No last 2 bins");
    draw_compare_metric(h_metric_cov, h_metric_cov_nl,
        Form("%s/c_stability_cov_compare_%s.pdf", output_dir.c_str(), slabel.c_str()),
        "#chi^{2}/ndf", "Full range", "No last bin",
        false, -1.0, -1.0, true);
    draw_compare_metric(h_metric_cov, h_metric_cov_nl2,
        Form("%s/c_stability_cov_compare_nolast2_%s.pdf", output_dir.c_str(), slabel.c_str()),
        "#chi^{2}/ndf", "Full range", "No last 2 bins",
        false, -1.0, -1.0, true);
    draw_compare_metric(h_metric_pvalue, h_metric_pvalue_nl,
        Form("%s/c_stability_pvalue_compare_%s.pdf", output_dir.c_str(), slabel.c_str()),
        "p-value(N vs N+1)", "Full range", "No last bin",
        true, 0.05, 1.0);
    draw_compare_metric(h_metric_pvalue, h_metric_pvalue_nl2,
        Form("%s/c_stability_pvalue_compare_nolast2_%s.pdf", output_dir.c_str(), slabel.c_str()),
        "p-value(N vs N+1)", "Full range", "No last 2 bins",
        true, 0.05, 1.0);

    for (TH1D* h : h_final) delete h;
    delete h_metric_diag;    delete h_metric_diag_nl;   delete h_metric_diag_nl2;
    delete h_metric_cov;     delete h_metric_cov_nl;    delete h_metric_cov_nl2;
    delete h_metric_pvalue;  delete h_metric_pvalue_nl; delete h_metric_pvalue_nl2;
    delete h_data_input;
  }

  fout->Close();
  fdata->Close();
  fiter->Close();
  fnom->Close();

  std::cout << "check_unfold_iter_stability_pp: done -> " << output_dir << "/" << std::endl;
}
