#include <cmath>
#include <iostream>
#include <limits>
#include <string>
#include <vector>
#include <functional>
#include <sys/wait.h>
#include <unistd.h>

#include "TCanvas.h"
#include "TFile.h"
#include "TF1.h"
#include "TMath.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TLine.h"
#include "TNamed.h"
#include "TPad.h"
#include "TParameter.h"
#include "TStyle.h"
#include "TSystem.h"

#include "../Headers/analysiscuts.h"
#include "../Headers/basicplotutils.h"
#include "../Headers/caloetreweight.h"
#include "../Headers/jersmear.h"
#include "../Headers/jettreesetup.h"
#include "../Headers/truth_sumet_weight.h"
#include "/sphenix/user/jpark4/Utility/commonUtility.h"

namespace
{
  constexpr double kRatioMin = 0.0;
  constexpr double kRatioMax = 8.0;
  constexpr double kVzPlotMin = -60.0;
  constexpr double kVzPlotMax = 60.0;
  constexpr double kVzJetPtMin = 12.0;
  constexpr double kVzJetEtaMax = 0.7;
  constexpr int kR04Idx = 1;
  struct FitChoice
  {
    TF1* best = nullptr;
    std::string label;
    double chi2 = std::numeric_limits<double>::infinity();
    int ndf = 0;
    double chi2_ndf = std::numeric_limits<double>::infinity();
    double prob = 0.0;
  };

  bool has_selected_data_jet()
  {
    for (int j = 0; j < nJetsSub[kR04Idx]; ++j) {
      if (jet_sub_pt[kR04Idx][j] <= kVzJetPtMin) continue;
      if (std::abs(jet_sub_eta[kR04Idx][j]) >= kVzJetEtaMax) continue;
      return true;
    }
    return false;
  }

  bool has_selected_mc_jet()
  {
    for (int j = 0; j < nJetsReco[kR04Idx]; ++j) {
      if (jet_reco_pt[kR04Idx][j] <= kVzJetPtMin) continue;
      if (std::abs(jet_reco_eta[kR04Idx][j]) >= kVzJetEtaMax) continue;
      return true;
    }
    return false;
  }

  TH1D* load_data_hist(TFile* fin, const char* preferred_name, const char* fallback_name, const char* clone_name)
  {
    if (!fin) return nullptr;
    TH1D* h = static_cast<TH1D*>(fin->Get(preferred_name));
    if (!h) h = static_cast<TH1D*>(fin->Get(fallback_name));
    if (!h) return nullptr;

    TH1D* clone = static_cast<TH1D*>(h->Clone(clone_name));
    clone->SetDirectory(nullptr);
    return clone;
  }

  TH1D* load_hist(TFile* fin, const char* name, const char* clone_name = nullptr)
  {
    if (!fin) return nullptr;
    TH1D* h = static_cast<TH1D*>(fin->Get(name));
    if (!h) return nullptr;

    TH1D* clone = static_cast<TH1D*>(h->Clone(clone_name ? clone_name : name));
    clone->SetDirectory(nullptr);
    return clone;
  }

  TF1* load_fit(TFile* fin, const char* name, const char* clone_name = nullptr)
  {
    if (!fin) return nullptr;
    TF1* f = static_cast<TF1*>(fin->Get(name));
    if (!f) return nullptr;

    TF1* clone = static_cast<TF1*>(f->Clone(clone_name ? clone_name : name));
    return clone;
  }

  std::string load_best_fit_label(TFile* fin, const char* selection)
  {
    if (!fin) return "";
    TNamed* named = static_cast<TNamed*>(fin->Get(Form("pt_ratio_best_model_%s", selection)));
    if (!named) return "";
    return named->GetTitle();
  }

  std::string vz_selection_text(const bool applyDijetCut)
  {
    return Form("dijet%d, #geq1 raw jet: p_{T}>12 GeV, |#eta|<0.7",
                static_cast<int>(applyDijetCut));
  }

  TH1D* make_normalized_clone(TH1D* h, const char* name)
  {
    TH1D* hnorm = static_cast<TH1D*>(h->Clone(name));
    hnorm->SetDirectory(nullptr);
    const double integral = hnorm->Integral();
    if (integral > 0.0) hnorm->Scale(1.0 / integral);
    return hnorm;
  }

  TH1D* make_ratio_hist(TH1D* hdata, TH1D* hmc, const char* name)
  {
    TH1D* hdata_norm = make_normalized_clone(hdata, Form("%s_data_norm_tmp", name));
    TH1D* hmc_norm = make_normalized_clone(hmc, Form("%s_mc_norm_tmp", name));

    TH1D* hratio = static_cast<TH1D*>(hdata_norm->Clone(name));
    hratio->SetDirectory(nullptr);
    hratio->SetTitle(";p_{T}^{reco, calib} [GeV];Data / MC");
    hratio->Divide(hmc_norm);

    delete hdata_norm;
    delete hmc_norm;
    return hratio;
  }

  void style_ratio_hist(TH1D* hratio)
  {
    hratio->SetLineColor(kBlack);
    hratio->SetMarkerColor(kBlack);
    hratio->SetMarkerStyle(kFullCircle);
    hratio->SetMarkerSize(0.95);
    hratio->SetLineWidth(2);
    hratio->GetXaxis()->SetTitle("p_{T}^{reco, calib} [GeV]");
    hratio->GetYaxis()->SetTitle("Data / MC");
    hratio->GetXaxis()->CenterTitle();
    hratio->GetYaxis()->CenterTitle();
    hratio->GetYaxis()->SetRangeUser(kRatioMin, kRatioMax);
    hratio->GetXaxis()->SetTitleSize(0.12);
    hratio->GetXaxis()->SetLabelSize(0.11);
    hratio->GetYaxis()->SetTitleSize(0.10);
    hratio->GetYaxis()->SetLabelSize(0.09);
    hratio->GetYaxis()->SetTitleOffset(0.55);
    hratio->GetYaxis()->SetNdivisions(505);
    hratio->GetXaxis()->SetTickLength(0.09);
  }

  TF1* fit_ratio_hist(TH1D* hratio, const char* fit_name, const char* formula, const int color)
  {
    TF1* fit = new TF1(fit_name, formula, ptbinjet_calib_fine[0], 70.0);
    fit->SetLineColor(color);
    fit->SetLineWidth(2);
    hratio->Fit(fit, "QRN0");
    return fit;
  }

  double fit_chi2_ndf(const TF1* fit)
  {
    if (!fit || fit->GetNDF() <= 0) return std::numeric_limits<double>::infinity();
    const double chi2_ndf = fit->GetChisquare() / static_cast<double>(fit->GetNDF());
    return std::isfinite(chi2_ndf) ? chi2_ndf : std::numeric_limits<double>::infinity();
  }

  FitChoice choose_best_fit(const std::vector<std::pair<std::string, TF1*>>& candidates)
  {
    FitChoice choice;
    for (const auto& candidate : candidates) {
      TF1* fit = candidate.second;
      const double chi2_ndf = fit_chi2_ndf(fit);
      if (chi2_ndf >= choice.chi2_ndf) continue;
      choice.best = fit;
      choice.label = candidate.first;
      choice.chi2 = fit->GetChisquare();
      choice.ndf = fit->GetNDF();
      choice.chi2_ndf = chi2_ndf;
      choice.prob = TMath::Prob(choice.chi2, choice.ndf);
    }
    return choice;
  }

  TF1* make_best_fit_clone(const FitChoice& choice, const char* name)
  {
    if (!choice.best) return nullptr;
    TF1* clone = static_cast<TF1*>(choice.best->Clone(name));
    clone->SetLineColor(kBlack);
    clone->SetLineStyle(2);
    clone->SetLineWidth(3);
    return clone;
  }

  void write_fit_choice_metadata(const char* selection, const std::vector<std::pair<std::string, TF1*>>& candidates,
                                 const FitChoice& choice)
  {
    TH1D* hquality = new TH1D(Form("h_pt_ratio_fit_quality_%s", selection),
                              ";candidate;#chi^{2}/ndf",
                              candidates.size(), 0.5, candidates.size() + 0.5);
    hquality->SetDirectory(nullptr);
    for (int i = 0; i < static_cast<int>(candidates.size()); ++i) {
      hquality->GetXaxis()->SetBinLabel(i + 1, candidates[i].first.c_str());
      hquality->SetBinContent(i + 1, fit_chi2_ndf(candidates[i].second));
    }
    hquality->Write();
    delete hquality;

    TNamed(Form("pt_ratio_best_model_%s", selection), choice.label.c_str()).Write();
    TParameter<double>(Form("pt_ratio_best_chi2_%s", selection), choice.chi2).Write();
    TParameter<int>(Form("pt_ratio_best_ndf_%s", selection), choice.ndf).Write();
    TParameter<double>(Form("pt_ratio_best_chi2_ndf_%s", selection), choice.chi2_ndf).Write();
    TParameter<double>(Form("pt_ratio_best_prob_%s", selection), choice.prob).Write();
  }

  void draw_pt_ratio_panel(TH1D* hdata, TH1D* hmc, TH1D* hratio, TF1* fpol1, TF1* fpol2, TF1* fexp,
                           const std::string& best_fit_label, const char* outname,
                           const std::string& selection_text)
  {
    TH1D* hdata_norm = make_normalized_clone(hdata, Form("%s_data_norm_draw", hdata->GetName()));
    TH1D* hmc_norm = make_normalized_clone(hmc, Form("%s_mc_norm_draw", hmc->GetName()));
    TH1D* hratio_draw = static_cast<TH1D*>(hratio->Clone(Form("%s_draw", hratio->GetName())));
    hratio_draw->SetDirectory(nullptr);

    TCanvas* c = new TCanvas(Form("c_%s", hratio->GetName()), "", 800, 800);
    TPad* pad1 = new TPad(Form("%s_pad1", hratio->GetName()), "", 0.0, 0.30, 1.0, 1.0);
    TPad* pad2 = new TPad(Form("%s_pad2", hratio->GetName()), "", 0.0, 0.0, 1.0, 0.30);

    pad1->SetLeftMargin(0.15);
    pad1->SetRightMargin(0.05);
    pad1->SetBottomMargin(0.0);
    pad1->SetTopMargin(0.10);
    pad1->SetTicks(1, 1);
    pad1->SetLogy();
    pad1->Draw();

    pad2->SetLeftMargin(0.15);
    pad2->SetRightMargin(0.05);
    pad2->SetBottomMargin(0.35);
    pad2->SetTopMargin(0.0);
    pad2->SetTicks(1, 1);
    pad2->SetGridy();
    pad2->Draw();

    hdata_norm->SetLineColor(kBlack);
    hdata_norm->SetMarkerColor(kBlack);
    hdata_norm->SetMarkerStyle(kFullCircle);
    hdata_norm->SetMarkerSize(1.0);
    hdata_norm->SetLineWidth(2);

    hmc_norm->SetLineColor(kRed + 1);
    hmc_norm->SetMarkerColor(kRed + 1);
    hmc_norm->SetMarkerStyle(kOpenCircle);
    hmc_norm->SetMarkerSize(0.9);
    hmc_norm->SetLineWidth(2);

    pad1->cd();
    hdata_norm->SetTitle("");
    hdata_norm->GetYaxis()->SetTitle("Normalized counts");
    hdata_norm->GetYaxis()->CenterTitle();
    hdata_norm->GetXaxis()->SetLabelSize(0.0);
    hdata_norm->GetXaxis()->SetTitleSize(0.0);
    hdata_norm->GetYaxis()->SetTitleSize(0.05);
    hdata_norm->GetYaxis()->SetLabelSize(0.045);
    hdata_norm->GetYaxis()->SetTitleOffset(1.35);

    double ymax = std::max(hdata_norm->GetMaximum(), hmc_norm->GetMaximum());
    double ymin = 1e9;
    for (TH1D* h : {hdata_norm, hmc_norm}) {
      for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
        const double value = h->GetBinContent(ib);
        if (value > 0.0) ymin = std::min(ymin, value);
      }
    }
    if (ymax <= 0.0) ymax = 1.0;
    if (ymin >= 1e9) ymin = ymax * 1e-3;
    hdata_norm->GetXaxis()->SetRangeUser(kVzPlotMin, kVzPlotMax);
    hmc_norm->GetXaxis()->SetRangeUser(kVzPlotMin, kVzPlotMax);
    hdata_norm->GetYaxis()->SetRangeUser(std::max(1e-8, 0.5 * ymin), 30.0 * ymax);
    hdata_norm->Draw("EP");
    hmc_norm->Draw("EP SAME");

    TLegend* leg = new TLegend(0.50, 0.66, 0.82, 0.82);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.035);
    leg->AddEntry(hdata_norm, "Data", "lep");
    leg->AddEntry(hmc_norm, "MC", "lep");
    leg->Draw();

    drawText("#bf{#it{sPHENIX}} Internal", 0.66, 0.85, 1, 21);
    drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", 0.66, 0.79, 1, 21);
    drawText(selection_text.c_str(), 0.66, 0.73, 1, 19);

    pad2->cd();
    style_ratio_hist(hratio_draw);
    hratio_draw->Draw("EP");
    TLine* line = new TLine(ptbinjet_calib_fine[0], 1.0, ptbinjet_calib_fine[n_ptbinjet_calib_fine], 1.0);
    line->SetLineStyle(2);
    line->SetLineWidth(2);
    line->Draw("same");
    if (fpol1) {
      fpol1->Draw("same");
    }
    if (fpol2) {
      fpol2->Draw("same");
    }
    if (fexp) {
      fexp->Draw("same");
    }

    TLegend* leg_ratio = new TLegend(0.18, 0.66, 0.52, 0.88);
    leg_ratio->SetBorderSize(0);
    leg_ratio->SetFillStyle(0);
    leg_ratio->SetTextSize(0.08);
    leg_ratio->AddEntry(hratio_draw, "Data / MC", "lep");
    if (fpol1) leg_ratio->AddEntry(fpol1, "pol1 fit", "l");
    if (fpol2) leg_ratio->AddEntry(fpol2, "pol2 fit", "l");
    if (fexp) leg_ratio->AddEntry(fexp, "exp fit", "l");
    leg_ratio->Draw();

    TLegend* leg_best = new TLegend(0.60, 0.74, 0.88, 0.88);
    leg_best->SetBorderSize(0);
    leg_best->SetFillStyle(0);
    leg_best->SetTextSize(0.08);
    leg_best->AddEntry(static_cast<TObject*>(nullptr),
                       Form("Best: %s", best_fit_label.empty() ? "none" : best_fit_label.c_str()),
                       "");
    leg_best->Draw();

    c->SaveAs(outname);

    delete leg_best;
    delete leg_ratio;
    delete line;
    delete leg;
    delete pad1;
    delete pad2;
    delete c;
    delete hdata_norm;
    delete hmc_norm;
    delete hratio_draw;
  }

  void draw_vz_ratio_panel(TH1D* hdata, TH1D* hmc, TH1D* hratio, const char* outname, const std::string& trigger_text, const std::string& selection_text)
  {
    TH1D* hdata_norm = make_normalized_clone(hdata, Form("%s_data_norm_draw", hdata->GetName()));
    TH1D* hmc_norm = make_normalized_clone(hmc, Form("%s_mc_norm_draw", hmc->GetName()));
    TH1D* hratio_draw = static_cast<TH1D*>(hratio->Clone(Form("%s_draw", hratio->GetName())));
    hratio_draw->SetDirectory(nullptr);

    TCanvas* c = new TCanvas(Form("c_%s", hratio->GetName()), "", 800, 800);
    TPad* pad1 = new TPad(Form("%s_pad1", hratio->GetName()), "", 0.0, 0.30, 1.0, 1.0);
    TPad* pad2 = new TPad(Form("%s_pad2", hratio->GetName()), "", 0.0, 0.0, 1.0, 0.30);

    pad1->SetLeftMargin(0.15);
    pad1->SetRightMargin(0.05);
    pad1->SetBottomMargin(0.0);
    pad1->SetTopMargin(0.10);
    pad1->SetTicks(1, 1);
    pad1->SetLogy();
    pad1->Draw();

    pad2->SetLeftMargin(0.15);
    pad2->SetRightMargin(0.05);
    pad2->SetBottomMargin(0.35);
    pad2->SetTopMargin(0.0);
    pad2->SetTicks(1, 1);
    pad2->SetGridy();
    pad2->Draw();

    hdata_norm->SetLineColor(kBlack);
    hdata_norm->SetMarkerColor(kBlack);
    hdata_norm->SetMarkerStyle(kFullCircle);
    hdata_norm->SetMarkerSize(1.0);
    hdata_norm->SetLineWidth(2);

    hmc_norm->SetLineColor(kRed + 1);
    hmc_norm->SetMarkerColor(kRed + 1);
    hmc_norm->SetMarkerStyle(kOpenCircle);
    hmc_norm->SetMarkerSize(0.9);
    hmc_norm->SetLineWidth(2);

    pad1->cd();
    hdata_norm->SetTitle("");
    hdata_norm->GetXaxis()->SetTitle("v_{z} [cm]");
    hdata_norm->GetYaxis()->SetTitle("Normalized counts");
    hdata_norm->GetXaxis()->CenterTitle();
    hdata_norm->GetYaxis()->CenterTitle();
    hdata_norm->GetXaxis()->SetLabelSize(0.0);
    hdata_norm->GetXaxis()->SetTitleSize(0.0);
    hdata_norm->GetYaxis()->SetTitleSize(0.05);
    hdata_norm->GetYaxis()->SetLabelSize(0.045);
    hdata_norm->GetYaxis()->SetTitleOffset(1.35);

    hdata_norm->GetXaxis()->SetRangeUser(kVzPlotMin, kVzPlotMax);
    hmc_norm->GetXaxis()->SetRangeUser(kVzPlotMin, kVzPlotMax);

    const int first_bin = hdata_norm->GetXaxis()->FindBin(kVzPlotMin + 1e-6);
    const int last_bin = hdata_norm->GetXaxis()->FindBin(kVzPlotMax - 1e-6);

    double ymax = 0.0;
    double ymin = 1e9;
    for (TH1D* h : {hdata_norm, hmc_norm}) {
      for (int ib = first_bin; ib <= last_bin; ++ib) {
        const double value = h->GetBinContent(ib);
        ymax = std::max(ymax, value);
        if (value > 0.0) ymin = std::min(ymin, value);
      }
    }
    if (ymax <= 0.0) ymax = 1.0;
    if (ymin >= 1e9) ymin = ymax * 1e-3;
    hdata_norm->GetYaxis()->SetRangeUser(std::max(1e-8, 0.5 * ymin), 30.0 * ymax);
    hdata_norm->Draw("EP");
    hmc_norm->Draw("EP SAME");

    TLegend* leg = new TLegend(0.50, 0.66, 0.82, 0.82);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.035);
    leg->AddEntry(hdata_norm, "Data", "lep");
    leg->AddEntry(hmc_norm, "MC", "lep");
    leg->Draw();

    drawText("#bf{#it{sPHENIX}} Internal", 0.66, 0.85, 1, 21);
    drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", 0.66, 0.79, 1, 21);
    drawText(trigger_text.c_str(), 0.66, 0.73, 1, 19);
    drawText("p_{T}^{uncalib.} > 12 GeV, |#eta| < 0.7", 0.66, 0.67, 1, 19);

    pad2->cd();
    hratio_draw->SetLineColor(kBlack);
    hratio_draw->SetMarkerColor(kBlack);
    hratio_draw->SetMarkerStyle(kFullCircle);
    hratio_draw->SetMarkerSize(0.95);
    hratio_draw->SetLineWidth(2);
    hratio_draw->GetXaxis()->SetTitle("v_{z} [cm]");
    hratio_draw->GetYaxis()->SetTitle("Data / MC");
    hratio_draw->GetXaxis()->CenterTitle();
    hratio_draw->GetYaxis()->CenterTitle();
    hratio_draw->GetYaxis()->SetRangeUser(kRatioMin, kRatioMax);
    hratio_draw->GetXaxis()->SetTitleSize(0.12);
    hratio_draw->GetXaxis()->SetLabelSize(0.11);
    hratio_draw->GetYaxis()->SetTitleSize(0.10);
    hratio_draw->GetYaxis()->SetLabelSize(0.09);
    hratio_draw->GetYaxis()->SetTitleOffset(0.55);
    hratio_draw->GetYaxis()->SetNdivisions(505);
    hratio_draw->GetXaxis()->SetTickLength(0.09);
    hratio_draw->GetXaxis()->SetRangeUser(kVzPlotMin, kVzPlotMax);
    hratio_draw->Draw("EP");

    TLine* line = new TLine(kVzPlotMin, 1.0, kVzPlotMax, 1.0);
    line->SetLineStyle(2);
    line->SetLineWidth(2);
    line->Draw("same");

    c->SaveAs(outname);

    delete line;
    delete leg;
    delete pad1;
    delete pad2;
    delete c;
    delete hdata_norm;
    delete hmc_norm;
    delete hratio_draw;
  }

  std::string weight_output_name(const bool applyDijetCut, const bool applyEmcalFracCut = false,
                                 const bool applyEmcalFracCutNoUpper = false,
                                 const bool applyTimeShiftCorrection = true)
  {
    const char* emf = applyEmcalFracCutNoUpper ? "_emfracgt015"
                                               : (applyEmcalFracCut ? "_emfraccut" : "");
    return Form("weightoutput/out_weights_datamc_vzweight_dijet%d%s%s.root", static_cast<int>(applyDijetCut), emf,
                applyTimeShiftCorrection ? "" : "_notimeshift");
  }

  std::string pt_plot_name(const bool isMB, const bool applyDijetCut, const char* label,
                           const bool applyEmcalFracCut = false,
                           const bool applyEmcalFracCutNoUpper = false,
                           const bool applyTimeShiftCorrection = true)
  {
    const char* emf = applyEmcalFracCutNoUpper ? "_emfracgt015"
                                               : (applyEmcalFracCut ? "_emfraccut" : "");
    return Form("weightplots/c_jet_pt_data_mc_ratio_panel_%s_isMB%d_dijet%d%s%s.pdf",
                label,
                static_cast<int>(isMB),
                static_cast<int>(applyDijetCut),
                emf,
                applyTimeShiftCorrection ? "" : "_notimeshift");
  }

  std::string vz_plot_name(const bool isMB, const bool applyDijetCut,
                           const bool applyEmcalFracCut = false,
                           const bool applyEmcalFracCutNoUpper = false,
                           const bool applyTimeShiftCorrection = true)
  {
    const char* emf = applyEmcalFracCutNoUpper ? "_emfracgt015"
                                               : (applyEmcalFracCut ? "_emfraccut" : "");
    return Form("weightplots/c_vz_data_mc_isMB%d_dijet%d%s%s.pdf",
                static_cast<int>(isMB),
                static_cast<int>(applyDijetCut),
                emf,
                applyTimeShiftCorrection ? "" : "_notimeshift");
  }

  bool require_corrections_workdir()
  {
    const char* cwd_cstr = gSystem->WorkingDirectory();
    const std::string cwd = cwd_cstr ? cwd_cstr : "";
    const std::string::size_type slash = cwd.find_last_of('/');
    const std::string dirname = (slash == std::string::npos) ? cwd : cwd.substr(slash + 1);

    if (dirname == "Corrections") return true;

    std::cerr << "ERROR: makeweighthist.cc must be run from the Corrections directory.\n"
              << "       Current working directory: " << cwd << "\n"
              << "       Run: cd Corrections && root -l -b -q 'makeweighthist.cc+(false,true,true)'\n";
    return false;
  }
}

void redraw_makeweighthist_vz(bool isMB = false, bool applyDijetCut = true,
                              bool applyEmcalFracCut = false, bool applyEmcalFracCutNoUpper = false,
                              bool applyTimeShiftCorrection = true)
{
  if (!require_corrections_workdir()) {
    gSystem->Exit(1);
    return;
  }

  gStyle->SetOptStat(0);
  gSystem->mkdir("weightplots", true);

  TFile* fin = TFile::Open(weight_output_name(applyDijetCut, applyEmcalFracCut,
                                              applyEmcalFracCutNoUpper, applyTimeShiftCorrection).c_str(),
                           "READ");
  if (!fin || fin->IsZombie()) {
    std::cerr << "Failed to open weight file "
              << weight_output_name(applyDijetCut, applyEmcalFracCut,
                                    applyEmcalFracCutNoUpper, applyTimeShiftCorrection)
              << std::endl;
    return;
  }

  TH1D* hDataVz = load_hist(fin, "h_vz_data", "h_vz_data_redraw");
  TH1D* hMCVz = load_hist(fin, "h_vz_mc", "h_vz_mc_redraw");
  TH1D* hVzRatio = load_hist(fin, "h_vz_ratio", "h_vz_ratio_redraw");
  fin->Close();

  if (!hDataVz || !hMCVz || !hVzRatio) {
    std::cerr << "Failed to load one or more vz histograms from weight file" << std::endl;
    delete hDataVz;
    delete hMCVz;
    delete hVzRatio;
    return;
  }

  draw_vz_ratio_panel(hDataVz, hMCVz, hVzRatio,
                      vz_plot_name(isMB, applyDijetCut, applyEmcalFracCut,
                                   applyEmcalFracCutNoUpper, applyTimeShiftCorrection).c_str(),
                      isMB ? "MB" : "Jet12 + MBD N&S>=1",
                      vz_selection_text(applyDijetCut));

  delete hDataVz;
  delete hMCVz;
  delete hVzRatio;
}

void redraw_makeweighthist(bool isMB = false, bool applyDijetCut = true,
                           bool applyEmcalFracCut = false, bool applyEmcalFracCutNoUpper = false,
                           bool applyTimeShiftCorrection = true)
{
  if (!require_corrections_workdir()) {
    gSystem->Exit(1);
    return;
  }

  gStyle->SetOptStat(0);
  gSystem->mkdir("weightplots", true);

  TFile* fin = TFile::Open(weight_output_name(applyDijetCut, applyEmcalFracCut,
                                              applyEmcalFracCutNoUpper, applyTimeShiftCorrection).c_str(),
                           "READ");
  if (!fin || fin->IsZombie()) {
    std::cerr << "Failed to open weight file "
              << weight_output_name(applyDijetCut, applyEmcalFracCut,
                                    applyEmcalFracCutNoUpper, applyTimeShiftCorrection)
              << std::endl;
    return;
  }

  TH1D* hDataVz = load_hist(fin, "h_vz_data", "h_vz_data_redraw");
  TH1D* hMCVz = load_hist(fin, "h_vz_mc", "h_vz_mc_redraw");
  TH1D* hVzRatio = load_hist(fin, "h_vz_ratio", "h_vz_ratio_redraw");
  if (!hDataVz || !hMCVz || !hVzRatio) {
    std::cerr << "Failed to load one or more vz histograms from weight file" << std::endl;
    fin->Close();
    delete hDataVz;
    delete hMCVz;
    delete hVzRatio;
    return;
  }

  draw_vz_ratio_panel(hDataVz, hMCVz, hVzRatio,
                      vz_plot_name(isMB, applyDijetCut, applyEmcalFracCut,
                                   applyEmcalFracCutNoUpper, applyTimeShiftCorrection).c_str(),
                      isMB ? "MB" : "Jet12 + MBD N&S>=1",
                      vz_selection_text(applyDijetCut));

  TH1D* hDataPtAll = load_hist(fin, "h_data_jet_pt_calib_cent_all", "h_data_jet_pt_calib_cent_all_redraw");
  TH1D* hMCPtAll = load_hist(fin, "h_mc_jet_pt_calib_cent_all", "h_mc_jet_pt_calib_cent_all_redraw");
  TH1D* hPtRatioAll = load_hist(fin, "h_pt_ratio_all", "h_pt_ratio_all_redraw");
  TF1* fPtRatioAllPol1 = load_fit(fin, "f_pt_ratio_all_pol1", "f_pt_ratio_all_pol1_redraw");
  TF1* fPtRatioAllPol2 = load_fit(fin, "f_pt_ratio_all_pol2", "f_pt_ratio_all_pol2_redraw");
  TF1* fPtRatioAllExp = load_fit(fin, "f_pt_ratio_all_exp", "f_pt_ratio_all_exp_redraw");
  const std::string bestPtRatioAll = load_best_fit_label(fin, "all");

  if (!hDataPtAll || !hMCPtAll || !hPtRatioAll) {
    std::cerr << "Failed to load one or more all-centrality pT objects from weight file" << std::endl;
    fin->Close();
    delete hDataVz;
    delete hMCVz;
    delete hVzRatio;
    delete hDataPtAll;
    delete hMCPtAll;
    delete hPtRatioAll;
    delete fPtRatioAllPol1;
    delete fPtRatioAllPol2;
    delete fPtRatioAllExp;
    return;
  }

  draw_pt_ratio_panel(hDataPtAll, hMCPtAll, hPtRatioAll, fPtRatioAllPol1, fPtRatioAllPol2, fPtRatioAllExp,
                      bestPtRatioAll,
                      pt_plot_name(isMB, applyDijetCut, "all", applyEmcalFracCut, applyEmcalFracCutNoUpper,
                                   applyTimeShiftCorrection).c_str(),
                      "0-100%");

  delete hDataPtAll;
  delete hMCPtAll;
  delete hPtRatioAll;
  delete fPtRatioAllPol1;
  delete fPtRatioAllPol2;
  delete fPtRatioAllExp;

  for (int ic = 0; ic < nCentBins; ++ic) {
    TH1D* hDataPtCent = load_hist(fin, Form("h_data_jet_pt_calib_cent_%d", ic),
                                  Form("h_data_jet_pt_calib_cent_%d_redraw", ic));
    TH1D* hMCPtCent = load_hist(fin, Form("h_mc_jet_pt_calib_cent_%d", ic),
                                Form("h_mc_jet_pt_calib_cent_%d_redraw", ic));
    TH1D* hPtRatioCent = load_hist(fin, Form("h_pt_ratio_cent_%d", ic),
                                   Form("h_pt_ratio_cent_%d_redraw", ic));
    TF1* fPtRatioCentPol1 = load_fit(fin, Form("f_pt_ratio_cent_%d_pol1", ic),
                                     Form("f_pt_ratio_cent_%d_pol1_redraw", ic));
    TF1* fPtRatioCentPol2 = load_fit(fin, Form("f_pt_ratio_cent_%d_pol2", ic),
                                     Form("f_pt_ratio_cent_%d_pol2_redraw", ic));
    TF1* fPtRatioCentExp = load_fit(fin, Form("f_pt_ratio_cent_%d_exp", ic),
                                    Form("f_pt_ratio_cent_%d_exp_redraw", ic));
    const std::string bestPtRatioCent = load_best_fit_label(fin, Form("cent_%d", ic));

    if (!hDataPtCent || !hMCPtCent || !hPtRatioCent) {
      std::cerr << "Failed to load one or more centrality " << ic << " pT objects from weight file" << std::endl;
      delete hDataPtCent;
      delete hMCPtCent;
      delete hPtRatioCent;
      delete fPtRatioCentPol1;
      delete fPtRatioCentPol2;
      delete fPtRatioCentExp;
      continue;
    }

    draw_pt_ratio_panel(hDataPtCent, hMCPtCent, hPtRatioCent, fPtRatioCentPol1, fPtRatioCentPol2, fPtRatioCentExp,
                        bestPtRatioCent,
                        pt_plot_name(isMB, applyDijetCut, Form("cent%d", ic), applyEmcalFracCut,
                                     applyEmcalFracCutNoUpper, applyTimeShiftCorrection).c_str(),
                        cent_str[ic]);

    delete hDataPtCent;
    delete hMCPtCent;
    delete hPtRatioCent;
    delete fPtRatioCentPol1;
    delete fPtRatioCentPol2;
    delete fPtRatioCentExp;
  }

  fin->Close();
  delete hDataVz;
  delete hMCVz;
  delete hVzRatio;
}

namespace
{
  bool mwh_run_workers(const int nthreads, const std::string& prefix, const std::string& merged,
                       const std::function<bool(int, const std::string&)>& body)
  {
    std::vector<pid_t> pids;
    for (int i = 0; i < nthreads; ++i) {
      const std::string partial = Form("%s_thread%d.root", prefix.c_str(), i);
      const pid_t pid = fork();
      if (pid == 0) {
        const bool ok = body(i, partial);
        _exit(ok ? 0 : 1);
      } else if (pid < 0) {
        std::cerr << "makeweighthist: fork failed" << std::endl;
        return false;
      }
      pids.push_back(pid);
    }
    bool all_success = true;
    for (pid_t pid : pids) {
      int status = 0;
      if (waitpid(pid, &status, 0) == -1 || !WIFEXITED(status) || WEXITSTATUS(status) != 0) {
        std::cerr << "makeweighthist: worker " << pid << " failed" << std::endl;
        all_success = false;
      }
    }
    if (!all_success) return false;
    const std::string merge_cmd = Form("hadd -d $TMPDIR -f %s %s_thread*.root", merged.c_str(), prefix.c_str());
    std::cout << "Merging worker files: " << merge_cmd << std::endl;
    if (system(merge_cmd.c_str()) != 0) {
      std::cerr << "makeweighthist: hadd failed" << std::endl;
      return false;
    }
    system(Form("rm %s_thread*.root", prefix.c_str()));
    return true;
  }

  void mwh_entry_range(const Long64_t n, const int ithread, const int nthreads, Long64_t& start, Long64_t& end)
  {
    const Long64_t per = n / nthreads;
    start = ithread * per;
    end = (ithread == nthreads - 1) ? n : (ithread + 1) * per;
  }

  bool mwh_vz_worker(const bool isMB, const bool applyDijetCut, const int ithread, const int nthreads,
                     const std::string& partial)
  {
    TH1D *hDataVz = new TH1D("h_vz_data", ";v_{z} [cm];counts", 76, -152, 152);
    hDataVz->SetDirectory(nullptr);
    hDataVz->Sumw2();
    TH1D *hMCVz = new TH1D("h_vz_mc", ";v_{z} [cm];counts", 76, -152, 152);
    hMCVz->SetDirectory(nullptr);
    hMCVz->Sumw2();

    const char* data_tree_path = isMB ? "../Skimmer/outree_skimjet_data_trigger_MB_merged.root"
                                      : "../Skimmer/outree_skimjet_data_trigger_jet12_merged.root";
    TFile* fDataTree = TFile::Open(data_tree_path, "READ");
    if (!fDataTree || fDataTree->IsZombie()) {
      std::cerr << "Failed to open data tree file " << data_tree_path << std::endl;
      return false;
    }
    TTree* dataTree = static_cast<TTree*>(fDataTree->Get("tree"));
    if (!dataTree) {
      std::cerr << "Failed to get tree from " << data_tree_path << std::endl;
      fDataTree->Close();
      return false;
    }
    jettreesetup(dataTree, false);
    Long64_t start = 0, end = 0;
    mwh_entry_range(dataTree->GetEntries(), ithread, nthreads, start, end);
    for (Long64_t i = start; i < end; ++i) {
      dataTree->GetEntry(i);
      if ((i - start) % 100000 == 0) {
        std::cout << "Thread " << ithread << " loop 0 (data vz): " << (i - start) << " / " << (end - start) << std::endl;
      }
      if (!PassAnalysisEventCut(vz, mbd_nhits_south, mbd_nhits_north, mbd_charge_sum)) continue;
      if (!has_selected_data_jet()) continue;
      if (applyDijetCut && !isdijet[kR04Idx]) continue;
      hDataVz->Fill(vz);
    }
    fDataTree->Close();

    TFile *fMC = TFile::Open("../TTrees/MC/outree_skimjet_inclusive_merged.root", "READ");
    if (!fMC || fMC->IsZombie()) {
      std::cerr << "Failed to open ../TTrees/MC/outree_skimjet_inclusive_merged.root" << std::endl;
      return false;
    }
    TTree *tree = static_cast<TTree *>(fMC->Get("tree"));
    if (!tree) {
      std::cerr << "Failed to get tree from ../TTrees/MC/outree_skimjet_inclusive_merged.root" << std::endl;
      fMC->Close();
      return false;
    }
    jettreesetup(tree, true);
    mwh_entry_range(tree->GetEntries(), ithread, nthreads, start, end);
    for (Long64_t i = start; i < end; ++i) {
      tree->GetEntry(i);
      if ((i - start) % 100000 == 0) {
        std::cout << "Thread " << ithread << " loop 1 (MC vz): " << (i - start) << " / " << (end - start) << std::endl;
      }
      if (!PassAnalysisEventCut(vz, mbd_nhits_south, mbd_nhits_north, mbd_charge_sum)) continue;
      if (!has_selected_mc_jet()) continue;
      if (applyDijetCut && !isdijet[kR04Idx]) continue;
      const double w_calo = GetTruthSumETSmearWeight(totaltruth_et);
      double totalweight = weight * w_calo;
      hMCVz->Fill(vz, totalweight);
    }
    fMC->Close();

    TFile fout(partial.c_str(), "RECREATE");
    hDataVz->Write();
    hMCVz->Write();
    fout.Close();
    return true;
  }

  bool mwh_pt_worker(const bool applyDijetCut, const bool applyEmcalFracCut, const bool applyEmcalFracCutNoUpper,
                     const std::string& weight_file, const int ithread, const int nthreads,
                     const std::string& partial)
  {
    TFile* fw = TFile::Open(weight_file.c_str(), "READ");
    if (!fw || fw->IsZombie()) {
      std::cerr << "Failed to open " << weight_file << std::endl;
      return false;
    }
    TH1D* hVzRatio = load_hist(fw, "h_vz_ratio", "h_vz_ratio_worker");
    fw->Close();
    if (!hVzRatio) {
      std::cerr << "Missing h_vz_ratio in " << weight_file << std::endl;
      return false;
    }
    TH1D* h_jer = load_jer_lookup_r("r04", "../JER/jer_lookup.root");
    if (!h_jer) {
      std::cerr << "makeweighthist: failed to load JER lookup (required for pT-ratio loop)" << std::endl;
      return false;
    }

    TH1D *hMCPtAll = new TH1D("h_mc_jet_pt_calib_cent_all", ";p_{T}^{reco, calib} [GeV];counts", n_ptbinjet_calib_fine, ptbinjet_calib_fine);
    hMCPtAll->SetDirectory(nullptr);
    hMCPtAll->Sumw2();
    TH1D *hMCPtCent[nCentBins] = {};
    for (int ic = 0; ic < nCentBins; ++ic) {
      hMCPtCent[ic] = new TH1D(Form("h_mc_jet_pt_calib_cent_%d", ic), ";p_{T}^{reco, calib} [GeV];counts", n_ptbinjet_calib_fine, ptbinjet_calib_fine);
      hMCPtCent[ic]->SetDirectory(nullptr);
      hMCPtCent[ic]->Sumw2();
    }

    TFile *fMC = TFile::Open("../TTrees/MC/outree_skimjet_inclusive_merged.root", "READ");
    if (!fMC || fMC->IsZombie()) {
      std::cerr << "Failed to open ../TTrees/MC/outree_skimjet_inclusive_merged.root" << std::endl;
      return false;
    }
    TTree *tree = static_cast<TTree *>(fMC->Get("tree"));
    if (!tree) {
      std::cerr << "Failed to get tree from ../TTrees/MC/outree_skimjet_inclusive_merged.root" << std::endl;
      fMC->Close();
      return false;
    }
    jettreesetup(tree, true);
    Float_t jet_reco_pt_calib_smeared[kMaxJetTreeBranch] = {0.};
    Long64_t start = 0, end = 0;
    mwh_entry_range(tree->GetEntries(), ithread, nthreads, start, end);
    for (Long64_t i = start; i < end; ++i) {
      tree->GetEntry(i);
      jer_smear_event(nJetsReco[kR04Idx],
                      jet_reco_pt_calib[kR04Idx], jet_reco_eta[kR04Idx], jet_reco_phi[kR04Idx],
                      nJetsTruth[kR04Idx],
                      jet_truth_pt[kR04Idx], jet_truth_eta[kR04Idx], jet_truth_phi[kR04Idx],
                      h_jer, jet_reco_pt_calib_smeared);
      if ((i - start) % 100000 == 0) {
        std::cout << "Thread " << ithread << " loop 2 (MC pt): " << (i - start) << " / " << (end - start) << std::endl;
      }
      if (!PassAnalysisEventCut(vz, mbd_nhits_south, mbd_nhits_north, mbd_charge_sum)) continue;
      if (nJetsReco[kR04Idx] == 0) continue;
      if (applyDijetCut && !isdijet[kR04Idx]) continue;

      const double w_calo = GetTruthSumETSmearWeight(totaltruth_et);
      double totalweight = weight * w_calo;
      const double wvz = hVzRatio->GetBinContent(hVzRatio->FindBin(vz));
      const double w   = totalweight * wvz;

      const int thiscentbin = FindCentBinMC(centbin);   // tree centbin -> 0..3

      for (int j = 0; j < nJetsReco[kR04Idx]; ++j) {
        if (jet_reco_e[kR04Idx][j] < 0) continue;
        const float pt = jet_reco_pt_calib_smeared[j];
        if (pt < ptbinjet_calib_fine[0] || pt >= ptbinjet_calib_fine[n_ptbinjet_calib_fine]) continue;
        if (std::abs(jet_reco_eta[kR04Idx][j]) >= jet_eta_cut) continue;
        if (applyEmcalFracCut && !PassJetEmcalMinFractionCut(jetfrac_emcal[kR04Idx][j])) continue;
        if (applyEmcalFracCutNoUpper && !PassJetEmcalMinOnlyCut(jetfrac_emcal[kR04Idx][j])) continue;
        hMCPtAll->Fill(pt, w);
        if (thiscentbin >= 0) hMCPtCent[thiscentbin]->Fill(pt, w);
      }
    }
    fMC->Close();

    TFile fout(partial.c_str(), "RECREATE");
    hMCPtAll->Write();
    for (int ic = 0; ic < nCentBins; ++ic) hMCPtCent[ic]->Write();
    fout.Close();
    return true;
  }
}

bool makeweighthist_hists_only(bool isMB = false, bool applyETWeight = true, bool applyDijetCut = true,
                               bool applyEmcalFracCut = false, bool applyEmcalFracCutNoUpper = false,
                               bool applyTimeShiftCorrection = true, int nthreads = 1)
{
  if (!require_corrections_workdir()) {
    gSystem->Exit(1);
    return false;
  }
  if (nthreads < 1) nthreads = 1;

  gStyle->SetOptStat(0);
  const std::string histmaker_dir = "../HistMaker";
  gSystem->mkdir("weightplots", true);
  gSystem->mkdir("weightoutput", true);
  if (applyETWeight) {
    std::cout << "makeweighthist: ignoring ET reweighting for vz-weight derivation and downstream spectra in this workflow" << std::endl;
  }

  const char* emf = applyEmcalFracCutNoUpper ? "_emfracgt015"
                                             : (applyEmcalFracCut ? "_emfraccut" : "");

  const std::string inputdatareco_path =
      Form("%s/inputdatarecohist_jet_isMB%d_dijet%d%s%s.root", histmaker_dir.c_str(), isMB, applyDijetCut, emf,
           applyTimeShiftCorrection ? "" : "_notimeshift");
  TH1D* hDataPtAll = nullptr;
  TH1D* hDataPtCent[nCentBins] = {};
  bool do_pt_ratio = false;
  TFile* fDataReco = TFile::Open(inputdatareco_path.c_str(), "READ");
  if (!fDataReco || fDataReco->IsZombie()) {
    std::cout << "makeweighthist: " << inputdatareco_path
              << " not found — skipping pT-ratio computation, deriving vz weight only" << std::endl;
    if (fDataReco) { fDataReco->Close(); fDataReco = nullptr; }
  } else {
    hDataPtAll = load_data_hist(fDataReco,
                                "h_sub_jet_pt_calib_fine_cent_all_r04",
                                "h_sub_jet_pt_calib_fine_cent_all",
                                "h_data_jet_pt_calib_cent_all");
    if (!hDataPtAll) {
      std::cerr << "Missing h_sub_jet_pt_calib_fine_cent_all in input data reco file" << std::endl;
      fDataReco->Close();
      return false;
    }
    do_pt_ratio = true;
    for (int ic = 0; ic < nCentBins; ++ic) {
      hDataPtCent[ic] = load_data_hist(fDataReco,
                                       Form("h_sub_jet_pt_calib_fine_cent_%d_r04", ic),
                                       Form("h_sub_jet_pt_calib_fine_cent_%d", ic),
                                       Form("h_data_jet_pt_calib_cent_%d", ic));
      if (!hDataPtCent[ic]) {
        std::cerr << "Missing h_sub_jet_pt_calib_fine_cent_" << ic << " in input data reco file" << std::endl;
        fDataReco->Close();
        return false;
      }
    }
    fDataReco->Close();
  }

  {
    TH1D* h_jer = load_jer_lookup_r("r04", "../JER/jer_lookup.root");
    if (!h_jer && do_pt_ratio) {
      std::cerr << "makeweighthist: failed to load JER lookup (required for pT-ratio loop)" << std::endl;
      return false;
    }
    if (!h_jer) {
      std::cout << "makeweighthist: JER lookup unavailable — vz-only run" << std::endl;
    }
    delete h_jer;
  }

  const std::string weight_file = weight_output_name(applyDijetCut, applyEmcalFracCut, applyEmcalFracCutNoUpper,
                                                     applyTimeShiftCorrection);
  const std::string tmp_prefix = Form("weightoutput/tmp_mwh_dijet%d%s%s", static_cast<int>(applyDijetCut), emf,
                                      applyTimeShiftCorrection ? "" : "_notimeshift");

  // loops 0 + 1: data vz and MC vz, in parallel
  const std::string vz_merged = tmp_prefix + "_vz_merged.root";
  if (!mwh_run_workers(nthreads, tmp_prefix + "_vz", vz_merged,
                       [&](int ithread, const std::string& partial) {
                         return mwh_vz_worker(isMB, applyDijetCut, ithread, nthreads, partial);
                       })) {
    return false;
  }
  TFile* fvz = TFile::Open(vz_merged.c_str(), "READ");
  TH1D *hDataVz = load_hist(fvz, "h_vz_data");
  TH1D *hMCVz   = load_hist(fvz, "h_vz_mc");
  fvz->Close();
  gSystem->Unlink(vz_merged.c_str());
  if (!hDataVz || !hMCVz) {
    std::cerr << "makeweighthist: merged vz histograms missing" << std::endl;
    return false;
  }

  TFile *wf = new TFile(weight_file.c_str(), "RECREATE");

  // compute vz ratio
  TH1D *hDataVzNorm = static_cast<TH1D *>(hDataVz->Clone("h_vz_data_norm"));
  TH1D *hMCVzNorm   = static_cast<TH1D *>(hMCVz->Clone("h_vz_mc_norm"));

  const double dataVzIntegral = hDataVzNorm->Integral();
  const double mcVzIntegral   = hMCVzNorm->Integral();
  if (dataVzIntegral > 0.) hDataVzNorm->Scale(1. / dataVzIntegral);
  if (mcVzIntegral   > 0.) hMCVzNorm->Scale(1. / mcVzIntegral);

  TH1D *hVzRatio = static_cast<TH1D *>(hDataVzNorm->Clone("h_vz_ratio"));
  hVzRatio->SetTitle(";v_{z} [cm];Data/MC weight");
  hVzRatio->Divide(hMCVzNorm);

  wf->cd();
  hDataVz->Write("h_vz_data");
  hMCVz->Write();
  hDataVzNorm->Write();
  hMCVzNorm->Write();
  hVzRatio->Write();

  if (!do_pt_ratio) {
    wf->Close();
    return true;
  }
  wf->Close();   // workers read h_vz_ratio from the file

  const std::string pt_merged = tmp_prefix + "_pt_merged.root";
  if (!mwh_run_workers(nthreads, tmp_prefix + "_pt", pt_merged,
                       [&](int ithread, const std::string& partial) {
                         return mwh_pt_worker(applyDijetCut, applyEmcalFracCut, applyEmcalFracCutNoUpper,
                                              weight_file, ithread, nthreads, partial);
                       })) {
    return false;
  }
  TFile* fpt = TFile::Open(pt_merged.c_str(), "READ");
  TH1D *hMCPtAll = load_hist(fpt, "h_mc_jet_pt_calib_cent_all");
  TH1D *hMCPtCent[nCentBins] = {};
  for (int ic = 0; ic < nCentBins; ++ic) hMCPtCent[ic] = load_hist(fpt, Form("h_mc_jet_pt_calib_cent_%d", ic));
  fpt->Close();
  gSystem->Unlink(pt_merged.c_str());
  if (!hMCPtAll) {
    std::cerr << "makeweighthist: merged pT histograms missing" << std::endl;
    return false;
  }
  wf = TFile::Open(weight_file.c_str(), "UPDATE");

  // compute normalized data/MC pT ratios
  TH1D *hPtRatioAll = make_ratio_hist(hDataPtAll, hMCPtAll, "h_pt_ratio_all");
  TH1D *hPtRatioCent[nCentBins] = {};
  for (int ic = 0; ic < nCentBins; ++ic)
    hPtRatioCent[ic] = make_ratio_hist(hDataPtCent[ic], hMCPtCent[ic],
                                       Form("h_pt_ratio_cent_%d", ic));

  TF1* fPtRatioAllPol1 = fit_ratio_hist(hPtRatioAll, "f_pt_ratio_all_pol1", "pol1", kBlue + 1);
  TF1* fPtRatioAllPol2 = fit_ratio_hist(hPtRatioAll, "f_pt_ratio_all_pol2", "pol2", kGreen + 2);
  TF1* fPtRatioAllExp = fit_ratio_hist(hPtRatioAll, "f_pt_ratio_all_exp", "[0]+exp([1]*x)", kRed + 1);
  FitChoice bestPtRatioAll = choose_best_fit({{"pol1", fPtRatioAllPol1},
                                              {"pol2", fPtRatioAllPol2},
                                              {"exp", fPtRatioAllExp}});
  TF1* fPtRatioAllBest = make_best_fit_clone(bestPtRatioAll, "f_pt_ratio_all_best");
  TF1* fPtRatioCentPol1[nCentBins] = {};
  TF1* fPtRatioCentPol2[nCentBins] = {};
  TF1* fPtRatioCentExp[nCentBins] = {};
  FitChoice bestPtRatioCent[nCentBins] = {};
  TF1* fPtRatioCentBest[nCentBins] = {};
  for (int ic = 0; ic < nCentBins; ++ic) {
    fPtRatioCentPol1[ic] = fit_ratio_hist(hPtRatioCent[ic], Form("f_pt_ratio_cent_%d_pol1", ic), "pol1", kBlue + 1);
    fPtRatioCentPol2[ic] = fit_ratio_hist(hPtRatioCent[ic], Form("f_pt_ratio_cent_%d_pol2", ic), "pol2", kGreen + 2);
    fPtRatioCentExp[ic] = fit_ratio_hist(hPtRatioCent[ic], Form("f_pt_ratio_cent_%d_exp", ic), "[0]+exp([1]*x)", kRed + 1);
    bestPtRatioCent[ic] = choose_best_fit({{"pol1", fPtRatioCentPol1[ic]},
                                           {"pol2", fPtRatioCentPol2[ic]},
                                           {"exp", fPtRatioCentExp[ic]}});
    fPtRatioCentBest[ic] = make_best_fit_clone(bestPtRatioCent[ic], Form("f_pt_ratio_cent_%d_best", ic));
  }

  // write all histograms
  wf->cd();
  hDataPtAll->Write("h_data_jet_pt_calib_cent_all");
  hMCPtAll->Write();
  hPtRatioAll->Write();
  fPtRatioAllPol1->Write();
  fPtRatioAllPol2->Write();
  fPtRatioAllExp->Write();
  if (fPtRatioAllBest) fPtRatioAllBest->Write();
  write_fit_choice_metadata("all", {{"pol1", fPtRatioAllPol1},
                                    {"pol2", fPtRatioAllPol2},
                                    {"exp", fPtRatioAllExp}},
                            bestPtRatioAll);
  for (int ic = 0; ic < nCentBins; ++ic) {
    hDataPtCent[ic]->Write(Form("h_data_jet_pt_calib_cent_%d", ic));
    hMCPtCent[ic]->Write();
    hPtRatioCent[ic]->Write();
    fPtRatioCentPol1[ic]->Write();
    fPtRatioCentPol2[ic]->Write();
    fPtRatioCentExp[ic]->Write();
    if (fPtRatioCentBest[ic]) fPtRatioCentBest[ic]->Write();
    write_fit_choice_metadata(Form("cent_%d", ic), {{"pol1", fPtRatioCentPol1[ic]},
                                                    {"pol2", fPtRatioCentPol2[ic]},
                                                    {"exp", fPtRatioCentExp[ic]}},
                              bestPtRatioCent[ic]);
  }

  wf->Close();
  return true;
}

void makeweighthist(bool isMB = false, bool applyETWeight = true, bool applyDijetCut = true,
                    bool applyEmcalFracCut = false, bool applyEmcalFracCutNoUpper = false,
                    bool applyTimeShiftCorrection = true, int nthreads = 1)
{
  if (!makeweighthist_hists_only(isMB, applyETWeight, applyDijetCut, applyEmcalFracCut,
                                 applyEmcalFracCutNoUpper, applyTimeShiftCorrection, nthreads)) {
    return;
  }
  const std::string inputdatareco_path =
      Form("../HistMaker/inputdatarecohist_jet_isMB%d_dijet%d%s%s.root", isMB, applyDijetCut,
           applyEmcalFracCutNoUpper ? "_emfracgt015" : (applyEmcalFracCut ? "_emfraccut" : ""),
           applyTimeShiftCorrection ? "" : "_notimeshift");
  const bool has_pt_inputs = (gSystem->AccessPathName(inputdatareco_path.c_str()) == kFALSE);
  if (has_pt_inputs) {
    redraw_makeweighthist(isMB, applyDijetCut, applyEmcalFracCut, applyEmcalFracCutNoUpper,
                          applyTimeShiftCorrection);
  } else {
    redraw_makeweighthist_vz(isMB, applyDijetCut, applyEmcalFracCut, applyEmcalFracCutNoUpper,
                             applyTimeShiftCorrection);
  }
}
