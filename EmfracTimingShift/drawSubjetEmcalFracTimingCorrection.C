#include "TCanvas.h"
#include "TFile.h"
#include "TF1.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TLegend.h"
#include "TProfile.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TTree.h"

#include <cmath>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "../Headers/analysiscuts.h"
#include "../Headers/basicplotutils.h"
#include "../Headers/jettreesetup.h"

namespace {

double *kTimingPtBins = ptbinjet_calib_jettrig;
int kNTimingPtBins = n_ptbinjet_jettrig_calib;
constexpr double kInclusivePtCut = 16.0;
constexpr int kNProfileColors[] = {1, 2, 3, 4, 5, 6, 7};
constexpr int kNProfileMarkers[] = {0, 1, 2, 3, 4, 5, 6};
constexpr double kFitEvalMin = -0.2;
constexpr double kFitEvalMax = 1.2;
constexpr int kNEmcalFracBins = 100;
constexpr int kNTimingBins2D = 200;
constexpr int kNTimingBins1D = 200;
constexpr double kTimingMin = -40.0;
constexpr double kTimingMax = 40.0;
constexpr double kEmcalFracMin = 0.0;
constexpr double kEmcalFracMax = 1.0;

enum class DijetSelectionMode {
  RequireDijet,
  VetoDijet
};

struct SelectionConfig {
  std::string tag;
  std::string display_label;
  DijetSelectionMode dijet_mode = DijetSelectionMode::RequireDijet;
};

struct TimingCorrectionContent {
  std::unique_ptr<TF1> fit_func;
  std::unique_ptr<TProfile> integrated_profile;
  std::vector<std::unique_ptr<TH2D>> hists_2d;
  std::vector<std::unique_ptr<TProfile>> profiles;
  std::vector<std::unique_ptr<TH1D>> timing_raw_hists;
  std::unique_ptr<TH1D> efficiency_corrected_hist;
  std::unique_ptr<TH1D> efficiency_corrected_hist_bkgsys;
};

std::string get_trigger_string(const bool isMB)
{
  return isMB ? "MB" : "jet12";
}

std::string get_input_path(const bool isMB)
{
  return Form("../Skimmer/outree_skimjet_data_trigger_%s_merged.root", get_trigger_string(isMB).c_str());
}

std::string get_plot_dir(const std::string &tag, const bool isMB)
{
  if (tag == "dijet1_correction") return Form("dijet1_%s", get_trigger_string(isMB).c_str());
  if (tag == "dijet1") return Form("dijet1_%s", get_trigger_string(isMB).c_str());
  if (tag == "dijet0") return Form("dijet0_%s", get_trigger_string(isMB).c_str());
  return Form("%s_profile_%s", tag.c_str(), get_trigger_string(isMB).c_str());
}

std::string get_correction_root_path(const bool isMB)
{
  return Form("subjet_emcalfrac_timing_correction_dijet1_%s.root", get_trigger_string(isMB).c_str());
}

void ensure_directory(const std::string &path)
{
  gSystem->mkdir(path.c_str(), true);
}

int find_timing_ptbin(const double pt)
{
  for (int ipt = 0; ipt < kNTimingPtBins; ++ipt) {
    if (pt >= kTimingPtBins[ipt] && pt < kTimingPtBins[ipt + 1]) return ipt;
  }
  return -1;
}

bool passes_selection(const SelectionConfig &config, int r)
{
  if (config.dijet_mode == DijetSelectionMode::RequireDijet) return isdijet[r];
  if (config.dijet_mode == DijetSelectionMode::VetoDijet) return !isdijet[r];
  return false;
}

void style_histogram(TH2D *hist)
{
  hist->SetDirectory(nullptr);
  hist->GetXaxis()->SetTitle("Jet time - MBD mean time (ns)");
  hist->GetYaxis()->SetTitle("E_{jet}^{EMCal}/E_{jet}^{Total}");
  hist->GetXaxis()->CenterTitle();
  hist->GetYaxis()->CenterTitle();
  hist->GetXaxis()->SetRangeUser(kTimingMin, kTimingMax);
  hist->GetYaxis()->SetRangeUser(kEmcalFracMin, kEmcalFracMax);
}

void style_corrected_histogram(TH2D *hist)
{
  hist->SetDirectory(nullptr);
  hist->GetXaxis()->SetTitle("Corrected jet time - MBD mean time (ns)");
  hist->GetYaxis()->SetTitle("E_{jet}^{EMCal}/E_{jet}^{Total}");
  hist->GetXaxis()->CenterTitle();
  hist->GetYaxis()->CenterTitle();
  hist->GetXaxis()->SetRangeUser(kTimingMin, kTimingMax);
  hist->GetYaxis()->SetRangeUser(kEmcalFracMin, kEmcalFracMax);
}

void style_profile(TProfile *profile, const int color_index, const int marker_index)
{
  profile->SetDirectory(nullptr);
  profile->SetStats(0);
  SetHistStyle(profile, color_index, marker_index);
  profile->SetMarkerSize(1.0);
  profile->SetLineWidth(2);
}

void style_integrated_profile(TProfile *profile)
{
  profile->SetDirectory(nullptr);
  profile->SetStats(0);
  profile->SetMarkerStyle(kFullCircle);
  profile->SetMarkerColor(kBlack);
  profile->SetLineColor(kBlack);
  profile->SetMarkerSize(1.0);
  profile->SetLineWidth(2);
  profile->GetXaxis()->CenterTitle();
  profile->GetYaxis()->CenterTitle();
  profile->GetXaxis()->SetTitleOffset(1.2);
}

TGraphErrors *make_profile_graph_for_2d(TProfile *profile)
{
  TGraphErrors *graph = new TGraphErrors();
  int ipoint = 0;

  for (int ibin = 1; ibin <= profile->GetNbinsX(); ++ibin) {
    if (profile->GetBinEntries(ibin) <= 0) continue;

    const double emcalfrac = profile->GetBinCenter(ibin);
    const double emcalfrac_err = 0.5 * profile->GetBinWidth(ibin);
    const double mean_timing = profile->GetBinContent(ibin);
    const double mean_timing_err = profile->GetBinError(ibin);

    graph->SetPoint(ipoint, mean_timing, emcalfrac);
    graph->SetPointError(ipoint, mean_timing_err, emcalfrac_err);
    ++ipoint;
  }

  return graph;
}

void style_profile_graph_red(TGraphErrors *graph)
{
  graph->SetMarkerStyle(kFullCircle);
  graph->SetMarkerColor(kRed + 1);
  graph->SetLineColor(kRed + 1);
  graph->SetMarkerSize(0.9);
  graph->SetLineWidth(2);
}

void draw_text_block(const int ptbin, const SelectionConfig &config, int r)
{
  double xpos = 0.64;
  double ypos = 0.89;
  double ydiff = 0.06;
  drawText("#bf{#it{sPHENIX}} Internal", xpos, ypos, 1, 18);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", xpos, ypos - ydiff, 1, 18);
  drawText("|v_{z}| < 60 cm", xpos, ypos - 2 * ydiff, 1, 14);
  drawText(Form("|#eta^{jet}| < %.1f", jet_eta_cut_r[r]), xpos, ypos - 3 * ydiff, 1, 14);
  if (ptbin < 0) {
    drawText(Form("p_{T}^{jet} > %.0f GeV", kInclusivePtCut),
             xpos, ypos - 4 * ydiff, 1, 14);
  } else {
    drawText(Form("%.0f < p_{T}^{jet} < %.0f GeV",
                  kTimingPtBins[ptbin], kTimingPtBins[ptbin + 1]),
             xpos, ypos - 4 * ydiff, 1, 14);
  }
  drawText(config.display_label.c_str(), xpos, ypos - 5 * ydiff, 1, 14);
  drawText(Form("anti-k_{T} R = %.1f", kJetR[r]), xpos, ypos - 6 * ydiff, 1, 14);
}

void setup_tree(TTree *tree)
{
  jettreesetup(tree, false);
  tree->SetBranchStatus("*", 0);
  const std::vector<const char *> common_branches = {
      "vz",
      "centbin",
      "mbd_charge_sum",
      "mbd_nhits_south",
      "mbd_nhits_north",
      "isdijet"};
  for (const char *branch_name : common_branches) {
    if (tree->GetBranch(branch_name)) tree->SetBranchStatus(branch_name, 1);
  }
  for (int r = 0; r < kNR; ++r) {
    const char *s = kJetRSuffix[r];
    const std::vector<const char *> per_r = {
        Form("nJetsSub_%s", s),
        Form("jet_sub_%s_eta", s),
        Form("jet_sub_%s_mbd_time", s),
        Form("jet_sub_%s_calib_pt", s),
        Form("jet_sub_%s_emcalfrac", s)};
    for (const char *branch_name : per_r) {
      if (tree->GetBranch(branch_name)) tree->SetBranchStatus(branch_name, 1);
    }
  }
}

struct FillTargets {
  SelectionConfig config;
  std::vector<std::vector<TH2D *>> hists_2d;                     // [r][ipt]
  std::vector<std::vector<TProfile *>> profiles;                 // [r][ipt]
  std::vector<std::vector<TH1D *>> timing_raw_hists;             // [r][ipt]
  std::vector<TProfile *> integrated_profiles;                   // [r]
};

void fill_common_objects_all(std::vector<FillTargets> &targets, TTree *tree)
{
  const Long64_t nentries = tree->GetEntries();
  for (Long64_t ientry = 0; ientry < nentries; ++ientry) {
    tree->GetEntry(ientry);
    if (ientry % 100000 == 0) {
      std::cout << "Processing entry " << ientry << " / " << nentries
                << " [fill_common_objects_all]" << std::endl;
    }

    if (!PassAnalysisEventCut(vz, mbd_nhits_south, mbd_nhits_north, mbd_charge_sum)) continue;
    if (FindCentBin(centbin) == -1) continue;

    for (int r = 0; r < kNR; ++r) {
      if (nJetsSub[r] <= 0) continue;

      for (int j = 0; j < nJetsSub[r]; ++j) {
        if (std::abs(jet_sub_eta[r][j]) >= jet_eta_cut_r[r]) continue;
        const double pt_corr = ApplyOOInSituJESCorrection(jet_sub_calib_pt[r][j], r);
        const int ptbin = find_timing_ptbin(pt_corr);
        const double timing = jet_sub_mbd_time[r][j];
        const double emcalfrac = jet_sub_emcalfrac[r][j];

        for (auto &tgt : targets) {
          if (!passes_selection(tgt.config, r)) continue;
          const auto &h2 = tgt.hists_2d[r];
          const auto &pr = tgt.profiles[r];
          const auto &th1 = tgt.timing_raw_hists[r];
          TProfile *integ = tgt.integrated_profiles.empty() ? nullptr : tgt.integrated_profiles[r];

          if (ptbin >= 0) {
            if (!h2.empty()  && h2[ptbin])  h2[ptbin]->Fill(timing, emcalfrac);
            if (!pr.empty()  && pr[ptbin])  pr[ptbin]->Fill(emcalfrac, timing);
            if (!th1.empty() && th1[ptbin]) th1[ptbin]->Fill(timing);
            if (integ) integ->Fill(emcalfrac, timing);
          }
          if (pt_corr > kInclusivePtCut) {
            if (!h2.empty()  && static_cast<int>(h2.size())  > kNTimingPtBins && h2[kNTimingPtBins])  h2[kNTimingPtBins]->Fill(timing, emcalfrac);
            if (!pr.empty()  && static_cast<int>(pr.size())  > kNTimingPtBins && pr[kNTimingPtBins])  pr[kNTimingPtBins]->Fill(emcalfrac, timing);
            if (!th1.empty() && static_cast<int>(th1.size()) > kNTimingPtBins && th1[kNTimingPtBins]) th1[kNTimingPtBins]->Fill(timing);
          }
        }
      }
    }
  }
}

std::vector<TimingCorrectionContent> derive_timing_correction_all(TTree *tree)
{
  const SelectionConfig correction_config = {"dijet1", "Dijet selection", DijetSelectionMode::RequireDijet};

  std::vector<TimingCorrectionContent> contents(kNR);

  for (int r = 0; r < kNR; ++r) {
    const char *rs = kJetRSuffix[r];
    TimingCorrectionContent &content = contents[r];

    content.integrated_profile.reset(new TProfile(Form("p_sub_jet_mbd_time_vs_emcalfrac_dijet1_integrated_%s", rs),
                                                  "",
                                                  kNEmcalFracBins,
                                                  kEmcalFracMin,
                                                  kEmcalFracMax,
                                                  kTimingMin,
                                                  kTimingMax,
                                                  "s"));
    style_integrated_profile(content.integrated_profile.get());

    content.hists_2d.reserve(kNTimingPtBins);
    content.profiles.reserve(kNTimingPtBins);
    content.timing_raw_hists.reserve(kNTimingPtBins);
    for (int ipt = 0; ipt < kNTimingPtBins; ++ipt) {
      content.hists_2d.emplace_back(new TH2D(Form("h_sub_jet_emcalfrac_vs_mbd_time_dijet1_ptbin%d_%s", ipt, rs),
                                             "",
                                             kNTimingBins2D,
                                             kTimingMin,
                                             kTimingMax,
                                             kNEmcalFracBins,
                                             kEmcalFracMin,
                                             kEmcalFracMax));
      content.hists_2d.back()->SetDirectory(nullptr);

      content.profiles.emplace_back(new TProfile(Form("p_sub_jet_mbd_time_vs_emcalfrac_dijet1_ptbin%d_%s", ipt, rs),
                                                 "",
                                                 kNEmcalFracBins,
                                                 kEmcalFracMin,
                                                 kEmcalFracMax,
                                                 kTimingMin,
                                                 kTimingMax,
                                                 "s"));
      style_profile(content.profiles.back().get(), kNProfileColors[ipt], kNProfileMarkers[ipt]);

      content.timing_raw_hists.emplace_back(new TH1D(Form("h_timing_raw_dijet1_ptbin%d_%s", ipt, rs),
                                                     "",
                                                     kNTimingBins1D,
                                                     kTimingMin,
                                                     kTimingMax));
      content.timing_raw_hists.back()->SetDirectory(nullptr);
    }
  }

  {
    FillTargets tgt;
    tgt.config = correction_config;
    tgt.hists_2d.resize(kNR);
    tgt.profiles.resize(kNR);
    tgt.timing_raw_hists.resize(kNR);
    tgt.integrated_profiles.resize(kNR, nullptr);
    for (int r = 0; r < kNR; ++r) {
      tgt.hists_2d[r].reserve(kNTimingPtBins);
      tgt.profiles[r].reserve(kNTimingPtBins);
      tgt.timing_raw_hists[r].reserve(kNTimingPtBins);
      for (int ipt = 0; ipt < kNTimingPtBins; ++ipt) {
        tgt.hists_2d[r].push_back(contents[r].hists_2d[ipt].get());
        tgt.profiles[r].push_back(contents[r].profiles[ipt].get());
        tgt.timing_raw_hists[r].push_back(contents[r].timing_raw_hists[ipt].get());
      }
      tgt.integrated_profiles[r] = contents[r].integrated_profile.get();
    }
    std::vector<FillTargets> targets{std::move(tgt)};
    fill_common_objects_all(targets, tree);
  }

  for (int r = 0; r < kNR; ++r) {
    const char *rs = kJetRSuffix[r];
    TimingCorrectionContent &content = contents[r];
    content.fit_func.reset(new TF1(Form("f_timing_shift_dijet1_%s", rs), "pol3", kEmcalFracMin, kEmcalFracMax));
    content.fit_func->SetLineColor(kRed + 1);
    content.fit_func->SetLineWidth(3);
    content.integrated_profile->Fit(content.fit_func.get(), "RQ0");
    content.fit_func->SetRange(kFitEvalMin, kFitEvalMax);
  }

  std::vector<std::vector<double>> corrected_counts_total(kNR, std::vector<double>(kNTimingPtBins, 0.0));
  std::vector<std::vector<double>> corrected_counts_within2ns(kNR, std::vector<double>(kNTimingPtBins, 0.0));
  std::vector<std::vector<double>> corrected_counts_bkgsys(kNR, std::vector<double>(kNTimingPtBins, 0.0));
  {
    const Long64_t nentries = tree->GetEntries();
    for (Long64_t ientry = 0; ientry < nentries; ++ientry) {
      tree->GetEntry(ientry);
      if (ientry % 100000 == 0) {
        std::cout << "Processing entry " << ientry << " / " << nentries
                  << " [derive_timing_correction_all eff]" << std::endl;
      }

      if (!PassAnalysisEventCut(vz, mbd_nhits_south, mbd_nhits_north, mbd_charge_sum)) continue;
      if (FindCentBin(centbin) == -1) continue;

      for (int r = 0; r < kNR; ++r) {
        if (nJetsSub[r] <= 0) continue;
        if (!passes_selection(correction_config, r)) continue;

        TF1 *fit_func = contents[r].fit_func.get();

        for (int j = 0; j < nJetsSub[r]; ++j) {
          if (std::abs(jet_sub_eta[r][j]) >= jet_eta_cut_r[r]) continue;
          const int ptbin = find_timing_ptbin(ApplyOOInSituJESCorrection(jet_sub_calib_pt[r][j], r));
          if (ptbin < 0) continue;

          const double timing_shift = fit_func ? fit_func->Eval(jet_sub_emcalfrac[r][j]) : 0.0;
          const double corrected_timing = jet_sub_mbd_time[r][j] - timing_shift;
          corrected_counts_total[r][ptbin] += 1.0;
          if (std::abs(corrected_timing) < kSubJetMbdTimeCut) corrected_counts_within2ns[r][ptbin] += 1.0;
          if (std::abs(corrected_timing) < kSubJetMbdTimeCutBkgSys) corrected_counts_bkgsys[r][ptbin] += 1.0;
        }
      }
    }
  }

  for (int r = 0; r < kNR; ++r) {
    const char *rs = kJetRSuffix[r];
    TimingCorrectionContent &content = contents[r];

    content.efficiency_corrected_hist.reset(
        new TH1D(Form("h_efficiency_corrected_within_2ns_dijet1_%s", rs), "", kNTimingPtBins, kTimingPtBins));
    content.efficiency_corrected_hist->SetDirectory(nullptr);
    content.efficiency_corrected_hist->SetStats(0);
    content.efficiency_corrected_hist_bkgsys.reset(
        new TH1D(Form("h_efficiency_corrected_bkgsys_dijet1_%s", rs), "", kNTimingPtBins, kTimingPtBins));
    content.efficiency_corrected_hist_bkgsys->SetDirectory(nullptr);
    content.efficiency_corrected_hist_bkgsys->SetStats(0);
    for (int ipt = 0; ipt < kNTimingPtBins; ++ipt) {
      const double denom = corrected_counts_total[r][ipt];
      const double numer = corrected_counts_within2ns[r][ipt];
      const double fraction = denom > 0.0 ? numer / denom : 0.0;
      const double error = denom > 0.0 ? std::sqrt(fraction * (1.0 - fraction) / denom) : 0.0;
      content.efficiency_corrected_hist->SetBinContent(ipt + 1, fraction);
      content.efficiency_corrected_hist->SetBinError(ipt + 1, error);

      const double numer_bkgsys = corrected_counts_bkgsys[r][ipt];
      const double fraction_bkgsys = denom > 0.0 ? numer_bkgsys / denom : 0.0;
      const double error_bkgsys = denom > 0.0 ? std::sqrt(fraction_bkgsys * (1.0 - fraction_bkgsys) / denom) : 0.0;
      content.efficiency_corrected_hist_bkgsys->SetBinContent(ipt + 1, fraction_bkgsys);
      content.efficiency_corrected_hist_bkgsys->SetBinError(ipt + 1, error_bkgsys);
    }
  }

  return contents;
}

void write_timing_correction_root(const std::vector<TimingCorrectionContent> &contents, const bool isMB)
{
  const std::string output_path = get_correction_root_path(isMB);
  TFile fout(output_path.c_str(), "RECREATE");
  if (fout.IsZombie()) {
    std::cerr << "Cannot create correction file: " << output_path << std::endl;
    return;
  }

  for (const auto &content : contents) {
    if (content.fit_func) content.fit_func->Write();
    if (content.integrated_profile) content.integrated_profile->Write();
    if (content.efficiency_corrected_hist) content.efficiency_corrected_hist->Write();
    if (content.efficiency_corrected_hist_bkgsys) content.efficiency_corrected_hist_bkgsys->Write();
    for (const auto &hist : content.hists_2d) {
      if (hist) hist->Write();
    }
    for (const auto &profile : content.profiles) {
      if (profile) profile->Write();
    }
    for (const auto &hist : content.timing_raw_hists) {
      if (hist) hist->Write();
    }
  }
}

std::unique_ptr<TF1> load_timing_correction_fit(const bool isMB, int r)
{
  const std::string correction_path = get_correction_root_path(isMB);
  std::unique_ptr<TFile> fin(TFile::Open(correction_path.c_str(), "READ"));
  if (!fin || fin->IsZombie()) {
    std::cerr << "Cannot open correction file: " << correction_path << std::endl;
    return nullptr;
  }

  const char *rs = kJetRSuffix[r];
  TF1 *fit = dynamic_cast<TF1 *>(fin->Get(Form("f_timing_shift_dijet1_%s", rs)));
  if (!fit) {
    std::cerr << "Cannot find f_timing_shift_dijet1_" << rs << " in " << correction_path << std::endl;
    return nullptr;
  }

  std::unique_ptr<TF1> fit_clone(static_cast<TF1 *>(fit->Clone(Form("f_timing_shift_dijet1_%s_loaded", rs))));
  fit_clone->SetRange(kFitEvalMin, kFitEvalMax);
  return fit_clone;
}

void draw_2d_plain(TH2D *hist,
                   const int ptbin,
                   const bool isMB,
                   const SelectionConfig &config,
                   int r,
                   const std::string &plot_dir,
                   const std::string &canvas_tag,
                   const bool is_corrected = false)
{
  const std::string ptbin_str =
      (ptbin < 0) ? std::string("ptincl") : Form("ptbin%d", ptbin);
  const std::string canvas_name =
      Form("c_sub_jet_emcalfrac_vs_mbd_time_%s_%s_%s_isMB%d_%s",
           config.tag.c_str(),
           canvas_tag.c_str(),
           ptbin_str.c_str(),
           isMB ? 1 : 0,
           kJetRSuffix[r]);

  TCanvas canvas(canvas_name.c_str(), "", 760, 620);
  canvas.cd();
  canvas.SetTicks(1, 1);
  canvas.SetLeftMargin(0.13);
  canvas.SetRightMargin(0.14);
  canvas.SetTopMargin(0.06);
  canvas.SetBottomMargin(0.11);
  canvas.SetLogz();

  if (is_corrected) {
    style_corrected_histogram(hist);
  } else {
    style_histogram(hist);
  }
  hist->SetMinimum(1.0);
  hist->Draw("colz");
  hist->GetZaxis()->SetLabelSize(0.035);
  hist->GetZaxis()->SetTitle("");

  draw_text_block(ptbin, config, r);

  canvas.SaveAs(Form("%s/%s.pdf", plot_dir.c_str(), canvas_name.c_str()));
}

void draw_2d_with_profile(TH2D *hist,
                          TGraphErrors *profile_graph,
                          const int ptbin,
                          const bool isMB,
                          const SelectionConfig &config,
                          int r,
                          const std::string &plot_dir,
                          const std::string &canvas_tag,
                          const bool is_corrected = false)
{
  const std::string ptbin_str =
      (ptbin < 0) ? std::string("ptincl") : Form("ptbin%d", ptbin);
  const std::string canvas_name =
      Form("c_sub_jet_emcalfrac_vs_mbd_time_%s_%s_%s_isMB%d_%s",
           config.tag.c_str(),
           canvas_tag.c_str(),
           ptbin_str.c_str(),
           isMB ? 1 : 0,
           kJetRSuffix[r]);

  TCanvas canvas(canvas_name.c_str(), "", 760, 620);
  canvas.cd();
  canvas.SetTicks(1, 1);
  canvas.SetLeftMargin(0.13);
  canvas.SetRightMargin(0.14);
  canvas.SetTopMargin(0.06);
  canvas.SetBottomMargin(0.11);
  canvas.SetLogz();

  if (is_corrected) {
    style_corrected_histogram(hist);
  } else {
    style_histogram(hist);
  }
  hist->SetMinimum(1.0);
  hist->Draw("colz");
  hist->GetZaxis()->SetLabelSize(0.035);
  hist->GetZaxis()->SetTitle("");

  if (profile_graph && profile_graph->GetN() > 0) profile_graph->Draw("p same");

  draw_text_block(ptbin, config, r);

  canvas.SaveAs(Form("%s/%s.pdf", plot_dir.c_str(), canvas_name.c_str()));
}

void draw_profile_overlay(const std::vector<std::unique_ptr<TProfile>> &profiles,
                          const bool isMB,
                          const SelectionConfig &config,
                          int r,
                          const std::string &plot_dir,
                          const std::string &canvas_tag = "profile_overlay")
{
  const std::string canvas_name =
      Form("c_sub_jet_emcalfrac_vs_mbd_time_%s_%s_isMB%d_%s",
           config.tag.c_str(),
           canvas_tag.c_str(),
           isMB ? 1 : 0,
           kJetRSuffix[r]);

  TCanvas canvas(canvas_name.c_str(), "", 760, 620);
  canvas.cd();
  canvas.SetTicks(1, 1);
  canvas.SetLeftMargin(0.13);
  canvas.SetRightMargin(0.04);
  canvas.SetTopMargin(0.06);
  canvas.SetBottomMargin(0.11);

  TH1D *frame = new TH1D(Form("h_profile_overlay_frame_%s", kJetRSuffix[r]), "", kNEmcalFracBins, kEmcalFracMin, kEmcalFracMax);
  frame->SetDirectory(nullptr);
  frame->SetStats(0);
  frame->GetXaxis()->SetTitle("E_{jet}^{EMCal}/E_{jet}^{Total}");
  frame->GetYaxis()->SetTitle("<Jet time - MBD mean time> (ns)");
  frame->GetXaxis()->CenterTitle();
  frame->GetYaxis()->CenterTitle();
  frame->GetXaxis()->SetTitleOffset(1.2);
  frame->GetYaxis()->SetRangeUser(kTimingMin, kTimingMax);
  frame->Draw();

  TLegend legend(0.17, 0.58, 0.47, 0.90);
  legend.SetBorderSize(0);
  legend.SetFillStyle(0);
  legend.SetTextSize(0.030);

  for (int ipt = 0; ipt < kNTimingPtBins; ++ipt) {
    TProfile *profile = profiles[ipt].get();
    if (!profile || profile->GetEntries() == 0) continue;

    profile->GetXaxis()->SetRangeUser(kEmcalFracMin, kEmcalFracMax);
    profile->GetYaxis()->SetRangeUser(kTimingMin, kTimingMax);
    profile->Draw("same e1");
    legend.AddEntry(profile, Form("%.0f < p_{T}^{jet} < %.0f GeV", kTimingPtBins[ipt], kTimingPtBins[ipt + 1]), "lep");
  }

  legend.Draw("same");

  const float xpos = 0.72;
  const float ypos = 0.88;
  const float ydiff = 0.06;
  drawText("#bf{#it{sPHENIX}} Internal", xpos, ypos, 1, 18);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", xpos, ypos - ydiff, 1, 18);
  drawText("|v_{z}| < 60 cm", xpos, ypos - 2 * ydiff, 1, 14);
  drawText(Form("|#eta^{jet}| < %.1f", jet_eta_cut_r[r]), xpos, ypos - 3 * ydiff, 1, 14);
  drawText("p_{T}^{jet} > 19 GeV", xpos, ypos - 4 * ydiff, 1, 14);
  drawText(config.display_label.c_str(), xpos, ypos - 5 * ydiff, 1, 14);
  drawText(Form("anti-k_{T} R = %.1f", kJetR[r]), xpos, ypos - 6 * ydiff, 1, 14);
  canvas.SaveAs(Form("%s/%s.pdf", plot_dir.c_str(), canvas_name.c_str()));

  delete frame;
}

void draw_integrated_profile_fit(TProfile *profile,
                                 TF1 *fit_func,
                                 const bool isMB,
                                 int r,
                                 const std::string &plot_dir,
                                 const std::string &canvas_tag)
{
  const std::string canvas_name =
      Form("c_sub_jet_emcalfrac_vs_mbd_time_%s_isMB%d_%s", canvas_tag.c_str(), isMB ? 1 : 0, kJetRSuffix[r]);

  TCanvas canvas(canvas_name.c_str(), "", 760, 620);
  canvas.cd();
  canvas.SetTicks(1, 1);
  canvas.SetLeftMargin(0.13);
  canvas.SetRightMargin(0.05);
  canvas.SetTopMargin(0.06);
  canvas.SetBottomMargin(0.11);

  style_integrated_profile(profile);
  profile->GetXaxis()->SetTitle("E_{jet}^{EMCal}/E_{jet}^{Total}");
  profile->GetYaxis()->SetTitle("<Jet time - MBD mean time> (ns)");
  profile->GetXaxis()->SetRangeUser(kEmcalFracMin, kEmcalFracMax);
  profile->GetYaxis()->SetRangeUser(kTimingMin, kTimingMax);
  profile->Draw("e1");
  if (fit_func) fit_func->Draw("same");

  const float xpos = 0.72;
  const float ypos = 0.88;
  const float ydiff = 0.06;
  drawText("#bf{#it{sPHENIX}} Internal", xpos, ypos, 1, 18);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", xpos, ypos - ydiff, 1, 18);
  drawText("|v_{z}| < 60 cm", xpos, ypos - 2 * ydiff, 1, 14);
  drawText(Form("|#eta^{jet}| < %.1f", jet_eta_cut_r[r]), xpos, ypos - 3 * ydiff, 1, 14);
  drawText("p_{T}^{jet} > 19 GeV", xpos, ypos - 4 * ydiff, 1, 14);
  drawText("Dijet selection", xpos, ypos - 5 * ydiff, 1, 14);
  drawText(Form("anti-k_{T} R = %.1f", kJetR[r]), xpos, ypos - 6 * ydiff, 1, 14);
  solidLine(0, 0, 1, 0, kBlue + 1, 2);

  canvas.SaveAs(Form("%s/%s.pdf", plot_dir.c_str(), canvas_name.c_str()));
}

void draw_timing_overlay(const std::vector<std::unique_ptr<TH1D>> &hists,
                         const std::string &tag,
                         const bool isMB,
                         const SelectionConfig &config,
                         int r,
                         const std::string &plot_dir,
                         const bool iscorr = false)
{
  const std::string canvas_name =
      Form("c_sub_jet_mbd_time_%s_%s_isMB%d_%s", config.tag.c_str(), tag.c_str(), isMB ? 1 : 0, kJetRSuffix[r]);

  TCanvas canvas(canvas_name.c_str(), "", 760, 620);
  canvas.cd();
  canvas.SetTicks(1, 1);
  canvas.SetLeftMargin(0.13);
  canvas.SetRightMargin(0.05);
  canvas.SetTopMargin(0.06);
  canvas.SetBottomMargin(0.11);

  TH1D *frame = new TH1D(Form("h_%s_frame_%s_%s", tag.c_str(), config.tag.c_str(), kJetRSuffix[r]), "", 200, -20.0, 20.0);
  frame->SetDirectory(nullptr);
  frame->SetStats(0);
  frame->GetXaxis()->SetTitle("Jet time - MBD mean time (ns)");
  frame->GetYaxis()->SetTitle("Normalized counts");
  frame->GetXaxis()->CenterTitle();
  frame->GetYaxis()->CenterTitle();
  frame->GetXaxis()->SetRangeUser(-20.0, 20.0);
  frame->GetXaxis()->SetTitleOffset(1.2);

  double ymax = 0.0;
  for (int ipt = 0; ipt < kNTimingPtBins; ++ipt) {
    TH1D *hist = hists[ipt].get();
    if (!hist) continue;
    if (hist->Integral() > 0) hist->Scale(1.0 / hist->Integral());
    if (hist->GetMaximum() > ymax) ymax = hist->GetMaximum();
  }
  frame->GetYaxis()->SetRangeUser(0.0, ymax > 0.0 ? 1.25 * ymax : 1.0);
  frame->Draw();

  TLegend legend(0.16, 0.56, 0.44, 0.88);
  legend.SetBorderSize(0);
  legend.SetFillStyle(0);
  legend.SetTextSize(0.030);

  for (int ipt = 0; ipt < kNTimingPtBins; ++ipt) {
    TH1D *hist = hists[ipt].get();
    if (!hist || hist->Integral() <= 0) continue;
    hist->SetDirectory(nullptr);
    hist->SetStats(0);
    SetHistStyle(hist, ipt + 1, ipt);
    hist->SetMarkerSize(0.8);
    hist->SetLineWidth(2);
    hist->Draw("hist same");
    legend.AddEntry(hist,
                    Form("%.0f < p_{T}^{jet} < %.0f GeV", kTimingPtBins[ipt], kTimingPtBins[ipt + 1]),
                    "l");
  }

  legend.Draw();

  const float xpos = 0.72;
  const float ypos = 0.88;
  const float ydiff = 0.06;
  drawText("#bf{#it{sPHENIX}} Internal", xpos, ypos, 1, 18);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", xpos, ypos - ydiff, 1, 18);
  drawText("|v_{z}| < 60 cm", xpos, ypos - 2 * ydiff, 1, 14);
  drawText(Form("|#eta^{jet}| < %.1f", jet_eta_cut_r[r]), xpos, ypos - 3 * ydiff, 1, 14);
  drawText("p_{T}^{jet} > 19 GeV", xpos, ypos - 4 * ydiff, 1, 14);
  drawText(config.display_label.c_str(), xpos, ypos - 5 * ydiff, 1, 14);
  drawText(Form("anti-k_{T} R = %.1f", kJetR[r]), xpos, ypos - 6 * ydiff, 1, 14);
  if (iscorr) drawText("t_{corr} applied", xpos, ypos - 7 * ydiff, 1, 14);
  canvas.SaveAs(Form("%s/%s.pdf", plot_dir.c_str(), canvas_name.c_str()));

  delete frame;
}

bool write_efficiency_plot(const SelectionConfig &config)
{
  return config.dijet_mode == DijetSelectionMode::RequireDijet;
}

void draw_efficiency_corrected(const std::vector<double> &numerators,
                               const std::vector<double> &denominators,
                               const bool isMB,
                               const SelectionConfig &config,
                               int r,
                               const std::string &plot_dir)
{
  TH1D *hist = new TH1D(Form("h_efficiency_corrected_within_2ns_%s_%s", config.tag.c_str(), kJetRSuffix[r]), "", kNTimingPtBins, kTimingPtBins);
  hist->SetDirectory(nullptr);
  hist->SetStats(0);

  for (int ipt = 0; ipt < kNTimingPtBins; ++ipt) {
    const double denom = denominators[ipt];
    const double numer = numerators[ipt];
    const double fraction = denom > 0.0 ? numer / denom : 0.0;
    const double error = denom > 0.0 ? std::sqrt(fraction * (1.0 - fraction) / denom) : 0.0;
    hist->SetBinContent(ipt + 1, fraction);
    hist->SetBinError(ipt + 1, error);
  }

  const std::string canvas_name =
      Form("c_sub_jet_mbd_time_%s_efficiency_corrected_isMB%d_%s", config.tag.c_str(), isMB ? 1 : 0, kJetRSuffix[r]);

  TCanvas canvas(canvas_name.c_str(), "", 760, 620);
  canvas.cd();
  canvas.SetTicks(1, 1);
  canvas.SetLeftMargin(0.13);
  canvas.SetRightMargin(0.05);
  canvas.SetTopMargin(0.06);
  canvas.SetBottomMargin(0.11);

  hist->SetMarkerStyle(kFullCircle);
  hist->SetMarkerColor(kBlack);
  hist->SetLineColor(kBlack);
  hist->SetLineWidth(2);
  hist->GetXaxis()->SetTitle("p_{T}^{jet} (GeV)");
  hist->GetYaxis()->SetTitle("Efficiency");
  hist->GetXaxis()->CenterTitle();
  hist->GetYaxis()->CenterTitle();
  hist->GetYaxis()->SetRangeUser(0.85, 1.1);
  hist->Draw("e1");
  dashedLine(kTimingPtBins[0], 1.0, kTimingPtBins[kNTimingPtBins], 1.0, kGray + 2, 2);

  float xpos = 0.72;
  float ypos = 0.88;
  float ydiff = 0.06;
  drawText("#bf{#it{sPHENIX}} Internal", xpos, ypos, 1, 18);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", xpos, ypos - ydiff, 1, 18);
  drawText("|v_{z}| < 60 cm", xpos, ypos - 2 * ydiff, 1, 17);
  drawText(Form("|#eta^{jet}| < %.1f", jet_eta_cut_r[r]), xpos, ypos - 3 * ydiff, 1, 17);
  drawText(Form("anti-k_{T} R = %.1f", kJetR[r]), xpos, ypos - 4 * ydiff, 1, 17);
  xpos -=0.16;
  ypos += 0.15;
  drawText("|t^{jet-mbd}_{corr}| < 2 ns", xpos, ypos - 4 * ydiff, 1, 17);
  drawText(config.display_label.c_str(), xpos, ypos - 5 * ydiff, 1, 17);
  canvas.SaveAs(Form("%s/%s.pdf", plot_dir.c_str(), canvas_name.c_str()));

  delete hist;
}

struct CorrectedSelectionBuffers {
  SelectionConfig config;
  int r = 0;
  std::vector<std::unique_ptr<TH2D>> hists_2d;
  std::vector<std::unique_ptr<TProfile>> profiles;
  std::vector<std::unique_ptr<TH2D>> corrected_hists_2d;
  std::vector<std::unique_ptr<TProfile>> corrected_profiles;
  std::vector<std::unique_ptr<TH1D>> timing_raw_hists;
  std::vector<std::unique_ptr<TH1D>> timing_corrected_hists;
  std::vector<double> corrected_counts_total;
  std::vector<double> corrected_counts_within2ns;
};

CorrectedSelectionBuffers allocate_corrected_selection_buffers(const SelectionConfig &config, int r)
{
  CorrectedSelectionBuffers buf;
  buf.config = config;
  buf.r = r;
  const char *rs = kJetRSuffix[r];

  buf.corrected_counts_total.assign(kNTimingPtBins, 0.0);
  buf.corrected_counts_within2ns.assign(kNTimingPtBins, 0.0);

  buf.hists_2d.reserve(kNTimingPtBins + 1);
  buf.profiles.reserve(kNTimingPtBins + 1);
  buf.corrected_hists_2d.reserve(kNTimingPtBins + 1);
  buf.corrected_profiles.reserve(kNTimingPtBins + 1);
  buf.timing_raw_hists.reserve(kNTimingPtBins + 1);
  buf.timing_corrected_hists.reserve(kNTimingPtBins + 1);
  for (int ipt = 0; ipt < kNTimingPtBins; ++ipt) {
    buf.hists_2d.emplace_back(new TH2D(Form("h_sub_jet_emcalfrac_vs_mbd_time_%s_ptbin%d_%s", config.tag.c_str(), ipt, rs),
                                       "",
                                       kNTimingBins2D,
                                       kTimingMin,
                                       kTimingMax,
                                       kNEmcalFracBins,
                                       kEmcalFracMin,
                                       kEmcalFracMax));
    buf.hists_2d.back()->SetDirectory(nullptr);

    buf.profiles.emplace_back(new TProfile(Form("p_sub_jet_mbd_time_vs_emcalfrac_%s_ptbin%d_%s", config.tag.c_str(), ipt, rs),
                                           "",
                                           kNEmcalFracBins,
                                           kEmcalFracMin,
                                           kEmcalFracMax,
                                           kTimingMin,
                                           kTimingMax,
                                           "s"));
    style_profile(buf.profiles.back().get(), kNProfileColors[ipt], kNProfileMarkers[ipt]);

    buf.corrected_hists_2d.emplace_back(new TH2D(Form("h_sub_jet_emcalfrac_vs_mbd_time_corrected_%s_ptbin%d_%s", config.tag.c_str(), ipt, rs),
                                                 "",
                                                 kNTimingBins2D,
                                                 kTimingMin,
                                                 kTimingMax,
                                                 kNEmcalFracBins,
                                                 kEmcalFracMin,
                                                 kEmcalFracMax));
    buf.corrected_hists_2d.back()->SetDirectory(nullptr);

    buf.corrected_profiles.emplace_back(new TProfile(Form("p_sub_jet_mbd_time_corrected_vs_emcalfrac_%s_ptbin%d_%s", config.tag.c_str(), ipt, rs),
                                                     "",
                                                     kNEmcalFracBins,
                                                     kEmcalFracMin,
                                                     kEmcalFracMax,
                                                     kTimingMin,
                                                     kTimingMax,
                                                     "s"));
    style_profile(buf.corrected_profiles.back().get(), kNProfileColors[ipt], kNProfileMarkers[ipt]);

    buf.timing_raw_hists.emplace_back(new TH1D(Form("h_timing_raw_%s_ptbin%d_%s", config.tag.c_str(), ipt, rs),
                                               "",
                                               kNTimingBins1D,
                                               kTimingMin,
                                               kTimingMax));
    buf.timing_raw_hists.back()->SetDirectory(nullptr);

    buf.timing_corrected_hists.emplace_back(new TH1D(Form("h_timing_corrected_%s_ptbin%d_%s", config.tag.c_str(), ipt, rs),
                                                     "",
                                                     kNTimingBins1D,
                                                     kTimingMin,
                                                     kTimingMax));
    buf.timing_corrected_hists.back()->SetDirectory(nullptr);
  }

  buf.hists_2d.emplace_back(new TH2D(
      Form("h_sub_jet_emcalfrac_vs_mbd_time_%s_ptincl_%s", config.tag.c_str(), rs),
      "",
      kNTimingBins2D, kTimingMin, kTimingMax,
      kNEmcalFracBins, kEmcalFracMin, kEmcalFracMax));
  buf.hists_2d.back()->SetDirectory(nullptr);

  buf.profiles.emplace_back(new TProfile(
      Form("p_sub_jet_mbd_time_vs_emcalfrac_%s_ptincl_%s", config.tag.c_str(), rs),
      "",
      kNEmcalFracBins, kEmcalFracMin, kEmcalFracMax,
      kTimingMin, kTimingMax, "s"));
  style_profile(buf.profiles.back().get(), kNProfileColors[0], kNProfileMarkers[0]);

  buf.corrected_hists_2d.emplace_back(new TH2D(
      Form("h_sub_jet_emcalfrac_vs_mbd_time_corrected_%s_ptincl_%s", config.tag.c_str(), rs),
      "",
      kNTimingBins2D, kTimingMin, kTimingMax,
      kNEmcalFracBins, kEmcalFracMin, kEmcalFracMax));
  buf.corrected_hists_2d.back()->SetDirectory(nullptr);

  buf.corrected_profiles.emplace_back(new TProfile(
      Form("p_sub_jet_mbd_time_corrected_vs_emcalfrac_%s_ptincl_%s", config.tag.c_str(), rs),
      "",
      kNEmcalFracBins, kEmcalFracMin, kEmcalFracMax,
      kTimingMin, kTimingMax, "s"));
  style_profile(buf.corrected_profiles.back().get(), kNProfileColors[0], kNProfileMarkers[0]);

  buf.timing_raw_hists.emplace_back(new TH1D(
      Form("h_timing_raw_%s_ptincl_%s", config.tag.c_str(), rs),
      "", kNTimingBins1D, kTimingMin, kTimingMax));
  buf.timing_raw_hists.back()->SetDirectory(nullptr);

  buf.timing_corrected_hists.emplace_back(new TH1D(
      Form("h_timing_corrected_%s_ptincl_%s", config.tag.c_str(), rs),
      "", kNTimingBins1D, kTimingMin, kTimingMax));
  buf.timing_corrected_hists.back()->SetDirectory(nullptr);

  return buf;
}

void draw_corrected_selection_from_buffers(CorrectedSelectionBuffers &buf, const bool isMB)
{
  const SelectionConfig &config = buf.config;
  const int r = buf.r;
  const std::string plot_dir = get_plot_dir(config.tag, isMB);
  ensure_directory(plot_dir);

  for (int ipt = 0; ipt < kNTimingPtBins; ++ipt) {
    std::unique_ptr<TGraphErrors> raw_profile_graph(make_profile_graph_for_2d(buf.profiles[ipt].get()));
    style_profile_graph_red(raw_profile_graph.get());
    draw_2d_plain(buf.hists_2d[ipt].get(), ipt, isMB, config, r, plot_dir, "2d_raw", false);
    draw_2d_with_profile(buf.hists_2d[ipt].get(), raw_profile_graph.get(), ipt, isMB, config, r, plot_dir, "2d_with_profile_raw", false);

    std::unique_ptr<TGraphErrors> corrected_profile_graph(make_profile_graph_for_2d(buf.corrected_profiles[ipt].get()));
    style_profile_graph_red(corrected_profile_graph.get());
    draw_2d_plain(buf.corrected_hists_2d[ipt].get(), ipt, isMB, config, r, plot_dir, "2d_corrected", true);
    draw_2d_with_profile(buf.corrected_hists_2d[ipt].get(), corrected_profile_graph.get(), ipt, isMB, config, r, plot_dir, "2d_with_profile_corrected", true);
  }

  {
    std::unique_ptr<TGraphErrors> raw_profile_graph_incl(make_profile_graph_for_2d(buf.profiles[kNTimingPtBins].get()));
    style_profile_graph_red(raw_profile_graph_incl.get());
    draw_2d_plain(buf.hists_2d[kNTimingPtBins].get(), -1, isMB, config, r, plot_dir, "2d_raw", false);
    draw_2d_with_profile(buf.hists_2d[kNTimingPtBins].get(), raw_profile_graph_incl.get(), -1, isMB, config, r, plot_dir, "2d_with_profile_raw", false);

    std::unique_ptr<TGraphErrors> corrected_profile_graph_incl(make_profile_graph_for_2d(buf.corrected_profiles[kNTimingPtBins].get()));
    style_profile_graph_red(corrected_profile_graph_incl.get());
    draw_2d_plain(buf.corrected_hists_2d[kNTimingPtBins].get(), -1, isMB, config, r, plot_dir, "2d_corrected", true);
    draw_2d_with_profile(buf.corrected_hists_2d[kNTimingPtBins].get(), corrected_profile_graph_incl.get(), -1, isMB, config, r, plot_dir, "2d_with_profile_corrected", true);
  }

  draw_profile_overlay(buf.profiles, isMB, config, r, plot_dir, "profile_overlay_raw");
  draw_profile_overlay(buf.corrected_profiles, isMB, config, r, plot_dir, "profile_overlay_corrected");
  draw_timing_overlay(buf.timing_raw_hists, "timing_raw_overlay_normalized", isMB, config, r, plot_dir, false);
  draw_timing_overlay(buf.timing_corrected_hists, "timing_corrected_fit_overlay_normalized", isMB, config, r, plot_dir, true);
  if (write_efficiency_plot(config)) {
    draw_efficiency_corrected(buf.corrected_counts_within2ns, buf.corrected_counts_total, isMB, config, r, plot_dir);
  }
}

struct CorrectedSelectionGroup {
  SelectionConfig config;
  std::vector<CorrectedSelectionBuffers> per_r;  // size kNR
  std::vector<TF1 *> fit_funcs;                  // size kNR (not owned)
};

void fill_corrected_selections_all(std::vector<CorrectedSelectionGroup> &groups, TTree *tree)
{
  const Long64_t nentries = tree->GetEntries();
  for (Long64_t ientry = 0; ientry < nentries; ++ientry) {
    tree->GetEntry(ientry);
    if (ientry % 100000 == 0) {
      std::cout << "Processing entry " << ientry << " / " << nentries
                << " [fill_corrected_selections_all]" << std::endl;
    }

    if (!PassAnalysisEventCut(vz, mbd_nhits_south, mbd_nhits_north, mbd_charge_sum)) continue;
    if (FindCentBin(centbin) == -1) continue;

    for (int r = 0; r < kNR; ++r) {
      if (nJetsSub[r] <= 0) continue;

      for (int j = 0; j < nJetsSub[r]; ++j) {
        if (std::abs(jet_sub_eta[r][j]) >= jet_eta_cut_r[r]) continue;
        const double pt_corr_jet = ApplyOOInSituJESCorrection(jet_sub_calib_pt[r][j], r);
        const int ptbin = find_timing_ptbin(pt_corr_jet);
        const double timing = jet_sub_mbd_time[r][j];
        const double emcalfrac = jet_sub_emcalfrac[r][j];

        for (auto &group : groups) {
          if (!passes_selection(group.config, r)) continue;
          CorrectedSelectionBuffers &buf = group.per_r[r];
          TF1 *fit_func = group.fit_funcs[r];
          const double timing_shift = fit_func ? fit_func->Eval(emcalfrac) : 0.0;
          const double corrected_timing = timing - timing_shift;

          if (ptbin >= 0) {
            buf.hists_2d[ptbin]->Fill(timing, emcalfrac);
            buf.profiles[ptbin]->Fill(emcalfrac, timing);
            buf.timing_raw_hists[ptbin]->Fill(timing);

            buf.corrected_hists_2d[ptbin]->Fill(corrected_timing, emcalfrac);
            buf.corrected_profiles[ptbin]->Fill(emcalfrac, corrected_timing);
            buf.timing_corrected_hists[ptbin]->Fill(corrected_timing);
            buf.corrected_counts_total[ptbin] += 1.0;
            if (std::abs(corrected_timing) < kSubJetMbdTimeCut) buf.corrected_counts_within2ns[ptbin] += 1.0;
          }
          if (pt_corr_jet > kInclusivePtCut) {
            buf.hists_2d[kNTimingPtBins]->Fill(timing, emcalfrac);
            buf.profiles[kNTimingPtBins]->Fill(emcalfrac, timing);
            buf.timing_raw_hists[kNTimingPtBins]->Fill(timing);

            buf.corrected_hists_2d[kNTimingPtBins]->Fill(corrected_timing, emcalfrac);
            buf.corrected_profiles[kNTimingPtBins]->Fill(emcalfrac, corrected_timing);
            buf.timing_corrected_hists[kNTimingPtBins]->Fill(corrected_timing);
          }
        }
      }
    }
  }
}

void run_corrected_selections(TTree *tree,
                              const std::vector<std::pair<SelectionConfig, std::vector<TF1 *>>> &config_fits,
                              const bool isMB)
{
  std::vector<CorrectedSelectionGroup> groups;
  groups.reserve(config_fits.size());
  for (const auto &cf : config_fits) {
    CorrectedSelectionGroup g;
    g.config = cf.first;
    g.fit_funcs = cf.second;
    g.per_r.reserve(kNR);
    for (int r = 0; r < kNR; ++r) {
      g.per_r.push_back(allocate_corrected_selection_buffers(g.config, r));
    }
    groups.push_back(std::move(g));
  }

  fill_corrected_selections_all(groups, tree);

  for (auto &group : groups) {
    for (int r = 0; r < kNR; ++r) {
      draw_corrected_selection_from_buffers(group.per_r[r], isMB);
    }
  }
}

std::vector<TimingCorrectionContent> derive_and_write_timing_correction(const bool isMB)
{
  std::vector<TimingCorrectionContent> contents;
  std::unique_ptr<TFile> fin(TFile::Open(get_input_path(isMB).c_str(), "READ"));
  if (!fin || fin->IsZombie()) {
    std::cerr << "Cannot open input file: " << get_input_path(isMB) << std::endl;
    return contents;
  }

  TTree *tree = static_cast<TTree *>(fin->Get("tree"));
  if (!tree) {
    std::cerr << "Cannot find tree in input file: " << get_input_path(isMB) << std::endl;
    return contents;
  }

  setup_tree(tree);
  contents = derive_timing_correction_all(tree);
  write_timing_correction_root(contents, isMB);

  const std::string correction_plot_dir = get_plot_dir("dijet1_correction", isMB);
  ensure_directory(correction_plot_dir);
  for (int r = 0; r < kNR; ++r) {
    draw_profile_overlay(contents[r].profiles,
                         isMB,
                         {"dijet1", "Dijet selection", DijetSelectionMode::RequireDijet},
                         r,
                         correction_plot_dir,
                         "fit_source_profile_overlay");
    draw_integrated_profile_fit(contents[r].integrated_profile.get(),
                                contents[r].fit_func.get(),
                                isMB,
                                r,
                                correction_plot_dir,
                                "dijet1_fit_source_integrated_profile_fit");
    draw_timing_overlay(contents[r].timing_raw_hists,
                        "fit_source_timing_raw_overlay_normalized",
                        isMB,
                        {"dijet1", "Dijet selection", DijetSelectionMode::RequireDijet},
                        r,
                        correction_plot_dir,
                        false);
  }

  return contents;
}

void apply_dijet1_timing_correction_all(const bool isMB)
{
  std::vector<std::unique_ptr<TF1>> fit_funcs(kNR);
  {
    std::vector<TimingCorrectionContent> contents = derive_and_write_timing_correction(isMB);
    if (contents.size() != static_cast<size_t>(kNR)) return;
    for (int r = 0; r < kNR; ++r) {
      if (!contents[r].fit_func) return;
      fit_funcs[r] = std::move(contents[r].fit_func);
    }
  }

  std::unique_ptr<TFile> fin(TFile::Open(get_input_path(isMB).c_str(), "READ"));
  if (!fin || fin->IsZombie()) {
    std::cerr << "Cannot open input file: " << get_input_path(isMB) << std::endl;
    return;
  }

  TTree *tree = static_cast<TTree *>(fin->Get("tree"));
  if (!tree) {
    std::cerr << "Cannot find tree in input file: " << get_input_path(isMB) << std::endl;
    return;
  }

  setup_tree(tree);

  std::vector<TF1 *> fit_ptrs(kNR);
  for (int r = 0; r < kNR; ++r) fit_ptrs[r] = fit_funcs[r].get();

  std::vector<std::pair<SelectionConfig, std::vector<TF1 *>>> config_fits;
  config_fits.emplace_back(SelectionConfig{"dijet1", "Dijet selection", DijetSelectionMode::RequireDijet}, fit_ptrs);
  config_fits.emplace_back(SelectionConfig{"dijet0", "No dijet cut", DijetSelectionMode::VetoDijet}, fit_ptrs);
  run_corrected_selections(tree, config_fits, isMB);
}

}  // namespace

void drawSubjetEmcalFracTimingCorrectedAll(bool isMB);
void drawSubjetEmcalFracTimingCorrectedDijet1(bool isMB);
void drawSubjetEmcalFracTimingCorrectedDijet0(bool isMB);

void initialize_style()
{
  gStyle->SetOptStat(0);
  gStyle->SetEndErrorSize(0);
  TH1::SetDefaultSumw2();
}

void deriveSubjetEmcalFracTimingCorrectionDijet1(bool isMB = false)
{
  initialize_style();
  derive_and_write_timing_correction(isMB);
}

void drawSubjetEmcalFracTimingCorrection(bool isMB = false)
{
  initialize_style();
  drawSubjetEmcalFracTimingCorrectedAll(isMB);
}

void drawSubjetEmcalFracTimingCorrectedAll(bool isMB = false)
{
  initialize_style();
  apply_dijet1_timing_correction_all(isMB);
}

void drawSubjetEmcalFracTimingCorrectedDijet1(bool isMB = false)
{
  initialize_style();

  std::vector<std::unique_ptr<TF1>> fit_funcs(kNR);
  {
    std::vector<TimingCorrectionContent> contents = derive_and_write_timing_correction(isMB);
    if (contents.size() != static_cast<size_t>(kNR)) return;
    for (int r = 0; r < kNR; ++r) {
      if (!contents[r].fit_func) return;
      fit_funcs[r] = std::move(contents[r].fit_func);
    }
  }

  std::unique_ptr<TFile> fin(TFile::Open(get_input_path(isMB).c_str(), "READ"));
  if (!fin || fin->IsZombie()) {
    std::cerr << "Cannot open input file: " << get_input_path(isMB) << std::endl;
    return;
  }

  TTree *tree = static_cast<TTree *>(fin->Get("tree"));
  if (!tree) {
    std::cerr << "Cannot find tree in input file: " << get_input_path(isMB) << std::endl;
    return;
  }

  setup_tree(tree);
  std::vector<TF1 *> fit_ptrs(kNR);
  for (int r = 0; r < kNR; ++r) fit_ptrs[r] = fit_funcs[r].get();
  std::vector<std::pair<SelectionConfig, std::vector<TF1 *>>> config_fits;
  config_fits.emplace_back(SelectionConfig{"dijet1", "Dijet selection", DijetSelectionMode::RequireDijet}, fit_ptrs);
  run_corrected_selections(tree, config_fits, isMB);
}

void drawSubjetEmcalFracTimingCorrectedDijet0(bool isMB = false)
{
  initialize_style();

  std::vector<std::unique_ptr<TF1>> fit_funcs(kNR);
  {
    std::vector<TimingCorrectionContent> contents = derive_and_write_timing_correction(isMB);
    if (contents.size() != static_cast<size_t>(kNR)) return;
    for (int r = 0; r < kNR; ++r) {
      if (!contents[r].fit_func) return;
      fit_funcs[r] = std::move(contents[r].fit_func);
    }
  }

  std::unique_ptr<TFile> fin(TFile::Open(get_input_path(isMB).c_str(), "READ"));
  if (!fin || fin->IsZombie()) {
    std::cerr << "Cannot open input file: " << get_input_path(isMB) << std::endl;
    return;
  }

  TTree *tree = static_cast<TTree *>(fin->Get("tree"));
  if (!tree) {
    std::cerr << "Cannot find tree in input file: " << get_input_path(isMB) << std::endl;
    return;
  }

  setup_tree(tree);
  std::vector<TF1 *> fit_ptrs(kNR);
  for (int r = 0; r < kNR; ++r) fit_ptrs[r] = fit_funcs[r].get();
  std::vector<std::pair<SelectionConfig, std::vector<TF1 *>>> config_fits;
  config_fits.emplace_back(SelectionConfig{"dijet0", "Non-dijet selection", DijetSelectionMode::VetoDijet}, fit_ptrs);
  run_corrected_selections(tree, config_fits, isMB);
}

void drawSubjetEmcalFracVsTimingProfileDijet1(bool isMB = false)
{
  drawSubjetEmcalFracTimingCorrectedDijet1(isMB);
}

void drawSubjetEmcalFracVsTimingProfileDijet0(bool isMB = false)
{
  drawSubjetEmcalFracTimingCorrectedDijet0(isMB);
}
