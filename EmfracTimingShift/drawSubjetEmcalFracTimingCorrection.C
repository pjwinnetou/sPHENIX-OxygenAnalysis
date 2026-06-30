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

bool event_has_accepted_jet()
{
  for (int j = 0; j < nJets; ++j) {
    return true;
  }
  return false;
}

bool passes_selection(const SelectionConfig &config)
{
  if (config.dijet_mode == DijetSelectionMode::RequireDijet) return isdijet;
  if (config.dijet_mode == DijetSelectionMode::VetoDijet) return !isdijet;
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

void draw_text_block(const int ptbin, const SelectionConfig &config)
{
  double xpos = 0.64;
  double ypos = 0.89;
  double ydiff = 0.06;
  drawText("#bf{#it{sPHENIX}} Internal", xpos, ypos, 1, 18);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", xpos, ypos - ydiff, 1, 18);
  drawText("|v_{z}| < 60 cm", xpos, ypos - 2 * ydiff, 1, 14);
  drawText(Form("|#eta^{jet}| < %.1f", jet_eta_cut), xpos, ypos - 3 * ydiff, 1, 14);
  if (ptbin < 0) {
    drawText(Form("p_{T}^{jet} > %.0f GeV", kInclusivePtCut),
             xpos, ypos - 4 * ydiff, 1, 14);
  } else {
    drawText(Form("%.0f < p_{T}^{jet} < %.0f GeV",
                  kTimingPtBins[ptbin], kTimingPtBins[ptbin + 1]),
             xpos, ypos - 4 * ydiff, 1, 14);
  }
  drawText(config.display_label.c_str(), xpos, ypos - 5 * ydiff, 1, 14);
}

void setup_tree(TTree *tree)
{
  jettreesetup(tree, false);
  tree->SetBranchStatus("*", 0);
  const std::vector<const char *> needed_branches = {
      "vz",
      "mbd_charge_sum",
      "mbd_nhits_south",
      "mbd_nhits_north",
      "nJets",
      "nJetsSub",
      "jet_sub_eta",
      "jet_sub_mbd_time",
      "jet_sub_calib_pt",
      "jet_sub_emcalfrac",
      "isdijet"};
  for (const char *branch_name : needed_branches) {
    if (tree->GetBranch(branch_name)) tree->SetBranchStatus(branch_name, 1);
  }
}

void fill_common_objects(const SelectionConfig &config,
                         std::vector<std::unique_ptr<TH2D>> &hists_2d,
                         std::vector<std::unique_ptr<TProfile>> &profiles,
                         std::vector<std::unique_ptr<TH1D>> &timing_raw_hists,
                         TProfile *integrated_profile,
                         TTree *tree)
{
  const Long64_t nentries = tree->GetEntries();
  for (Long64_t ientry = 0; ientry < nentries; ++ientry) {
    tree->GetEntry(ientry);
    if (ientry % 100000 == 0) {
      std::cout << "Processing entry " << ientry << " / " << nentries << " for " << config.tag << std::endl;
    }

    if (!PassAnalysisEventCut(vz, mbd_nhits_south, mbd_nhits_north, mbd_charge_sum)) continue;
    if (FindCentBin(mbd_charge_sum) == -1) continue;
    if (!event_has_accepted_jet()) continue;
    if (!passes_selection(config)) continue;

    for (int j = 0; j < nJetsSub; ++j) {
      if (std::abs(jet_sub_eta[j]) >= jet_eta_cut) continue;
      const double pt_corr = ApplyOOInSituJESCorrection(jet_sub_calib_pt[j]);
      const int ptbin = find_timing_ptbin(pt_corr);
      const double timing = jet_sub_mbd_time[j];
      const double emcalfrac = jet_sub_emcalfrac[j];
      if (ptbin >= 0) {
        hists_2d[ptbin]->Fill(timing, emcalfrac);
        profiles[ptbin]->Fill(emcalfrac, timing);
        timing_raw_hists[ptbin]->Fill(timing);
        if (integrated_profile) integrated_profile->Fill(emcalfrac, timing);
      }
      // Inclusive bin (pT > kInclusivePtCut) appended at index kNTimingPtBins
      if (pt_corr > kInclusivePtCut &&
          static_cast<int>(hists_2d.size()) > kNTimingPtBins) {
        hists_2d[kNTimingPtBins]->Fill(timing, emcalfrac);
        profiles[kNTimingPtBins]->Fill(emcalfrac, timing);
        timing_raw_hists[kNTimingPtBins]->Fill(timing);
      }
    }
  }
}

TimingCorrectionContent derive_timing_correction(TTree *tree)
{
  const SelectionConfig correction_config = {"dijet1", "Dijet selection", DijetSelectionMode::RequireDijet};

  TimingCorrectionContent content;
  content.integrated_profile.reset(new TProfile("p_sub_jet_mbd_time_vs_emcalfrac_dijet1_integrated",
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
    content.hists_2d.emplace_back(new TH2D(Form("h_sub_jet_emcalfrac_vs_mbd_time_dijet1_ptbin%d", ipt),
                                           "",
                                           kNTimingBins2D,
                                           kTimingMin,
                                           kTimingMax,
                                           kNEmcalFracBins,
                                           kEmcalFracMin,
                                           kEmcalFracMax));
    content.hists_2d.back()->SetDirectory(nullptr);

    content.profiles.emplace_back(new TProfile(Form("p_sub_jet_mbd_time_vs_emcalfrac_dijet1_ptbin%d", ipt),
                                               "",
                                               kNEmcalFracBins,
                                               kEmcalFracMin,
                                               kEmcalFracMax,
                                               kTimingMin,
                                               kTimingMax,
                                               "s"));
    style_profile(content.profiles.back().get(), kNProfileColors[ipt], kNProfileMarkers[ipt]);

    content.timing_raw_hists.emplace_back(new TH1D(Form("h_timing_raw_dijet1_ptbin%d", ipt),
                                                   "",
                                                   kNTimingBins1D,
                                                   kTimingMin,
                                                   kTimingMax));
    content.timing_raw_hists.back()->SetDirectory(nullptr);
  }

  fill_common_objects(correction_config,
                      content.hists_2d,
                      content.profiles,
                      content.timing_raw_hists,
                      content.integrated_profile.get(),
                      tree);

  content.fit_func.reset(new TF1("f_timing_shift_dijet1", "pol3", kEmcalFracMin, kEmcalFracMax));
  content.fit_func->SetLineColor(kRed + 1);
  content.fit_func->SetLineWidth(3);
  content.integrated_profile->Fit(content.fit_func.get(), "RQ0");
  content.fit_func->SetRange(kFitEvalMin, kFitEvalMax);

  std::vector<double> corrected_counts_total(kNTimingPtBins, 0.0);
  std::vector<double> corrected_counts_within2ns(kNTimingPtBins, 0.0);
  std::vector<double> corrected_counts_bkgsys(kNTimingPtBins, 0.0);
  const Long64_t nentries = tree->GetEntries();
  for (Long64_t ientry = 0; ientry < nentries; ++ientry) {
    tree->GetEntry(ientry);

    if (!PassAnalysisEventCut(vz, mbd_nhits_south, mbd_nhits_north, mbd_charge_sum)) continue;
    if (FindCentBin(mbd_charge_sum) == -1) continue;
    if (!event_has_accepted_jet()) continue;
    if (!passes_selection(correction_config)) continue;

    for (int j = 0; j < nJetsSub; ++j) {
      if (std::abs(jet_sub_eta[j]) >= jet_eta_cut) continue;
      const int ptbin = find_timing_ptbin(ApplyOOInSituJESCorrection(jet_sub_calib_pt[j]));
      if (ptbin < 0) continue;

      const double timing_shift = content.fit_func ? content.fit_func->Eval(jet_sub_emcalfrac[j]) : 0.0;
      const double corrected_timing = jet_sub_mbd_time[j] - timing_shift;
      corrected_counts_total[ptbin] += 1.0;
      if (std::abs(corrected_timing) < kSubJetMbdTimeCut) corrected_counts_within2ns[ptbin] += 1.0;
      if (std::abs(corrected_timing) < kSubJetMbdTimeCutBkgSys) corrected_counts_bkgsys[ptbin] += 1.0;
    }
  }

  content.efficiency_corrected_hist.reset(
      new TH1D("h_efficiency_corrected_within_2ns_dijet1", "", kNTimingPtBins, kTimingPtBins));
  content.efficiency_corrected_hist->SetDirectory(nullptr);
  content.efficiency_corrected_hist->SetStats(0);
  content.efficiency_corrected_hist_bkgsys.reset(
      new TH1D("h_efficiency_corrected_bkgsys_dijet1", "", kNTimingPtBins, kTimingPtBins));
  content.efficiency_corrected_hist_bkgsys->SetDirectory(nullptr);
  content.efficiency_corrected_hist_bkgsys->SetStats(0);
  for (int ipt = 0; ipt < kNTimingPtBins; ++ipt) {
    const double denom = corrected_counts_total[ipt];
    const double numer = corrected_counts_within2ns[ipt];
    const double fraction = denom > 0.0 ? numer / denom : 0.0;
    const double error = denom > 0.0 ? std::sqrt(fraction * (1.0 - fraction) / denom) : 0.0;
    content.efficiency_corrected_hist->SetBinContent(ipt + 1, fraction);
    content.efficiency_corrected_hist->SetBinError(ipt + 1, error);

    const double numer_bkgsys = corrected_counts_bkgsys[ipt];
    const double fraction_bkgsys = denom > 0.0 ? numer_bkgsys / denom : 0.0;
    const double error_bkgsys = denom > 0.0 ? std::sqrt(fraction_bkgsys * (1.0 - fraction_bkgsys) / denom) : 0.0;
    content.efficiency_corrected_hist_bkgsys->SetBinContent(ipt + 1, fraction_bkgsys);
    content.efficiency_corrected_hist_bkgsys->SetBinError(ipt + 1, error_bkgsys);
  }

  return content;
}

void write_timing_correction_root(const TimingCorrectionContent &content, const bool isMB)
{
  const std::string output_path = get_correction_root_path(isMB);
  TFile fout(output_path.c_str(), "RECREATE");
  if (fout.IsZombie()) {
    std::cerr << "Cannot create correction file: " << output_path << std::endl;
    return;
  }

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

std::unique_ptr<TF1> load_timing_correction_fit(const bool isMB)
{
  const std::string correction_path = get_correction_root_path(isMB);
  std::unique_ptr<TFile> fin(TFile::Open(correction_path.c_str(), "READ"));
  if (!fin || fin->IsZombie()) {
    std::cerr << "Cannot open correction file: " << correction_path << std::endl;
    return nullptr;
  }

  TF1 *fit = dynamic_cast<TF1 *>(fin->Get("f_timing_shift_dijet1"));
  if (!fit) {
    std::cerr << "Cannot find f_timing_shift_dijet1 in " << correction_path << std::endl;
    return nullptr;
  }

  std::unique_ptr<TF1> fit_clone(static_cast<TF1 *>(fit->Clone("f_timing_shift_dijet1_loaded")));
  fit_clone->SetRange(kFitEvalMin, kFitEvalMax);
  return fit_clone;
}

void draw_2d_plain(TH2D *hist,
                   const int ptbin,
                   const bool isMB,
                   const SelectionConfig &config,
                   const std::string &plot_dir,
                   const std::string &canvas_tag,
                   const bool is_corrected = false)
{
  const std::string ptbin_str =
      (ptbin < 0) ? std::string("ptincl") : Form("ptbin%d", ptbin);
  const std::string canvas_name =
      Form("c_sub_jet_emcalfrac_vs_mbd_time_%s_%s_%s_isMB%d",
           config.tag.c_str(),
           canvas_tag.c_str(),
           ptbin_str.c_str(),
           isMB ? 1 : 0);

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

  draw_text_block(ptbin, config);

  canvas.SaveAs(Form("%s/%s.pdf", plot_dir.c_str(), canvas_name.c_str()));
}

void draw_2d_with_profile(TH2D *hist,
                          TGraphErrors *profile_graph,
                          const int ptbin,
                          const bool isMB,
                          const SelectionConfig &config,
                          const std::string &plot_dir,
                          const std::string &canvas_tag,
                          const bool is_corrected = false)
{
  const std::string ptbin_str =
      (ptbin < 0) ? std::string("ptincl") : Form("ptbin%d", ptbin);
  const std::string canvas_name =
      Form("c_sub_jet_emcalfrac_vs_mbd_time_%s_%s_%s_isMB%d",
           config.tag.c_str(),
           canvas_tag.c_str(),
           ptbin_str.c_str(),
           isMB ? 1 : 0);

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

  draw_text_block(ptbin, config);

  canvas.SaveAs(Form("%s/%s.pdf", plot_dir.c_str(), canvas_name.c_str()));
}

void draw_profile_overlay(const std::vector<std::unique_ptr<TProfile>> &profiles,
                          const bool isMB,
                          const SelectionConfig &config,
                          const std::string &plot_dir,
                          const std::string &canvas_tag = "profile_overlay")
{
  const std::string canvas_name =
      Form("c_sub_jet_emcalfrac_vs_mbd_time_%s_%s_isMB%d",
           config.tag.c_str(),
           canvas_tag.c_str(),
           isMB ? 1 : 0);

  TCanvas canvas(canvas_name.c_str(), "", 760, 620);
  canvas.cd();
  canvas.SetTicks(1, 1);
  canvas.SetLeftMargin(0.13);
  canvas.SetRightMargin(0.04);
  canvas.SetTopMargin(0.06);
  canvas.SetBottomMargin(0.11);

  TH1D *frame = new TH1D("h_profile_overlay_frame", "", kNEmcalFracBins, kEmcalFracMin, kEmcalFracMax);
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
  drawText(Form("|#eta^{jet}| < %.1f", jet_eta_cut), xpos, ypos - 3 * ydiff, 1, 14);
  drawText("p_{T}^{jet} > 19 GeV", xpos, ypos - 4 * ydiff, 1, 14);
  drawText(config.display_label.c_str(), xpos, ypos - 5 * ydiff, 1, 14);
  canvas.SaveAs(Form("%s/%s.pdf", plot_dir.c_str(), canvas_name.c_str()));

  delete frame;
}

void draw_integrated_profile_fit(TProfile *profile,
                                 TF1 *fit_func,
                                 const bool isMB,
                                 const std::string &plot_dir,
                                 const std::string &canvas_tag)
{
  const std::string canvas_name =
      Form("c_sub_jet_emcalfrac_vs_mbd_time_%s_isMB%d", canvas_tag.c_str(), isMB ? 1 : 0);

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
  drawText(Form("|#eta^{jet}| < %.1f", jet_eta_cut), xpos, ypos - 3 * ydiff, 1, 14);
  drawText("p_{T}^{jet} > 19 GeV", xpos, ypos - 4 * ydiff, 1, 14);
  drawText("Dijet selection", xpos, ypos - 5 * ydiff, 1, 14);
  solidLine(0, 0, 1, 0, kBlue + 1, 2);

  canvas.SaveAs(Form("%s/%s.pdf", plot_dir.c_str(), canvas_name.c_str()));
}

void draw_timing_overlay(const std::vector<std::unique_ptr<TH1D>> &hists,
                         const std::string &tag,
                         const bool isMB,
                         const SelectionConfig &config,
                         const std::string &plot_dir,
                         const bool iscorr = false)
{
  const std::string canvas_name =
      Form("c_sub_jet_mbd_time_%s_%s_isMB%d", config.tag.c_str(), tag.c_str(), isMB ? 1 : 0);

  TCanvas canvas(canvas_name.c_str(), "", 760, 620);
  canvas.cd();
  canvas.SetTicks(1, 1);
  canvas.SetLeftMargin(0.13);
  canvas.SetRightMargin(0.05);
  canvas.SetTopMargin(0.06);
  canvas.SetBottomMargin(0.11);

  TH1D *frame = new TH1D(Form("h_%s_frame_%s", tag.c_str(), config.tag.c_str()), "", 200, -20.0, 20.0);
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
  drawText(Form("|#eta^{jet}| < %.1f", jet_eta_cut), xpos, ypos - 3 * ydiff, 1, 14);
  drawText("p_{T}^{jet} > 19 GeV", xpos, ypos - 4 * ydiff, 1, 14);
  drawText(config.display_label.c_str(), xpos, ypos - 5 * ydiff, 1, 14);
  if (iscorr) drawText("t_{corr} applied", xpos, ypos - 6 * ydiff, 1, 14);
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
                               const std::string &plot_dir)
{
  TH1D *hist = new TH1D(Form("h_efficiency_corrected_within_2ns_%s", config.tag.c_str()), "", kNTimingPtBins, kTimingPtBins);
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
      Form("c_sub_jet_mbd_time_%s_efficiency_corrected_isMB%d", config.tag.c_str(), isMB ? 1 : 0);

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
  drawText(Form("|#eta^{jet}| < %.1f", jet_eta_cut), xpos, ypos - 3 * ydiff, 1, 17);
  xpos -=0.16;
  ypos += 0.15;
  drawText("|t^{jet-mbd}_{corr}| < 2 ns", xpos, ypos - 4 * ydiff, 1, 17);
  drawText(config.display_label.c_str(), xpos, ypos - 5 * ydiff, 1, 17);
  canvas.SaveAs(Form("%s/%s.pdf", plot_dir.c_str(), canvas_name.c_str()));

  delete hist;
}

void draw_corrected_selection(TTree *tree, TF1 *fit_func, const SelectionConfig &config, const bool isMB)
{
  const std::string plot_dir = get_plot_dir(config.tag, isMB);
  ensure_directory(plot_dir);

  std::vector<std::unique_ptr<TH2D>> hists_2d;
  std::vector<std::unique_ptr<TProfile>> profiles;
  std::vector<std::unique_ptr<TH2D>> corrected_hists_2d;
  std::vector<std::unique_ptr<TProfile>> corrected_profiles;
  std::vector<std::unique_ptr<TH1D>> timing_raw_hists;
  std::vector<std::unique_ptr<TH1D>> timing_corrected_hists;
  std::vector<double> corrected_counts_total(kNTimingPtBins, 0.0);
  std::vector<double> corrected_counts_within2ns(kNTimingPtBins, 0.0);

  hists_2d.reserve(kNTimingPtBins);
  profiles.reserve(kNTimingPtBins);
  corrected_hists_2d.reserve(kNTimingPtBins);
  corrected_profiles.reserve(kNTimingPtBins);
  timing_raw_hists.reserve(kNTimingPtBins);
  timing_corrected_hists.reserve(kNTimingPtBins);
  for (int ipt = 0; ipt < kNTimingPtBins; ++ipt) {
    hists_2d.emplace_back(new TH2D(Form("h_sub_jet_emcalfrac_vs_mbd_time_%s_ptbin%d", config.tag.c_str(), ipt),
                                   "",
                                   kNTimingBins2D,
                                   kTimingMin,
                                   kTimingMax,
                                   kNEmcalFracBins,
                                   kEmcalFracMin,
                                   kEmcalFracMax));
    hists_2d.back()->SetDirectory(nullptr);

    profiles.emplace_back(new TProfile(Form("p_sub_jet_mbd_time_vs_emcalfrac_%s_ptbin%d", config.tag.c_str(), ipt),
                                       "",
                                       kNEmcalFracBins,
                                       kEmcalFracMin,
                                       kEmcalFracMax,
                                       kTimingMin,
                                       kTimingMax,
                                       "s"));
    style_profile(profiles.back().get(), kNProfileColors[ipt], kNProfileMarkers[ipt]);

    corrected_hists_2d.emplace_back(new TH2D(Form("h_sub_jet_emcalfrac_vs_mbd_time_corrected_%s_ptbin%d", config.tag.c_str(), ipt),
                                             "",
                                             kNTimingBins2D,
                                             kTimingMin,
                                             kTimingMax,
                                             kNEmcalFracBins,
                                             kEmcalFracMin,
                                             kEmcalFracMax));
    corrected_hists_2d.back()->SetDirectory(nullptr);

    corrected_profiles.emplace_back(new TProfile(Form("p_sub_jet_mbd_time_corrected_vs_emcalfrac_%s_ptbin%d", config.tag.c_str(), ipt),
                                                 "",
                                                 kNEmcalFracBins,
                                                 kEmcalFracMin,
                                                 kEmcalFracMax,
                                                 kTimingMin,
                                                 kTimingMax,
                                                 "s"));
    style_profile(corrected_profiles.back().get(), kNProfileColors[ipt], kNProfileMarkers[ipt]);

    timing_raw_hists.emplace_back(new TH1D(Form("h_timing_raw_%s_ptbin%d", config.tag.c_str(), ipt),
                                           "",
                                           kNTimingBins1D,
                                           kTimingMin,
                                           kTimingMax));
    timing_raw_hists.back()->SetDirectory(nullptr);

    timing_corrected_hists.emplace_back(new TH1D(Form("h_timing_corrected_%s_ptbin%d", config.tag.c_str(), ipt),
                                                 "",
                                                 kNTimingBins1D,
                                                 kTimingMin,
                                                 kTimingMax));
    timing_corrected_hists.back()->SetDirectory(nullptr);
  }

  // Inclusive (pT > kInclusivePtCut) hists: appended at index kNTimingPtBins
  hists_2d.emplace_back(new TH2D(
      Form("h_sub_jet_emcalfrac_vs_mbd_time_%s_ptincl", config.tag.c_str()),
      "",
      kNTimingBins2D, kTimingMin, kTimingMax,
      kNEmcalFracBins, kEmcalFracMin, kEmcalFracMax));
  hists_2d.back()->SetDirectory(nullptr);

  profiles.emplace_back(new TProfile(
      Form("p_sub_jet_mbd_time_vs_emcalfrac_%s_ptincl", config.tag.c_str()),
      "",
      kNEmcalFracBins, kEmcalFracMin, kEmcalFracMax,
      kTimingMin, kTimingMax, "s"));
  style_profile(profiles.back().get(), kNProfileColors[0], kNProfileMarkers[0]);

  corrected_hists_2d.emplace_back(new TH2D(
      Form("h_sub_jet_emcalfrac_vs_mbd_time_corrected_%s_ptincl", config.tag.c_str()),
      "",
      kNTimingBins2D, kTimingMin, kTimingMax,
      kNEmcalFracBins, kEmcalFracMin, kEmcalFracMax));
  corrected_hists_2d.back()->SetDirectory(nullptr);

  corrected_profiles.emplace_back(new TProfile(
      Form("p_sub_jet_mbd_time_corrected_vs_emcalfrac_%s_ptincl", config.tag.c_str()),
      "",
      kNEmcalFracBins, kEmcalFracMin, kEmcalFracMax,
      kTimingMin, kTimingMax, "s"));
  style_profile(corrected_profiles.back().get(), kNProfileColors[0], kNProfileMarkers[0]);

  timing_raw_hists.emplace_back(new TH1D(
      Form("h_timing_raw_%s_ptincl", config.tag.c_str()),
      "", kNTimingBins1D, kTimingMin, kTimingMax));
  timing_raw_hists.back()->SetDirectory(nullptr);

  timing_corrected_hists.emplace_back(new TH1D(
      Form("h_timing_corrected_%s_ptincl", config.tag.c_str()),
      "", kNTimingBins1D, kTimingMin, kTimingMax));
  timing_corrected_hists.back()->SetDirectory(nullptr);

  fill_common_objects(config, hists_2d, profiles, timing_raw_hists, nullptr, tree);

  const Long64_t nentries = tree->GetEntries();
  for (Long64_t ientry = 0; ientry < nentries; ++ientry) {
    tree->GetEntry(ientry);

    if (!PassAnalysisEventCut(vz, mbd_nhits_south, mbd_nhits_north, mbd_charge_sum)) continue;
    if (FindCentBin(mbd_charge_sum) == -1) continue;
    if (!event_has_accepted_jet()) continue;
    if (!passes_selection(config)) continue;

    for (int j = 0; j < nJetsSub; ++j) {
      if (std::abs(jet_sub_eta[j]) >= jet_eta_cut) continue;
      const double pt_corr_jet = ApplyOOInSituJESCorrection(jet_sub_calib_pt[j]);
      const int ptbin = find_timing_ptbin(pt_corr_jet);
      const double timing = jet_sub_mbd_time[j];
      const double emcalfrac = jet_sub_emcalfrac[j];
      const double timing_shift = fit_func ? fit_func->Eval(emcalfrac) : 0.0;
      const double corrected_timing = timing - timing_shift;
      if (ptbin >= 0) {
        corrected_hists_2d[ptbin]->Fill(corrected_timing, emcalfrac);
        corrected_profiles[ptbin]->Fill(emcalfrac, corrected_timing);
        timing_corrected_hists[ptbin]->Fill(corrected_timing);
        corrected_counts_total[ptbin] += 1.0;
        if (std::abs(corrected_timing) < kSubJetMbdTimeCut) corrected_counts_within2ns[ptbin] += 1.0;
      }
      if (pt_corr_jet > kInclusivePtCut) {
        corrected_hists_2d[kNTimingPtBins]->Fill(corrected_timing, emcalfrac);
        corrected_profiles[kNTimingPtBins]->Fill(emcalfrac, corrected_timing);
        timing_corrected_hists[kNTimingPtBins]->Fill(corrected_timing);
      }
    }
  }

  for (int ipt = 0; ipt < kNTimingPtBins; ++ipt) {
    std::unique_ptr<TGraphErrors> raw_profile_graph(make_profile_graph_for_2d(profiles[ipt].get()));
    style_profile_graph_red(raw_profile_graph.get());
    draw_2d_plain(hists_2d[ipt].get(), ipt, isMB, config, plot_dir, "2d_raw", false);
    draw_2d_with_profile(hists_2d[ipt].get(), raw_profile_graph.get(), ipt, isMB, config, plot_dir, "2d_with_profile_raw", false);

    std::unique_ptr<TGraphErrors> corrected_profile_graph(make_profile_graph_for_2d(corrected_profiles[ipt].get()));
    style_profile_graph_red(corrected_profile_graph.get());
    draw_2d_plain(corrected_hists_2d[ipt].get(), ipt, isMB, config, plot_dir, "2d_corrected", true);
    draw_2d_with_profile(corrected_hists_2d[ipt].get(), corrected_profile_graph.get(), ipt, isMB, config, plot_dir, "2d_with_profile_corrected", true);
  }

  // Inclusive (pT > kInclusivePtCut): draw with sentinel ptbin = -1
  {
    std::unique_ptr<TGraphErrors> raw_profile_graph_incl(make_profile_graph_for_2d(profiles[kNTimingPtBins].get()));
    style_profile_graph_red(raw_profile_graph_incl.get());
    draw_2d_plain(hists_2d[kNTimingPtBins].get(), -1, isMB, config, plot_dir, "2d_raw", false);
    draw_2d_with_profile(hists_2d[kNTimingPtBins].get(), raw_profile_graph_incl.get(), -1, isMB, config, plot_dir, "2d_with_profile_raw", false);

    std::unique_ptr<TGraphErrors> corrected_profile_graph_incl(make_profile_graph_for_2d(corrected_profiles[kNTimingPtBins].get()));
    style_profile_graph_red(corrected_profile_graph_incl.get());
    draw_2d_plain(corrected_hists_2d[kNTimingPtBins].get(), -1, isMB, config, plot_dir, "2d_corrected", true);
    draw_2d_with_profile(corrected_hists_2d[kNTimingPtBins].get(), corrected_profile_graph_incl.get(), -1, isMB, config, plot_dir, "2d_with_profile_corrected", true);
  }

  draw_profile_overlay(profiles, isMB, config, plot_dir, "profile_overlay_raw");
  draw_profile_overlay(corrected_profiles, isMB, config, plot_dir, "profile_overlay_corrected");
  draw_timing_overlay(timing_raw_hists, "timing_raw_overlay_normalized", isMB, config, plot_dir, false);
  draw_timing_overlay(timing_corrected_hists, "timing_corrected_fit_overlay_normalized", isMB, config, plot_dir, true);
  if (write_efficiency_plot(config)) {
    draw_efficiency_corrected(corrected_counts_within2ns, corrected_counts_total, isMB, config, plot_dir);
  }
}

TimingCorrectionContent derive_and_write_timing_correction(const bool isMB)
{
  std::unique_ptr<TFile> fin(TFile::Open(get_input_path(isMB).c_str(), "READ"));
  if (!fin || fin->IsZombie()) {
    std::cerr << "Cannot open input file: " << get_input_path(isMB) << std::endl;
    return TimingCorrectionContent{};
  }

  TTree *tree = static_cast<TTree *>(fin->Get("tree"));
  if (!tree) {
    std::cerr << "Cannot find tree in input file: " << get_input_path(isMB) << std::endl;
    return TimingCorrectionContent{};
  }

  setup_tree(tree);
  TimingCorrectionContent content = derive_timing_correction(tree);
  write_timing_correction_root(content, isMB);

  const std::string correction_plot_dir = get_plot_dir("dijet1_correction", isMB);
  ensure_directory(correction_plot_dir);
  draw_profile_overlay(content.profiles,
                       isMB,
                       {"dijet1", "Dijet selection", DijetSelectionMode::RequireDijet},
                       correction_plot_dir,
                       "fit_source_profile_overlay");
  draw_integrated_profile_fit(content.integrated_profile.get(),
                              content.fit_func.get(),
                              isMB,
                              correction_plot_dir,
                              "dijet1_fit_source_integrated_profile_fit");
  draw_timing_overlay(content.timing_raw_hists,
                      "fit_source_timing_raw_overlay_normalized",
                      isMB,
                      {"dijet1", "Dijet selection", DijetSelectionMode::RequireDijet},
                      correction_plot_dir,
                      false);

  return content;
}

void apply_dijet1_timing_correction_all(const bool isMB)
{
  auto fit_func = load_timing_correction_fit(isMB);
  if (!fit_func) {
    TimingCorrectionContent content = derive_and_write_timing_correction(isMB);
    if (!content.fit_func) return;
    fit_func = std::move(content.fit_func);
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

  draw_corrected_selection(tree,
                           fit_func.get(),
                           {"dijet1", "Dijet selection", DijetSelectionMode::RequireDijet},
                           isMB);
  draw_corrected_selection(tree,
                           fit_func.get(),
                           {"dijet0", "No dijet cut", DijetSelectionMode::VetoDijet},
                           isMB);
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

  auto fit_func = load_timing_correction_fit(isMB);
  if (!fit_func) {
    TimingCorrectionContent content = derive_and_write_timing_correction(isMB);
    if (!content.fit_func) return;
    fit_func = std::move(content.fit_func);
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
  draw_corrected_selection(tree,
                           fit_func.get(),
                           {"dijet1", "Dijet selection", DijetSelectionMode::RequireDijet},
                           isMB);
}

void drawSubjetEmcalFracTimingCorrectedDijet0(bool isMB = false)
{
  initialize_style();

  auto fit_func = load_timing_correction_fit(isMB);
  if (!fit_func) {
    TimingCorrectionContent content = derive_and_write_timing_correction(isMB);
    if (!content.fit_func) return;
    fit_func = std::move(content.fit_func);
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
  draw_corrected_selection(tree,
                           fit_func.get(),
                           {"dijet0", "Non-dijet selection", DijetSelectionMode::VetoDijet},
                           isMB);
}

void drawSubjetEmcalFracVsTimingProfileDijet1(bool isMB = false)
{
  drawSubjetEmcalFracTimingCorrectedDijet1(isMB);
}

void drawSubjetEmcalFracVsTimingProfileDijet0(bool isMB = false)
{
  drawSubjetEmcalFracTimingCorrectedDijet0(isMB);
}
