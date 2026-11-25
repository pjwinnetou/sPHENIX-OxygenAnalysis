#include "TCanvas.h"
#include "TFile.h"
#include "TF1.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TTree.h"

#include <cmath>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "../Headers/analysiscuts.h"
#include "../Headers/basicplotutils.h"
#include "../Headers/jettreesetup.h"

namespace {

constexpr int kNDtBins = 120;
constexpr double kDtMin = -30.0;
constexpr double kDtMax = 30.0;

constexpr int kNTBins = 200;
constexpr double kTMin = -40.0;
constexpr double kTMax = 40.0;

constexpr double kInclusivePtCut = 16.0;

constexpr double kMbdMeanTimeCut = 3.0;
constexpr double kMbdMeanTimeCutTight = 1.0;

constexpr double kVzCutTight = 5.0;
constexpr double kEtaCutTight = 0.2;

constexpr double kDEtaSplit = 0.2;
constexpr double kEtaLeadSubleadCut = 0.2;

constexpr double kDEtaV2Lo = 0.1;
constexpr double kDEtaV2Hi = 0.3;

constexpr double kDtCutLine = 3.0;

double *get_ptbins(bool isMB)
{
  return isMB ? ptbinjet_calib_MBtrig : ptbinjet_calib_jettrig;
}

int get_n_ptbins(bool isMB)
{
  return isMB ? n_ptbinjet_MBtrig_calib : n_ptbinjet_jettrig_calib;
}

std::string get_trigger_string(bool isMB) { return isMB ? "MB" : "jet12"; }

std::string get_input_path(bool isMB)
{
  return Form("../Skimmer/outree_skimjet_data_trigger_%s_merged.root",
              get_trigger_string(isMB).c_str());
}

std::string get_correction_root_path(bool isMB)
{
  return Form("subjet_emcalfrac_timing_correction_dijet1_%s.root",
              get_trigger_string(isMB).c_str());
}

std::string get_plot_dir(bool isMB)
{
  return Form("dijet1_%s", get_trigger_string(isMB).c_str());
}

int find_timing_ptbin(double pt, bool isMB)
{
  const double *bins = get_ptbins(isMB);
  const int n = get_n_ptbins(isMB);
  for (int ipt = 0; ipt < n; ++ipt) {
    if (pt >= bins[ipt] && pt < bins[ipt + 1]) return ipt;
  }
  return -1;
}

std::unique_ptr<TF1> load_timing_correction_fit(bool isMB, int r)
{
  const std::string path = get_correction_root_path(isMB);
  std::unique_ptr<TFile> fin(TFile::Open(path.c_str(), "READ"));
  if (!fin || fin->IsZombie()) {
    std::cerr << "Cannot open correction file: " << path << std::endl;
    return nullptr;
  }
  const char *rs = kJetRSuffix[r];
  TF1 *fit = dynamic_cast<TF1 *>(fin->Get(Form("f_timing_shift_dijet1_%s", rs)));
  if (!fit) {
    std::cerr << "Cannot find f_timing_shift_dijet1_" << rs << " in " << path << std::endl;
    return nullptr;
  }
  std::unique_ptr<TF1> clone(static_cast<TF1 *>(fit->Clone(Form("f_timing_shift_dijet1_%s_loaded", rs))));
  return clone;
}

int find_jet_sub_index(int r, double target_eta, double target_phi)
{
  constexpr double kTol = 1e-3;
  int best = -1;
  double best_dr2 = kTol * kTol;
  for (int j = 0; j < nJetsSub[r]; ++j) {
    const double deta = jet_sub_eta[r][j] - target_eta;
    double dphi = jet_sub_phi[r][j] - target_phi;
    if (dphi >  M_PI) dphi -= 2.0 * M_PI;
    if (dphi < -M_PI) dphi += 2.0 * M_PI;
    const double dr2 = deta * deta + dphi * dphi;
    if (dr2 < best_dr2) {
      best_dr2 = dr2;
      best = j;
    }
  }
  return best;
}

void setup_tree(TTree *tree)
{
  jettreesetup(tree, false);
  tree->SetBranchStatus("*", 0);
  const std::vector<const char *> common = {
      "vz",
      "centbin",
      "mbd_charge_sum",
      "mbd_nhits_south",
      "mbd_nhits_north",
      "mbd_mean_time",
      "isdijet",
      "leading_subjet_eta",
      "leading_subjet_phi",
      "leading_subjet_mbd_time",
      "leading_subjet_pt_calib",
      "subleading_subjet_eta",
      "subleading_subjet_phi",
      "subleading_subjet_mbd_time",
      "subleading_subjet_pt_calib"};
  for (const char *b : common) {
    if (tree->GetBranch(b)) tree->SetBranchStatus(b, 1);
  }
  for (int r = 0; r < kNR; ++r) {
    const char *s = kJetRSuffix[r];
    const std::vector<const char *> per_r = {
        Form("nJetsSub_%s", s),
        Form("jet_sub_%s_eta", s),
        Form("jet_sub_%s_phi", s),
        Form("jet_sub_%s_calib_pt", s),
        Form("jet_sub_%s_emcalfrac", s),
        Form("jet_sub_%s_mbd_time", s)};
    for (const char *b : per_r) {
      if (tree->GetBranch(b)) tree->SetBranchStatus(b, 1);
    }
  }
}

void draw_dt_plots(std::vector<std::vector<std::unique_ptr<TH1D>>> &h_dt,
                   const std::vector<std::vector<long>> &n_filled,
                   bool isMB,
                   int r,
                   bool logy = false)
{
  const double *ptbins = get_ptbins(isMB);
  const int nptbins = get_n_ptbins(isMB);
  const std::string plot_dir = get_plot_dir(isMB);
  gSystem->mkdir(plot_dir.c_str(), true);

  for (int ip = 0; ip < nptbins; ++ip) {
    double ymax = 0.0;
    for (int ic = 0; ic < nCentBins; ++ic) {
      TH1D *h = h_dt[ic][ip].get();
      if (!h || h->Integral() <= 0) continue;
      h->Scale(1.0 / h->Integral());
      if (h->GetMaximum() > ymax) ymax = h->GetMaximum();
    }
    if (ymax <= 0.0) continue;

    const std::string cname =
        Form("c_dijet1_subjet_dt_pt%d_isMB%d%s_%s", ip, isMB ? 1 : 0,
             logy ? "_logy" : "", kJetRSuffix[r]);
    TCanvas canvas(cname.c_str(), "", 760, 620);
    canvas.cd();
    canvas.SetTicks(1, 1);
    canvas.SetLeftMargin(0.13);
    canvas.SetRightMargin(0.05);
    canvas.SetTopMargin(0.06);
    canvas.SetBottomMargin(0.11);
    if (logy) canvas.SetLogy();

    const double ymin_plot = logy ? 1e-8 : 0.0;
    const double ymax_plot = logy ? 50.0 * ymax : 1.30 * ymax;

    TH1D *frame = new TH1D(Form("h_dt_frame_pt%d_isMB%d%s_%s", ip, isMB ? 1 : 0,
                                logy ? "_logy" : "", kJetRSuffix[r]),
                           "", 100, kDtMin, kDtMax);
    frame->SetDirectory(nullptr);
    frame->SetStats(0);
    frame->GetXaxis()->SetTitle(
        "#Deltat = t^{corr}_{lead subjet} - t^{corr}_{sublead subjet} (ns)");
    frame->GetYaxis()->SetTitle("Normalized counts");
    frame->GetXaxis()->CenterTitle();
    frame->GetYaxis()->CenterTitle();
    frame->GetXaxis()->SetTitleOffset(1.2);
    frame->GetYaxis()->SetRangeUser(ymin_plot, ymax_plot);
    frame->Draw();

    TLegend leg(0.16, 0.62, 0.46, 0.88);
    leg.SetBorderSize(0);
    leg.SetFillStyle(0);
    leg.SetTextSize(0.030);

    for (int ic = 0; ic < nCentBins; ++ic) {
      TH1D *h = h_dt[ic][ip].get();
      if (!h || h->Integral() <= 0) continue;
      h->SetDirectory(nullptr);
      h->SetStats(0);
      h->SetLineColor(color[ic]);
      h->SetMarkerColor(color[ic]);
      h->SetLineWidth(2);
      h->Draw("hist same");
      leg.AddEntry(h,
                   Form("Cent. %s  (N=%ld)", cent_str[ic].c_str(), n_filled[ic][ip]),
                   "l");
    }
    leg.Draw();

    dashedLine(-kDtCutLine, ymin_plot, -kDtCutLine,
               ymax_plot, kGray + 2, 2);
    dashedLine( kDtCutLine, ymin_plot,  kDtCutLine,
                ymax_plot, kGray + 2, 2);

    const float xpos = 0.66;
    const float ypos = 0.88;
    const float ydiff = 0.06;
    drawText("#bf{#it{sPHENIX}} Internal", xpos, ypos, 1, 18);
    drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", xpos, ypos - ydiff, 1, 18);
    drawText("|v_{z}| < 60 cm",       xpos, ypos - 2 * ydiff, 1, 14);
    drawText(Form("|#eta^{jet}| < %.1f", jet_eta_cut_r[r]), xpos, ypos - 3 * ydiff, 1, 14);
    drawText("dijet1 selection",      xpos, ypos - 4 * ydiff, 1, 14);
    drawText("t^{corr} applied",      xpos, ypos - 5 * ydiff, 1, 14);
    drawText(Form("%.0f < p_{T}^{lead jet} < %.0f GeV", ptbins[ip], ptbins[ip + 1]),
             xpos, ypos - 6 * ydiff, 1, 14);
    drawText(Form("Trigger: %s", get_trigger_string(isMB).c_str()),
             xpos, ypos - 7 * ydiff, 1, 14);
    drawText(Form("anti-k_{T} R = %.1f", kJetR[r]),
             xpos, ypos - 8 * ydiff, 1, 14);

    canvas.SaveAs(Form("%s/%s.pdf", plot_dir.c_str(), cname.c_str()));
    delete frame;
  }
}

void draw_t_plots(std::vector<std::vector<std::unique_ptr<TH1D>>> &h_t,
                  const std::vector<std::vector<long>> &n_filled,
                  bool isMB,
                  int r,
                  bool logy = false,
                  bool mbd_cut = false)
{
  const double *ptbins = get_ptbins(isMB);
  const int nptbins = get_n_ptbins(isMB);
  const std::string plot_dir = get_plot_dir(isMB);
  gSystem->mkdir(plot_dir.c_str(), true);

  const std::string cut_tag = mbd_cut ? "_mbdmeancut3ns" : "";

  for (int ip = 0; ip < nptbins; ++ip) {
    double ymax = 0.0;
    for (int ic = 0; ic < nCentBins; ++ic) {
      TH1D *h = h_t[ic][ip].get();
      if (!h || h->Integral() <= 0) continue;
      h->Scale(1.0 / h->Integral());
      if (h->GetMaximum() > ymax) ymax = h->GetMaximum();
    }
    if (ymax <= 0.0) continue;

    const std::string cname =
        Form("c_dijet1_subjet_t_pt%d_isMB%d%s%s_%s", ip, isMB ? 1 : 0,
             cut_tag.c_str(), logy ? "_logy" : "", kJetRSuffix[r]);
    TCanvas canvas(cname.c_str(), "", 760, 620);
    canvas.cd();
    canvas.SetTicks(1, 1);
    canvas.SetLeftMargin(0.13);
    canvas.SetRightMargin(0.05);
    canvas.SetTopMargin(0.06);
    canvas.SetBottomMargin(0.11);
    if (logy) canvas.SetLogy();

    const double ymin_plot = logy ? 1e-8 : 0.0;
    const double ymax_plot = logy ? 50.0 * ymax : 1.30 * ymax;

    TH1D *frame = new TH1D(Form("h_t_frame_pt%d_isMB%d%s%s_%s", ip, isMB ? 1 : 0,
                                cut_tag.c_str(), logy ? "_logy" : "", kJetRSuffix[r]),
                           "", 100, kTMin, kTMax);
    frame->SetDirectory(nullptr);
    frame->SetStats(0);
    frame->GetXaxis()->SetTitle("t^{corr}_{subjet} (ns)");
    frame->GetYaxis()->SetTitle("Normalized counts");
    frame->GetXaxis()->CenterTitle();
    frame->GetYaxis()->CenterTitle();
    frame->GetXaxis()->SetTitleOffset(1.2);
    frame->GetYaxis()->SetRangeUser(ymin_plot, ymax_plot);
    frame->Draw();

    TLegend leg(0.16, 0.62, 0.46, 0.88);
    leg.SetBorderSize(0);
    leg.SetFillStyle(0);
    leg.SetTextSize(0.030);

    for (int ic = 0; ic < nCentBins; ++ic) {
      TH1D *h = h_t[ic][ip].get();
      if (!h || h->Integral() <= 0) continue;
      h->SetDirectory(nullptr);
      h->SetStats(0);
      h->SetLineColor(color[ic]);
      h->SetMarkerColor(color[ic]);
      h->SetLineWidth(2);
      h->Draw("hist same");
      leg.AddEntry(h,
                   Form("Cent. %s  (N=%ld)", cent_str[ic].c_str(), n_filled[ic][ip]),
                   "l");
    }
    leg.Draw();

    TLegend leg_frac(0.16, 0.36, 0.46, 0.60);
    leg_frac.SetBorderSize(0);
    leg_frac.SetFillStyle(0);
    leg_frac.SetTextSize(0.028);
    leg_frac.SetHeader(Form("|t^{corr}| < %.0f ns fraction:", kSubJetMbdTimeCut));
    for (int ic = 0; ic < nCentBins; ++ic) {
      TH1D *h = h_t[ic][ip].get();
      if (!h || h->Integral() <= 0) continue;
      const int bin_lo = h->FindBin(-kSubJetMbdTimeCut + 1e-9);
      const int bin_hi = h->FindBin( kSubJetMbdTimeCut - 1e-9);
      const double frac = h->Integral(bin_lo, bin_hi);
      leg_frac.AddEntry(h,
                        Form("Cent. %s: %.1f%%",
                             cent_str[ic].c_str(), 100.0 * frac),
                        "l");
    }
    leg_frac.Draw();

    dashedLine(-kSubJetMbdTimeCut, ymin_plot, -kSubJetMbdTimeCut,
               ymax_plot, kGray + 2, 2);
    dashedLine( kSubJetMbdTimeCut, ymin_plot,  kSubJetMbdTimeCut,
                ymax_plot, kGray + 2, 2);

    const float xpos = 0.66;
    const float ypos = 0.88;
    const float ydiff = 0.06;
    drawText("#bf{#it{sPHENIX}} Internal", xpos, ypos, 1, 18);
    drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", xpos, ypos - ydiff, 1, 18);
    drawText("|v_{z}| < 60 cm",       xpos, ypos - 2 * ydiff, 1, 14);
    drawText(Form("|#eta^{jet}| < %.1f", jet_eta_cut_r[r]), xpos, ypos - 3 * ydiff, 1, 14);
    drawText("dijet1 selection",      xpos, ypos - 4 * ydiff, 1, 14);
    drawText("t^{corr} applied",      xpos, ypos - 5 * ydiff, 1, 14);
    drawText(Form("%.0f < p_{T}^{lead jet} < %.0f GeV", ptbins[ip], ptbins[ip + 1]),
             xpos, ypos - 6 * ydiff, 1, 14);
    drawText(Form("Trigger: %s", get_trigger_string(isMB).c_str()),
             xpos, ypos - 7 * ydiff, 1, 14);
    drawText(Form("anti-k_{T} R = %.1f", kJetR[r]),
             xpos, ypos - 8 * ydiff, 1, 14);
    if (mbd_cut) {
      drawText(Form("|#LT t_{MBD} #GT| < %.0f ns", kMbdMeanTimeCut),
               xpos, ypos - 9 * ydiff, kAzure + 2, 14);
    }

    canvas.SaveAs(Form("%s/%s.pdf", plot_dir.c_str(), cname.c_str()));
    delete frame;
  }
}

void draw_inclusive_plot(std::vector<std::unique_ptr<TH1D>> &h,
                         const std::vector<long> &n_filled,
                         bool isMB,
                         int r,
                         bool is_dt,
                         bool logy = false,
                         bool mbd_cut = false)
{
  const std::string plot_dir = get_plot_dir(isMB);
  gSystem->mkdir(plot_dir.c_str(), true);
  const std::string cut_tag = mbd_cut ? "_mbdmeancut3ns" : "";

  double ymax = 0.0;
  for (int ic = 0; ic < nCentBins; ++ic) {
    TH1D *hh = h[ic].get();
    if (!hh || hh->Integral() <= 0) continue;
    hh->Scale(1.0 / hh->Integral());
    if (hh->GetMaximum() > ymax) ymax = hh->GetMaximum();
  }
  if (ymax <= 0.0) return;

  const char *var = is_dt ? "dt" : "t";
  const std::string cname =
      Form("c_dijet1_subjet_%s_ptincl_isMB%d%s%s_%s", var, isMB ? 1 : 0,
           cut_tag.c_str(), logy ? "_logy" : "", kJetRSuffix[r]);
  TCanvas canvas(cname.c_str(), "", 760, 620);
  canvas.cd();
  canvas.SetTicks(1, 1);
  canvas.SetLeftMargin(0.13);
  canvas.SetRightMargin(0.05);
  canvas.SetTopMargin(0.06);
  canvas.SetBottomMargin(0.11);
  if (logy) canvas.SetLogy();

  const double ymin_plot = logy ? 1e-8 : 0.0;
  const double ymax_plot = logy ? 50.0 * ymax : 1.30 * ymax;

  const double xmin = is_dt ? kDtMin : kTMin;
  const double xmax = is_dt ? kDtMax : kTMax;
  TH1D *frame = new TH1D(Form("h_%s_frame_ptincl_isMB%d%s%s_%s", var, isMB ? 1 : 0,
                              cut_tag.c_str(), logy ? "_logy" : "", kJetRSuffix[r]),
                         "", 100, xmin, xmax);
  frame->SetDirectory(nullptr);
  frame->SetStats(0);
  frame->GetXaxis()->SetTitle(
      is_dt
          ? "#Deltat = t^{corr}_{lead subjet} - t^{corr}_{sublead subjet} (ns)"
          : "t^{corr}_{subjet} (ns)");
  frame->GetYaxis()->SetTitle("Normalized counts");
  frame->GetXaxis()->CenterTitle();
  frame->GetYaxis()->CenterTitle();
  frame->GetXaxis()->SetTitleOffset(1.2);
  frame->GetYaxis()->SetRangeUser(ymin_plot, ymax_plot);
  frame->Draw();

  TLegend leg(0.16, 0.62, 0.46, 0.88);
  leg.SetBorderSize(0);
  leg.SetFillStyle(0);
  leg.SetTextSize(0.030);

  for (int ic = 0; ic < nCentBins; ++ic) {
    TH1D *hh = h[ic].get();
    if (!hh || hh->Integral() <= 0) continue;
    hh->SetDirectory(nullptr);
    hh->SetStats(0);
    hh->SetLineColor(color[ic]);
    hh->SetMarkerColor(color[ic]);
    hh->SetLineWidth(2);
    hh->Draw("hist same");
    leg.AddEntry(hh,
                 Form("Cent. %s  (N=%ld)", cent_str[ic].c_str(), n_filled[ic]),
                 "l");
  }
  leg.Draw();

  if (!is_dt) {
    TLegend *leg_frac = new TLegend(0.16, 0.36, 0.46, 0.60);
    leg_frac->SetBorderSize(0);
    leg_frac->SetFillStyle(0);
    leg_frac->SetTextSize(0.028);
    leg_frac->SetHeader(Form("|t^{corr}| < %.0f ns fraction:", kSubJetMbdTimeCut));
    for (int ic = 0; ic < nCentBins; ++ic) {
      TH1D *hh = h[ic].get();
      if (!hh || hh->Integral() <= 0) continue;
      const int bin_lo = hh->FindBin(-kSubJetMbdTimeCut + 1e-9);
      const int bin_hi = hh->FindBin( kSubJetMbdTimeCut - 1e-9);
      const double frac = hh->Integral(bin_lo, bin_hi);
      leg_frac->AddEntry(hh,
                         Form("Cent. %s: %.1f%%",
                              cent_str[ic].c_str(), 100.0 * frac),
                         "l");
    }
    leg_frac->Draw();
  }

  const double cut_line = is_dt ? kDtCutLine : kSubJetMbdTimeCut;
  dashedLine(-cut_line, ymin_plot, -cut_line,
             ymax_plot, kGray + 2, 2);
  dashedLine( cut_line, ymin_plot,  cut_line,
              ymax_plot, kGray + 2, 2);

  const float xpos = 0.66;
  const float ypos = 0.88;
  const float ydiff = 0.06;
  drawText("#bf{#it{sPHENIX}} Internal", xpos, ypos, 1, 18);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", xpos, ypos - ydiff, 1, 18);
  drawText("|v_{z}| < 60 cm",       xpos, ypos - 2 * ydiff, 1, 14);
  drawText(Form("|#eta^{jet}| < %.1f", jet_eta_cut_r[r]), xpos, ypos - 3 * ydiff, 1, 14);
  drawText("dijet1 selection",      xpos, ypos - 4 * ydiff, 1, 14);
  drawText("t^{corr} applied",      xpos, ypos - 5 * ydiff, 1, 14);
  drawText(Form("p_{T}^{jet} > %.0f GeV", kInclusivePtCut),
           xpos, ypos - 6 * ydiff, 1, 14);
  drawText(Form("Trigger: %s", get_trigger_string(isMB).c_str()),
           xpos, ypos - 7 * ydiff, 1, 14);
  drawText(Form("anti-k_{T} R = %.1f", kJetR[r]),
           xpos, ypos - 8 * ydiff, 1, 14);
  if (mbd_cut) {
    drawText(Form("|#LT t_{MBD} #GT| < %.0f ns", kMbdMeanTimeCut),
             xpos, ypos - 9 * ydiff, kAzure + 2, 14);
  }

  canvas.SaveAs(Form("%s/%s.pdf", plot_dir.c_str(), cname.c_str()));
  delete frame;
}

void draw_mbdcut_overlay_allcent(
    std::vector<std::unique_ptr<TH1D>> &h_incl_per_cent,
    std::vector<std::unique_ptr<TH1D>> &h_mbdcut_incl_per_cent,
    TH1D *h_mbdcut1ns_incl_allcent,
    bool isMB,
    int r)
{
  const std::string plot_dir = get_plot_dir(isMB);
  gSystem->mkdir(plot_dir.c_str(), true);

  // Sum centrality bins for the no-cut and 3 ns variants
  std::unique_ptr<TH1D> h_nocut(new TH1D(
      Form("h_t_nocut_dijet1_ptincl_allcent_isMB%d_%s", isMB ? 1 : 0, kJetRSuffix[r]),
      "", kNTBins, kTMin, kTMax));
  h_nocut->SetDirectory(nullptr);
  h_nocut->Sumw2();
  std::unique_ptr<TH1D> h_3ns(new TH1D(
      Form("h_t_mbdcut3ns_dijet1_ptincl_allcent_isMB%d_%s", isMB ? 1 : 0, kJetRSuffix[r]),
      "", kNTBins, kTMin, kTMax));
  h_3ns->SetDirectory(nullptr);
  h_3ns->Sumw2();
  for (int ic = 0; ic < nCentBins; ++ic) {
    if (h_incl_per_cent[ic])        h_nocut->Add(h_incl_per_cent[ic].get());
    if (h_mbdcut_incl_per_cent[ic]) h_3ns  ->Add(h_mbdcut_incl_per_cent[ic].get());
  }

  if (h_nocut->Integral() <= 0 || h_3ns->Integral() <= 0 ||
      !h_mbdcut1ns_incl_allcent ||
      h_mbdcut1ns_incl_allcent->Integral() <= 0) {
    std::cerr << "Empty hist in draw_mbdcut_overlay_allcent" << std::endl;
    return;
  }

  const long n_nocut = static_cast<long>(h_nocut->GetEntries());
  const long n_3ns   = static_cast<long>(h_3ns  ->GetEntries());
  const long n_1ns   = static_cast<long>(h_mbdcut1ns_incl_allcent->GetEntries());

  auto frac_within_cut = [](TH1D *hh) {
    const int bin_lo = hh->FindBin(-kSubJetMbdTimeCut + 1e-9);
    const int bin_hi = hh->FindBin( kSubJetMbdTimeCut - 1e-9);
    const double total = hh->Integral();
    return (total > 0) ? hh->Integral(bin_lo, bin_hi) / total : 0.0;
  };
  const double f_nocut = frac_within_cut(h_nocut.get());
  const double f_3ns   = frac_within_cut(h_3ns.get());
  const double f_1ns   = frac_within_cut(h_mbdcut1ns_incl_allcent);

  h_nocut->Scale(1.0 / h_nocut->Integral());
  h_3ns  ->Scale(1.0 / h_3ns  ->Integral());
  h_mbdcut1ns_incl_allcent->Scale(
      1.0 / h_mbdcut1ns_incl_allcent->Integral());

  const double ymax = std::max({h_nocut->GetMaximum(), h_3ns->GetMaximum(),
                                h_mbdcut1ns_incl_allcent->GetMaximum()});
  const double ymin_plot = 1e-8;
  const double ymax_plot = 50.0 * ymax;

  const std::string cname =
      Form("c_dijet1_subjet_t_ptincl_allcent_mbdmeancut_overlay_isMB%d_logy_%s",
           isMB ? 1 : 0, kJetRSuffix[r]);
  TCanvas canvas(cname.c_str(), "", 760, 620);
  canvas.cd();
  canvas.SetTicks(1, 1);
  canvas.SetLeftMargin(0.13);
  canvas.SetRightMargin(0.05);
  canvas.SetTopMargin(0.06);
  canvas.SetBottomMargin(0.11);
  canvas.SetLogy();

  TH1D *frame = new TH1D(
      Form("h_t_overlay_frame_isMB%d_%s", isMB ? 1 : 0, kJetRSuffix[r]),
      "", 100, kTMin, kTMax);
  frame->SetDirectory(nullptr);
  frame->SetStats(0);
  frame->GetXaxis()->SetTitle("t^{corr}_{subjet} (ns)");
  frame->GetYaxis()->SetTitle("Normalized counts");
  frame->GetXaxis()->CenterTitle();
  frame->GetYaxis()->CenterTitle();
  frame->GetXaxis()->SetTitleOffset(1.2);
  frame->GetYaxis()->SetRangeUser(ymin_plot, ymax_plot);
  frame->Draw();

  h_nocut->SetLineColor(kBlack);
  h_nocut->SetLineWidth(2);
  h_3ns  ->SetLineColor(kAzure + 2);
  h_3ns  ->SetLineWidth(2);
  h_mbdcut1ns_incl_allcent->SetLineColor(kRed + 1);
  h_mbdcut1ns_incl_allcent->SetLineWidth(2);

  h_nocut->Draw("hist same");
  h_3ns  ->Draw("hist same");
  h_mbdcut1ns_incl_allcent->Draw("hist same");

  TLegend leg(0.16, 0.66, 0.58, 0.88);
  leg.SetBorderSize(0);
  leg.SetFillStyle(0);
  leg.SetTextSize(0.028);
  leg.AddEntry(h_nocut.get(),
               Form("no #LT t_{MBD} #GT cut (N=%ld, |t|<2 ns: %.1f%%)",
                    n_nocut, 100.0 * f_nocut), "l");
  leg.AddEntry(h_3ns.get(),
               Form("|#LT t_{MBD} #GT| < %.0f ns (N=%ld, |t|<2 ns: %.1f%%)",
                    kMbdMeanTimeCut, n_3ns, 100.0 * f_3ns), "l");
  leg.AddEntry(h_mbdcut1ns_incl_allcent,
               Form("|#LT t_{MBD} #GT| < %.0f ns (N=%ld, |t|<2 ns: %.1f%%)",
                    kMbdMeanTimeCutTight, n_1ns, 100.0 * f_1ns), "l");
  leg.Draw();

  dashedLine(-kSubJetMbdTimeCut, ymin_plot, -kSubJetMbdTimeCut,
             ymax_plot, kGray + 2, 2);
  dashedLine( kSubJetMbdTimeCut, ymin_plot,  kSubJetMbdTimeCut,
              ymax_plot, kGray + 2, 2);

  const float xpos = 0.66;
  const float ypos = 0.88;
  const float ydiff = 0.06;
  drawText("#bf{#it{sPHENIX}} Internal", xpos, ypos, 1, 18);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", xpos, ypos - ydiff, 1, 18);
  drawText("|v_{z}| < 60 cm",       xpos, ypos - 2 * ydiff, 1, 14);
  drawText(Form("|#eta^{jet}| < %.1f", jet_eta_cut_r[r]), xpos, ypos - 3 * ydiff, 1, 14);
  drawText("dijet1 selection",      xpos, ypos - 4 * ydiff, 1, 14);
  drawText("t^{corr} applied",      xpos, ypos - 5 * ydiff, 1, 14);
  drawText(Form("p_{T}^{jet} > %.0f GeV", kInclusivePtCut),
           xpos, ypos - 6 * ydiff, 1, 14);
  drawText("Cent. 0-100%",          xpos, ypos - 7 * ydiff, 1, 14);
  drawText(Form("Trigger: %s", get_trigger_string(isMB).c_str()),
           xpos, ypos - 8 * ydiff, 1, 14);
  drawText(Form("anti-k_{T} R = %.1f", kJetR[r]),
           xpos, ypos - 9 * ydiff, 1, 14);

  canvas.SaveAs(Form("%s/%s.pdf", plot_dir.c_str(), cname.c_str()));
  delete frame;
}

void draw_vzetacut_overlay_allcent(
    std::vector<std::unique_ptr<TH1D>> &h_incl_per_cent,
    TH1D *h_vzcut_incl_allcent,
    TH1D *h_vzetacut_incl_allcent,
    bool isMB,
    int r)
{
  const std::string plot_dir = get_plot_dir(isMB);
  gSystem->mkdir(plot_dir.c_str(), true);

  std::unique_ptr<TH1D> h_nom(new TH1D(
      Form("h_t_nom_dijet1_ptincl_allcent_isMB%d_for_vzetacut_%s", isMB ? 1 : 0, kJetRSuffix[r]),
      "", kNTBins, kTMin, kTMax));
  h_nom->SetDirectory(nullptr);
  h_nom->Sumw2();
  for (int ic = 0; ic < nCentBins; ++ic) {
    if (h_incl_per_cent[ic]) h_nom->Add(h_incl_per_cent[ic].get());
  }

  if (h_nom->Integral() <= 0 ||
      !h_vzcut_incl_allcent    || h_vzcut_incl_allcent->Integral()    <= 0 ||
      !h_vzetacut_incl_allcent || h_vzetacut_incl_allcent->Integral() <= 0) {
    std::cerr << "Empty hist in draw_vzetacut_overlay_allcent" << std::endl;
    return;
  }

  const long n_nom      = static_cast<long>(h_nom->GetEntries());
  const long n_vzcut    = static_cast<long>(h_vzcut_incl_allcent->GetEntries());
  const long n_vzetacut = static_cast<long>(h_vzetacut_incl_allcent->GetEntries());

  auto frac_within_cut = [](TH1D *hh) {
    const int bin_lo = hh->FindBin(-kSubJetMbdTimeCut + 1e-9);
    const int bin_hi = hh->FindBin( kSubJetMbdTimeCut - 1e-9);
    const double total = hh->Integral();
    return (total > 0) ? hh->Integral(bin_lo, bin_hi) / total : 0.0;
  };
  const double f_nom      = frac_within_cut(h_nom.get());
  const double f_vzcut    = frac_within_cut(h_vzcut_incl_allcent);
  const double f_vzetacut = frac_within_cut(h_vzetacut_incl_allcent);

  h_nom->Scale(1.0 / h_nom->Integral());
  h_vzcut_incl_allcent   ->Scale(1.0 / h_vzcut_incl_allcent->Integral());
  h_vzetacut_incl_allcent->Scale(1.0 / h_vzetacut_incl_allcent->Integral());

  const double ymax = std::max({h_nom->GetMaximum(),
                                h_vzcut_incl_allcent->GetMaximum(),
                                h_vzetacut_incl_allcent->GetMaximum()});
  const double ymin_plot = 1e-8;
  const double ymax_plot = 50.0 * ymax;

  const std::string cname =
      Form("c_dijet1_subjet_t_ptincl_allcent_vzetacut_overlay_isMB%d_logy_%s",
           isMB ? 1 : 0, kJetRSuffix[r]);
  TCanvas canvas(cname.c_str(), "", 760, 620);
  canvas.cd();
  canvas.SetTicks(1, 1);
  canvas.SetLeftMargin(0.13);
  canvas.SetRightMargin(0.05);
  canvas.SetTopMargin(0.06);
  canvas.SetBottomMargin(0.11);
  canvas.SetLogy();

  TH1D *frame = new TH1D(
      Form("h_t_vzetacut_overlay_frame_isMB%d_%s", isMB ? 1 : 0, kJetRSuffix[r]),
      "", 100, kTMin, kTMax);
  frame->SetDirectory(nullptr);
  frame->SetStats(0);
  frame->GetXaxis()->SetTitle("t^{corr}_{subjet} (ns)");
  frame->GetYaxis()->SetTitle("Normalized counts");
  frame->GetXaxis()->CenterTitle();
  frame->GetYaxis()->CenterTitle();
  frame->GetXaxis()->SetTitleOffset(1.2);
  frame->GetYaxis()->SetRangeUser(ymin_plot, ymax_plot);
  frame->Draw();

  h_nom->SetLineColor(kBlack);
  h_nom->SetLineWidth(2);
  h_vzcut_incl_allcent->SetLineColor(kAzure + 2);
  h_vzcut_incl_allcent->SetLineWidth(2);
  h_vzetacut_incl_allcent->SetLineColor(kRed + 1);
  h_vzetacut_incl_allcent->SetLineWidth(2);

  h_nom->Draw("hist same");
  h_vzcut_incl_allcent   ->Draw("hist same");
  h_vzetacut_incl_allcent->Draw("hist same");

  TLegend leg(0.16, 0.66, 0.62, 0.88);
  leg.SetBorderSize(0);
  leg.SetFillStyle(0);
  leg.SetTextSize(0.028);
  leg.AddEntry(h_nom.get(),
               Form("nominal (|v_{z}|<60 cm, |#eta^{jet}|<%.1f)  (N=%ld, |t|<2 ns: %.1f%%)",
                    jet_eta_cut_r[r], n_nom, 100.0 * f_nom), "l");
  leg.AddEntry(h_vzcut_incl_allcent,
               Form("|v_{z}| < %.0f cm  (N=%ld, |t|<2 ns: %.1f%%)",
                    kVzCutTight, n_vzcut, 100.0 * f_vzcut), "l");
  leg.AddEntry(h_vzetacut_incl_allcent,
               Form("|v_{z}| < %.0f cm  #&  |#eta^{lead,sublead jet}| < %.1f  (N=%ld, |t|<2 ns: %.1f%%)",
                    kVzCutTight, kEtaCutTight, n_vzetacut,
                    100.0 * f_vzetacut), "l");
  leg.Draw();

  dashedLine(-kSubJetMbdTimeCut, ymin_plot, -kSubJetMbdTimeCut,
             ymax_plot, kGray + 2, 2);
  dashedLine( kSubJetMbdTimeCut, ymin_plot,  kSubJetMbdTimeCut,
              ymax_plot, kGray + 2, 2);

  const float xpos = 0.66;
  const float ypos = 0.62;
  const float ydiff = 0.06;
  drawText("#bf{#it{sPHENIX}} Internal", xpos, ypos, 1, 18);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", xpos, ypos - ydiff, 1, 18);
  drawText("dijet1 selection",      xpos, ypos - 2 * ydiff, 1, 14);
  drawText("t^{corr} applied",      xpos, ypos - 3 * ydiff, 1, 14);
  drawText(Form("p_{T}^{jet} > %.0f GeV", kInclusivePtCut),
           xpos, ypos - 4 * ydiff, 1, 14);
  drawText("Cent. 0-100%",          xpos, ypos - 5 * ydiff, 1, 14);
  drawText(Form("Trigger: %s", get_trigger_string(isMB).c_str()),
           xpos, ypos - 6 * ydiff, 1, 14);
  drawText(Form("anti-k_{T} R = %.1f", kJetR[r]),
           xpos, ypos - 7 * ydiff, 1, 14);

  canvas.SaveAs(Form("%s/%s.pdf", plot_dir.c_str(), cname.c_str()));
  delete frame;
}

void draw_dEta_overlay_allcent(
    TH1D *h_nom,
    TH1D *h_dEta_lt03,
    TH1D *h_dEta_gt03,
    TH1D *h_dEta_lt03_etaboth,
    bool isMB,
    int r,
    bool is_dt = false)
{
  const std::string plot_dir = get_plot_dir(isMB);
  gSystem->mkdir(plot_dir.c_str(), true);

  if (!h_nom               || h_nom              ->Integral() <= 0 ||
      !h_dEta_lt03         || h_dEta_lt03        ->Integral() <= 0 ||
      !h_dEta_gt03         || h_dEta_gt03        ->Integral() <= 0 ||
      !h_dEta_lt03_etaboth || h_dEta_lt03_etaboth->Integral() <= 0) {
    std::cerr << "Empty hist in draw_dEta_overlay_allcent" << std::endl;
    return;
  }

  const long n_nom        = static_cast<long>(h_nom              ->GetEntries());
  const long n_lt         = static_cast<long>(h_dEta_lt03        ->GetEntries());
  const long n_gt         = static_cast<long>(h_dEta_gt03        ->GetEntries());
  const long n_etaboth    = static_cast<long>(h_dEta_lt03_etaboth->GetEntries());

  const double cut_value = is_dt ? kDtCutLine : kSubJetMbdTimeCut;
  auto frac_within_cut = [cut_value](TH1D *hh) {
    const int bin_lo = hh->FindBin(-cut_value + 1e-9);
    const int bin_hi = hh->FindBin( cut_value - 1e-9);
    const double total = hh->Integral();
    return (total > 0) ? hh->Integral(bin_lo, bin_hi) / total : 0.0;
  };
  const double f_nom     = frac_within_cut(h_nom);
  const double f_lt      = frac_within_cut(h_dEta_lt03);
  const double f_gt      = frac_within_cut(h_dEta_gt03);
  const double f_etaboth = frac_within_cut(h_dEta_lt03_etaboth);

  const std::string frac_label =
      is_dt ? Form("|#Deltat|<%.0f ns", cut_value)
            : Form("|t|<%.0f ns", cut_value);

  h_nom              ->Scale(1.0 / h_nom              ->Integral());
  h_dEta_lt03        ->Scale(1.0 / h_dEta_lt03        ->Integral());
  h_dEta_gt03        ->Scale(1.0 / h_dEta_gt03        ->Integral());
  h_dEta_lt03_etaboth->Scale(1.0 / h_dEta_lt03_etaboth->Integral());

  const double ymax = std::max({h_nom->GetMaximum(),
                                h_dEta_lt03->GetMaximum(),
                                h_dEta_gt03->GetMaximum(),
                                h_dEta_lt03_etaboth->GetMaximum()});
  const double ymin_plot = 1e-8;
  const double ymax_plot = 50.0 * ymax;

  const char *var = is_dt ? "dt" : "t";
  const std::string cname =
      Form("c_dijet1_subjet_%s_ptincl_allcent_dEta_overlay_isMB%d_logy_%s",
           var, isMB ? 1 : 0, kJetRSuffix[r]);
  TCanvas canvas(cname.c_str(), "", 760, 620);
  canvas.cd();
  canvas.SetTicks(1, 1);
  canvas.SetLeftMargin(0.13);
  canvas.SetRightMargin(0.05);
  canvas.SetTopMargin(0.06);
  canvas.SetBottomMargin(0.11);
  canvas.SetLogy();

  const double xmin = is_dt ? kDtMin : kTMin;
  const double xmax = is_dt ? kDtMax : kTMax;
  TH1D *frame = new TH1D(
      Form("h_%s_dEta_overlay_frame_isMB%d_%s", var, isMB ? 1 : 0, kJetRSuffix[r]),
      "", 100, xmin, xmax);
  frame->SetDirectory(nullptr);
  frame->SetStats(0);
  frame->GetXaxis()->SetTitle(
      is_dt
          ? "#Deltat = t^{corr}_{lead subjet} - t^{corr}_{sublead subjet} (ns)"
          : "t^{corr}_{lead, sublead subjet} (ns)");
  frame->GetYaxis()->SetTitle("Normalized counts");
  frame->GetXaxis()->CenterTitle();
  frame->GetYaxis()->CenterTitle();
  frame->GetXaxis()->SetTitleOffset(1.2);
  frame->GetYaxis()->SetRangeUser(ymin_plot, ymax_plot);
  frame->Draw();

  h_nom              ->SetLineColor(kBlack);      h_nom              ->SetLineWidth(2);
  h_dEta_lt03        ->SetLineColor(kAzure + 2);  h_dEta_lt03        ->SetLineWidth(2);
  h_dEta_gt03        ->SetLineColor(kRed + 1);    h_dEta_gt03        ->SetLineWidth(2);
  h_dEta_lt03_etaboth->SetLineColor(kGreen + 2);  h_dEta_lt03_etaboth->SetLineWidth(2);

  h_nom              ->Draw("hist same");
  h_dEta_lt03        ->Draw("hist same");
  h_dEta_gt03        ->Draw("hist same");
  h_dEta_lt03_etaboth->Draw("hist same");

  TLegend leg(0.16, 0.50, 0.29, 0.88);
  leg.SetBorderSize(0);
  leg.SetFillStyle(0);
  leg.SetTextSize(0.026);
  leg.AddEntry(h_nom, "All dijets", "l");
  leg.AddEntry((TObject *)nullptr,
               Form("   N=%ld, %s: %.1f%%", n_nom, frac_label.c_str(), 100.0 * f_nom), "");
  leg.AddEntry(h_dEta_lt03,
               Form("|#kern[-0.2]{#Delta}#eta_{jet}| < %.1f", kDEtaSplit), "l");
  leg.AddEntry((TObject *)nullptr,
               Form("   N=%ld, %s: %.1f%%", n_lt, frac_label.c_str(), 100.0 * f_lt), "");
  leg.AddEntry(h_dEta_gt03,
               Form("|#kern[-0.2]{#Delta}#eta_{jet}| #geq %.1f", kDEtaSplit), "l");
  leg.AddEntry((TObject *)nullptr,
               Form("   N=%ld, %s: %.1f%%", n_gt, frac_label.c_str(), 100.0 * f_gt), "");
  leg.AddEntry(h_dEta_lt03_etaboth,
               Form("|#kern[-0.2]{#Delta}#eta_{jet}|<%.1f #kern[-0.2]{&} |#eta^{lead,sublead}|<%.1f",
                    kDEtaSplit, kEtaLeadSubleadCut), "l");
  leg.AddEntry((TObject *)nullptr,
               Form("   N=%ld, %s: %.1f%%", n_etaboth, frac_label.c_str(), 100.0 * f_etaboth), "");
  leg.Draw();

  dashedLine(-cut_value, ymin_plot, -cut_value,
             ymax_plot, kGray + 2, 2);
  dashedLine( cut_value, ymin_plot,  cut_value,
              ymax_plot, kGray + 2, 2);

  const float xpos = 0.66;
  const float ypos = 0.88;
  const float ydiff = 0.04;
  drawText("#bf{#it{sPHENIX}} Internal", xpos, ypos, 1, 18);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", xpos, ypos - ydiff, 1, 18);
  drawText("|v_{z}| < 60 cm",       xpos, ypos - 2 * ydiff, 1, 14);
  drawText(Form("|#eta^{jet}| < %.1f", jet_eta_cut_r[r]), xpos, ypos - 3 * ydiff, 1, 14);
  drawText("dijet1 selection",      xpos, ypos - 4 * ydiff, 1, 14);
  drawText("t^{corr} applied",      xpos, ypos - 5 * ydiff, 1, 14);
  drawText(Form("p_{T}^{lead jet} > %.0f GeV", kInclusivePtCut),
           xpos, ypos - 6 * ydiff, 1, 14);
  drawText("Cent. 0-100%",          xpos, ypos - 7 * ydiff, 1, 14);
  drawText(Form("Trigger: %s", get_trigger_string(isMB).c_str()),
           xpos, ypos - 8 * ydiff, 1, 14);
  drawText(Form("anti-k_{T} R = %.1f", kJetR[r]),
           xpos, ypos - 9 * ydiff, 1, 14);

  canvas.SaveAs(Form("%s/%s.pdf", plot_dir.c_str(), cname.c_str()));
  delete frame;
}

void draw_dEta_overlay_v2_dt_allcent(
    TH1D *h_nom,
    TH1D *h_lt01,
    TH1D *h_01to03,
    TH1D *h_gt03,
    bool isMB,
    int r)
{
  const std::string plot_dir = get_plot_dir(isMB);
  gSystem->mkdir(plot_dir.c_str(), true);

  if (!h_nom || h_nom->Integral() <= 0 ||
      !h_lt01 || h_lt01->Integral() <= 0 ||
      !h_01to03 || h_01to03->Integral() <= 0 ||
      !h_gt03 || h_gt03->Integral() <= 0) {
    std::cerr << "Empty hist in draw_dEta_overlay_v2_dt_allcent" << std::endl;
    return;
  }

  const long n_nom    = static_cast<long>(h_nom   ->GetEntries());
  const long n_lt01   = static_cast<long>(h_lt01  ->GetEntries());
  const long n_01to03 = static_cast<long>(h_01to03->GetEntries());
  const long n_gt03   = static_cast<long>(h_gt03  ->GetEntries());

  const double cut_value = kDtCutLine;
  auto frac_within_cut = [cut_value](TH1D *hh) {
    const int bin_lo = hh->FindBin(-cut_value + 1e-9);
    const int bin_hi = hh->FindBin( cut_value - 1e-9);
    const double total = hh->Integral();
    return (total > 0) ? hh->Integral(bin_lo, bin_hi) / total : 0.0;
  };
  const double f_nom    = frac_within_cut(h_nom);
  const double f_lt01   = frac_within_cut(h_lt01);
  const double f_01to03 = frac_within_cut(h_01to03);
  const double f_gt03   = frac_within_cut(h_gt03);

  const std::string frac_label = Form("|#Deltat|<%.0f ns", cut_value);

  h_nom   ->Scale(1.0 / h_nom   ->Integral());
  h_lt01  ->Scale(1.0 / h_lt01  ->Integral());
  h_01to03->Scale(1.0 / h_01to03->Integral());
  h_gt03  ->Scale(1.0 / h_gt03  ->Integral());

  const double ymax = std::max({h_nom->GetMaximum(), h_lt01->GetMaximum(),
                                h_01to03->GetMaximum(), h_gt03->GetMaximum()});
  const double ymin_plot = 1e-8;
  const double ymax_plot = 50.0 * ymax;

  const std::string cname =
      Form("c_dijet1_subjet_dt_ptincl_allcent_dEta_overlay_v2_isMB%d_logy_%s",
           isMB ? 1 : 0, kJetRSuffix[r]);
  TCanvas canvas(cname.c_str(), "", 760, 620);
  canvas.cd();
  canvas.SetTicks(1, 1);
  canvas.SetLeftMargin(0.13);
  canvas.SetRightMargin(0.05);
  canvas.SetTopMargin(0.06);
  canvas.SetBottomMargin(0.11);
  canvas.SetLogy();

  TH1D *frame = new TH1D(
      Form("h_dt_dEta_v2_overlay_frame_isMB%d_%s", isMB ? 1 : 0, kJetRSuffix[r]),
      "", 100, kDtMin, kDtMax);
  frame->SetDirectory(nullptr);
  frame->SetStats(0);
  frame->GetXaxis()->SetTitle(
      "#Deltat = t^{corr}_{lead subjet} - t^{corr}_{sublead subjet} (ns)");
  frame->GetYaxis()->SetTitle("Normalized counts");
  frame->GetXaxis()->CenterTitle();
  frame->GetYaxis()->CenterTitle();
  frame->GetXaxis()->SetTitleOffset(1.2);
  frame->GetYaxis()->SetRangeUser(ymin_plot, ymax_plot);
  frame->Draw();

  h_nom   ->SetLineColor(kBlack);     h_nom   ->SetLineWidth(2);
  h_lt01  ->SetLineColor(kAzure + 2); h_lt01  ->SetLineWidth(2);
  h_01to03->SetLineColor(kGreen + 2); h_01to03->SetLineWidth(2);
  h_gt03  ->SetLineColor(kRed + 1);   h_gt03  ->SetLineWidth(2);

  h_nom   ->Draw("hist same");
  h_lt01  ->Draw("hist same");
  h_01to03->Draw("hist same");
  h_gt03  ->Draw("hist same");

  TLegend leg(0.16, 0.50, 0.29, 0.88);
  leg.SetBorderSize(0);
  leg.SetFillStyle(0);
  leg.SetTextSize(0.026);
  leg.AddEntry(h_nom, "All dijets", "l");
  leg.AddEntry((TObject *)nullptr,
               Form("   N=%ld, %s: %.1f%%", n_nom, frac_label.c_str(), 100.0 * f_nom), "");
  leg.AddEntry(h_lt01,
               Form("|#kern[-0.2]{#Delta}#eta_{jet}| < %.1f", kDEtaV2Lo), "l");
  leg.AddEntry((TObject *)nullptr,
               Form("   N=%ld, %s: %.1f%%", n_lt01, frac_label.c_str(), 100.0 * f_lt01), "");
  leg.AddEntry(h_01to03,
               Form("%.1f #leq |#kern[-0.2]{#Delta}#eta_{jet}| < %.1f",
                    kDEtaV2Lo, kDEtaV2Hi), "l");
  leg.AddEntry((TObject *)nullptr,
               Form("   N=%ld, %s: %.1f%%", n_01to03, frac_label.c_str(), 100.0 * f_01to03), "");
  leg.AddEntry(h_gt03,
               Form("|#kern[-0.2]{#Delta}#eta_{jet}| #geq %.1f", kDEtaV2Hi), "l");
  leg.AddEntry((TObject *)nullptr,
               Form("   N=%ld, %s: %.1f%%", n_gt03, frac_label.c_str(), 100.0 * f_gt03), "");
  leg.Draw();

  dashedLine(-cut_value, ymin_plot, -cut_value,
             ymax_plot, kGray + 2, 2);
  dashedLine( cut_value, ymin_plot,  cut_value,
              ymax_plot, kGray + 2, 2);

  const float xpos = 0.66;
  const float ypos = 0.88;
  const float ydiff = 0.04;
  drawText("#bf{#it{sPHENIX}} Internal", xpos, ypos, 1, 18);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", xpos, ypos - ydiff, 1, 18);
  drawText("|v_{z}| < 60 cm",       xpos, ypos - 2 * ydiff, 1, 14);
  drawText(Form("|#eta^{jet}| < %.1f", jet_eta_cut_r[r]), xpos, ypos - 3 * ydiff, 1, 14);
  drawText("dijet1 selection",      xpos, ypos - 4 * ydiff, 1, 14);
  drawText("t^{corr} applied",      xpos, ypos - 5 * ydiff, 1, 14);
  drawText(Form("p_{T}^{lead jet} > %.0f GeV", kInclusivePtCut),
           xpos, ypos - 6 * ydiff, 1, 14);
  drawText("Cent. 0-100%",          xpos, ypos - 7 * ydiff, 1, 14);
  drawText(Form("Trigger: %s", get_trigger_string(isMB).c_str()),
           xpos, ypos - 8 * ydiff, 1, 14);
  drawText(Form("anti-k_{T} R = %.1f", kJetR[r]),
           xpos, ypos - 9 * ydiff, 1, 14);

  canvas.SaveAs(Form("%s/%s.pdf", plot_dir.c_str(), cname.c_str()));
  delete frame;
}

void draw_inclusive_fit_per_centrality(std::vector<std::unique_ptr<TH1D>> &h,
                                       const std::vector<long> &n_filled,
                                       bool isMB,
                                       int r,
                                       bool is_dt)
{
  const std::string plot_dir = get_plot_dir(isMB);
  gSystem->mkdir(plot_dir.c_str(), true);

  for (int ic = 0; ic < nCentBins; ++ic) {
    TH1D *hh = h[ic].get();
    if (!hh || hh->Integral() <= 0) continue;
    if (std::abs(hh->Integral() - 1.0) > 1e-6) hh->Scale(1.0 / hh->Integral());
    const double ymax = hh->GetMaximum();
    if (ymax <= 0.0) continue;

    const double fit_range = is_dt ? 8.0 : 5.0;
    const std::string fit_name =
        Form("f_gaus_%s_ptincl_cent%d_isMB%d_%s",
             is_dt ? "dt" : "t", ic, isMB ? 1 : 0, kJetRSuffix[r]);
    TF1 fit(fit_name.c_str(), "gaus", -fit_range, fit_range);
    fit.SetParameters(ymax, 0.0, is_dt ? 2.0 : 1.5);
    hh->Fit(&fit, "QRN0");

    const double mu     = fit.GetParameter(1);
    const double mu_err = fit.GetParError(1);
    const double sg     = fit.GetParameter(2);
    const double sg_err = fit.GetParError(2);

    const char *var = is_dt ? "dt" : "t";
    const std::string cname =
        Form("c_dijet1_subjet_%s_ptincl_cent%d_isMB%d_gausfit_%s",
             var, ic, isMB ? 1 : 0, kJetRSuffix[r]);
    TCanvas canvas(cname.c_str(), "", 760, 620);
    canvas.cd();
    canvas.SetTicks(1, 1);
    canvas.SetLeftMargin(0.13);
    canvas.SetRightMargin(0.05);
    canvas.SetTopMargin(0.06);
    canvas.SetBottomMargin(0.11);
    canvas.SetLogy();

    const double ymin_plot = 1e-8;
    const double ymax_plot = 50.0 * ymax;

    const double xmin = is_dt ? kDtMin : kTMin;
    const double xmax = is_dt ? kDtMax : kTMax;
    TH1D *frame = new TH1D(
        Form("h_%s_fitframe_ptincl_cent%d_isMB%d_%s", var, ic, isMB ? 1 : 0, kJetRSuffix[r]),
        "", 100, xmin, xmax);
    frame->SetDirectory(nullptr);
    frame->SetStats(0);
    frame->GetXaxis()->SetTitle(
        is_dt
            ? "#Deltat = t^{corr}_{lead subjet} - t^{corr}_{sublead subjet} (ns)"
            : "t^{corr}_{subjet} (ns)");
    frame->GetYaxis()->SetTitle("Normalized counts");
    frame->GetXaxis()->CenterTitle();
    frame->GetYaxis()->CenterTitle();
    frame->GetXaxis()->SetTitleOffset(1.2);
    frame->GetYaxis()->SetRangeUser(ymin_plot, ymax_plot);
    frame->Draw();

    hh->SetDirectory(nullptr);
    hh->SetStats(0);
    hh->SetLineColor(kBlack);
    hh->SetMarkerColor(kBlack);
    hh->SetLineWidth(2);
    hh->Draw("hist same");

    TF1 *fit_draw = static_cast<TF1 *>(fit.Clone((fit_name + "_draw").c_str()));
    fit_draw->SetLineColor(kRed + 1);
    fit_draw->SetLineWidth(2);
    fit_draw->SetNpx(500);
    fit_draw->SetRange(-fit_range, fit_range);
    fit_draw->Draw("same");

    TLegend leg(0.16, 0.74, 0.46, 0.88);
    leg.SetBorderSize(0);
    leg.SetFillStyle(0);
    leg.SetTextSize(0.030);
    leg.AddEntry(hh,
                 Form("Cent. %s  (N=%ld)", cent_str[ic].c_str(), n_filled[ic]),
                 "l");
    leg.AddEntry(fit_draw, "Gaussian fit", "l");
    leg.Draw();

    const double cut_line_fit = is_dt ? kDtCutLine : kSubJetMbdTimeCut;
    dashedLine(-cut_line_fit, ymin_plot, -cut_line_fit,
               ymax_plot, kGray + 2, 2);
    dashedLine( cut_line_fit, ymin_plot,  cut_line_fit,
                ymax_plot, kGray + 2, 2);

    const float xpos = 0.66;
    const float ypos = 0.88;
    const float ydiff = 0.055;
    drawText("#bf{#it{sPHENIX}} Internal", xpos, ypos, 1, 18);
    drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", xpos, ypos - ydiff, 1, 18);
    drawText("|v_{z}| < 60 cm",       xpos, ypos - 2 * ydiff, 1, 14);
    drawText(Form("|#eta^{jet}| < %.1f", jet_eta_cut_r[r]), xpos, ypos - 3 * ydiff, 1, 14);
    drawText("dijet1 selection",      xpos, ypos - 4 * ydiff, 1, 14);
    drawText("t^{corr} applied",      xpos, ypos - 5 * ydiff, 1, 14);
    drawText(Form("p_{T}^{jet} > %.0f GeV", kInclusivePtCut),
             xpos, ypos - 6 * ydiff, 1, 14);
    drawText(Form("Cent. %s", cent_str[ic].c_str()),
             xpos, ypos - 7 * ydiff, 1, 14);
    drawText(Form("Trigger: %s", get_trigger_string(isMB).c_str()),
             xpos, ypos - 8 * ydiff, 1, 14);
    drawText(Form("anti-k_{T} R = %.1f", kJetR[r]),
             xpos, ypos - 9 * ydiff, 1, 14);
    drawText(Form("#mu = %.3f #pm %.3f ns", mu, mu_err),
             xpos, ypos - 10 * ydiff, kRed + 1, 14);
    drawText(Form("#sigma = %.3f #pm %.3f ns", sg, sg_err),
             xpos, ypos - 11 * ydiff, kRed + 1, 14);

    canvas.SaveAs(Form("%s/%s.pdf", plot_dir.c_str(), cname.c_str()));
    delete frame;
    delete fit_draw;
  }
}

void redraw_from_cached(bool isMB)
{
  const int nptbins = get_n_ptbins(isMB);
  const std::string in_root =
      Form("%s/h_dijet1_subjet_dt_isMB%d.root", get_plot_dir(isMB).c_str(), isMB ? 1 : 0);
  std::unique_ptr<TFile> fin(TFile::Open(in_root.c_str(), "READ"));
  if (!fin || fin->IsZombie()) {
    std::cerr << "Cannot open cached file: " << in_root << std::endl;
    return;
  }
  const std::string in_root_t =
      Form("%s/h_dijet1_subjet_t_isMB%d.root", get_plot_dir(isMB).c_str(), isMB ? 1 : 0);
  std::unique_ptr<TFile> fin_t(TFile::Open(in_root_t.c_str(), "READ"));
  if (!fin_t || fin_t->IsZombie()) {
    std::cerr << "Cannot open cached file: " << in_root_t << std::endl;
    return;
  }
  const std::string in_root_t_mbdcut =
      Form("%s/h_dijet1_subjet_t_mbdmeancut3ns_isMB%d.root",
           get_plot_dir(isMB).c_str(), isMB ? 1 : 0);
  std::unique_ptr<TFile> fin_t_mbdcut(TFile::Open(in_root_t_mbdcut.c_str(), "READ"));
  if (!fin_t_mbdcut || fin_t_mbdcut->IsZombie()) {
    std::cerr << "Cannot open cached file: " << in_root_t_mbdcut << std::endl;
    return;
  }
  const std::string in_root_vzetacut =
      Form("%s/h_dijet1_subjet_t_vzetacut_isMB%d.root",
           get_plot_dir(isMB).c_str(), isMB ? 1 : 0);
  std::unique_ptr<TFile> fin_vzetacut(TFile::Open(in_root_vzetacut.c_str(), "READ"));
  if (!fin_vzetacut || fin_vzetacut->IsZombie()) {
    std::cerr << "Cannot open cached file: " << in_root_vzetacut << std::endl;
    return;
  }

  for (int r = 0; r < kNR; ++r) {
    const char *rs = kJetRSuffix[r];

    std::vector<std::vector<std::unique_ptr<TH1D>>> h_dt(nCentBins);
    std::vector<std::vector<long>> n_filled(nCentBins, std::vector<long>(nptbins, 0));
    std::vector<std::unique_ptr<TH1D>> h_dt_incl(nCentBins);
    std::vector<long> n_filled_incl(nCentBins, 0);
    for (int ic = 0; ic < nCentBins; ++ic) {
      h_dt[ic].reserve(nptbins);
      for (int ip = 0; ip < nptbins; ++ip) {
        TH1D *src = dynamic_cast<TH1D *>(
            fin->Get(Form("h_dt_dijet1_cent%d_pt%d_isMB%d_%s", ic, ip, isMB ? 1 : 0, rs)));
        if (!src) {
          std::cerr << "Missing hist for " << rs << " cent" << ic << " pt" << ip << std::endl;
          h_dt[ic].emplace_back(nullptr);
          continue;
        }
        std::unique_ptr<TH1D> clone(static_cast<TH1D *>(src->Clone()));
        clone->SetDirectory(nullptr);
        n_filled[ic][ip] = static_cast<long>(clone->GetEntries());
        h_dt[ic].emplace_back(std::move(clone));
      }
      TH1D *src_incl = dynamic_cast<TH1D *>(
          fin->Get(Form("h_dt_dijet1_cent%d_ptincl_isMB%d_%s", ic, isMB ? 1 : 0, rs)));
      if (src_incl) {
        std::unique_ptr<TH1D> clone(static_cast<TH1D *>(src_incl->Clone()));
        clone->SetDirectory(nullptr);
        n_filled_incl[ic] = static_cast<long>(clone->GetEntries());
        h_dt_incl[ic] = std::move(clone);
      }
    }
    draw_dt_plots(h_dt, n_filled, isMB, r, false);
    draw_dt_plots(h_dt, n_filled, isMB, r, true);
    draw_inclusive_plot(h_dt_incl, n_filled_incl, isMB, r, true, false);
    draw_inclusive_plot(h_dt_incl, n_filled_incl, isMB, r, true, true);
    draw_inclusive_fit_per_centrality(h_dt_incl, n_filled_incl, isMB, r, true);

    std::vector<std::vector<std::unique_ptr<TH1D>>> h_t(nCentBins);
    std::vector<std::vector<long>> n_filled_t(nCentBins, std::vector<long>(nptbins, 0));
    std::vector<std::unique_ptr<TH1D>> h_t_incl(nCentBins);
    std::vector<long> n_filled_t_incl(nCentBins, 0);
    for (int ic = 0; ic < nCentBins; ++ic) {
      h_t[ic].reserve(nptbins);
      for (int ip = 0; ip < nptbins; ++ip) {
        TH1D *src = dynamic_cast<TH1D *>(
            fin_t->Get(Form("h_t_dijet1_cent%d_pt%d_isMB%d_%s", ic, ip, isMB ? 1 : 0, rs)));
        if (!src) {
          std::cerr << "Missing t hist for " << rs << " cent" << ic << " pt" << ip << std::endl;
          h_t[ic].emplace_back(nullptr);
          continue;
        }
        std::unique_ptr<TH1D> clone(static_cast<TH1D *>(src->Clone()));
        clone->SetDirectory(nullptr);
        n_filled_t[ic][ip] = static_cast<long>(clone->GetEntries());
        h_t[ic].emplace_back(std::move(clone));
      }
      TH1D *src_incl = dynamic_cast<TH1D *>(
          fin_t->Get(Form("h_t_dijet1_cent%d_ptincl_isMB%d_%s", ic, isMB ? 1 : 0, rs)));
      if (src_incl) {
        std::unique_ptr<TH1D> clone(static_cast<TH1D *>(src_incl->Clone()));
        clone->SetDirectory(nullptr);
        n_filled_t_incl[ic] = static_cast<long>(clone->GetEntries());
        h_t_incl[ic] = std::move(clone);
      }
    }
    draw_t_plots(h_t, n_filled_t, isMB, r, false);
    draw_t_plots(h_t, n_filled_t, isMB, r, true);
    draw_inclusive_plot(h_t_incl, n_filled_t_incl, isMB, r, false, false);
    draw_inclusive_plot(h_t_incl, n_filled_t_incl, isMB, r, false, true);
    draw_inclusive_fit_per_centrality(h_t_incl, n_filled_t_incl, isMB, r, false);

    std::vector<std::vector<std::unique_ptr<TH1D>>> h_t_mbdcut(nCentBins);
    std::vector<std::vector<long>> n_filled_t_mbdcut(nCentBins, std::vector<long>(nptbins, 0));
    std::vector<std::unique_ptr<TH1D>> h_t_mbdcut_incl(nCentBins);
    std::vector<long> n_filled_t_mbdcut_incl(nCentBins, 0);
    for (int ic = 0; ic < nCentBins; ++ic) {
      h_t_mbdcut[ic].reserve(nptbins);
      for (int ip = 0; ip < nptbins; ++ip) {
        TH1D *src = dynamic_cast<TH1D *>(
            fin_t_mbdcut->Get(Form("h_t_mbdcut_dijet1_cent%d_pt%d_isMB%d_%s",
                                    ic, ip, isMB ? 1 : 0, rs)));
        if (!src) {
          h_t_mbdcut[ic].emplace_back(nullptr);
          continue;
        }
        std::unique_ptr<TH1D> clone(static_cast<TH1D *>(src->Clone()));
        clone->SetDirectory(nullptr);
        n_filled_t_mbdcut[ic][ip] = static_cast<long>(clone->GetEntries());
        h_t_mbdcut[ic].emplace_back(std::move(clone));
      }
      TH1D *src_incl = dynamic_cast<TH1D *>(
          fin_t_mbdcut->Get(Form("h_t_mbdcut_dijet1_cent%d_ptincl_isMB%d_%s",
                                  ic, isMB ? 1 : 0, rs)));
      if (src_incl) {
        std::unique_ptr<TH1D> clone(static_cast<TH1D *>(src_incl->Clone()));
        clone->SetDirectory(nullptr);
        n_filled_t_mbdcut_incl[ic] = static_cast<long>(clone->GetEntries());
        h_t_mbdcut_incl[ic] = std::move(clone);
      }
    }
    draw_t_plots(h_t_mbdcut, n_filled_t_mbdcut, isMB, r, false, true);
    draw_t_plots(h_t_mbdcut, n_filled_t_mbdcut, isMB, r, true,  true);
    draw_inclusive_plot(h_t_mbdcut_incl, n_filled_t_mbdcut_incl, isMB, r, false, false, true);
    draw_inclusive_plot(h_t_mbdcut_incl, n_filled_t_mbdcut_incl, isMB, r, false, true,  true);

    TH1D *src_1ns = dynamic_cast<TH1D *>(fin_t_mbdcut->Get(
        Form("h_t_mbdcut1ns_dijet1_ptincl_allcent_isMB%d_%s", isMB ? 1 : 0, rs)));
    std::unique_ptr<TH1D> h_t_mbdcut1ns_incl_allcent;
    if (src_1ns) {
      h_t_mbdcut1ns_incl_allcent.reset(static_cast<TH1D *>(src_1ns->Clone()));
      h_t_mbdcut1ns_incl_allcent->SetDirectory(nullptr);
    }
    if (h_t_mbdcut1ns_incl_allcent) {
      draw_mbdcut_overlay_allcent(h_t_incl, h_t_mbdcut_incl,
                                  h_t_mbdcut1ns_incl_allcent.get(), isMB, r);
    } else {
      std::cerr << "Missing 1ns all-cent hist in mbdcut cache for " << rs << std::endl;
    }

    TH1D *src_vzcut = dynamic_cast<TH1D *>(fin_vzetacut->Get(
        Form("h_t_vzcut_dijet1_ptincl_allcent_isMB%d_%s", isMB ? 1 : 0, rs)));
    TH1D *src_vzetacut = dynamic_cast<TH1D *>(fin_vzetacut->Get(
        Form("h_t_vzetacut_dijet1_ptincl_allcent_isMB%d_%s", isMB ? 1 : 0, rs)));
    std::unique_ptr<TH1D> h_t_vzcut_incl_allcent;
    std::unique_ptr<TH1D> h_t_vzetacut_incl_allcent;
    if (src_vzcut) {
      h_t_vzcut_incl_allcent.reset(static_cast<TH1D *>(src_vzcut->Clone()));
      h_t_vzcut_incl_allcent->SetDirectory(nullptr);
    }
    if (src_vzetacut) {
      h_t_vzetacut_incl_allcent.reset(static_cast<TH1D *>(src_vzetacut->Clone()));
      h_t_vzetacut_incl_allcent->SetDirectory(nullptr);
    }
    if (h_t_vzcut_incl_allcent && h_t_vzetacut_incl_allcent) {
      draw_vzetacut_overlay_allcent(h_t_incl,
                                    h_t_vzcut_incl_allcent.get(),
                                    h_t_vzetacut_incl_allcent.get(), isMB, r);
    } else {
      std::cerr << "Missing vz/eta cut hists in cache for " << rs << std::endl;
    }

    auto load_LS = [&](const char *tag) {
      std::unique_ptr<TH1D> out;
      TH1D *src = dynamic_cast<TH1D *>(fin_vzetacut->Get(
          Form("h_t_%s_dijet1_ptincl_allcent_isMB%d_%s", tag, isMB ? 1 : 0, rs)));
      if (src) {
        out.reset(static_cast<TH1D *>(src->Clone()));
        out->SetDirectory(nullptr);
      }
      return out;
    };
    std::unique_ptr<TH1D> h_LS_nom               = load_LS("LS_nom");
    std::unique_ptr<TH1D> h_LS_dEta_lt03         = load_LS("LS_dEta_lt03");
    std::unique_ptr<TH1D> h_LS_dEta_gt03         = load_LS("LS_dEta_gt03");
    std::unique_ptr<TH1D> h_LS_dEta_lt03_etaboth = load_LS("LS_dEta_lt03_etaboth");
    if (h_LS_nom && h_LS_dEta_lt03 && h_LS_dEta_gt03 && h_LS_dEta_lt03_etaboth) {
      draw_dEta_overlay_allcent(h_LS_nom.get(),
                                h_LS_dEta_lt03.get(),
                                h_LS_dEta_gt03.get(),
                                h_LS_dEta_lt03_etaboth.get(), isMB, r, false);
    } else {
      std::cerr << "Missing LS dEta hists in cache for " << rs << std::endl;
    }

    auto load_LS_dt = [&](const char *tag) {
      std::unique_ptr<TH1D> out;
      TH1D *src = dynamic_cast<TH1D *>(fin_vzetacut->Get(
          Form("h_dt_%s_dijet1_ptincl_allcent_isMB%d_%s", tag, isMB ? 1 : 0, rs)));
      if (src) {
        out.reset(static_cast<TH1D *>(src->Clone()));
        out->SetDirectory(nullptr);
      }
      return out;
    };
    std::unique_ptr<TH1D> h_dt_LS_nom               = load_LS_dt("LS_nom");
    std::unique_ptr<TH1D> h_dt_LS_dEta_lt03         = load_LS_dt("LS_dEta_lt03");
    std::unique_ptr<TH1D> h_dt_LS_dEta_gt03         = load_LS_dt("LS_dEta_gt03");
    std::unique_ptr<TH1D> h_dt_LS_dEta_lt03_etaboth = load_LS_dt("LS_dEta_lt03_etaboth");
    if (h_dt_LS_nom && h_dt_LS_dEta_lt03 && h_dt_LS_dEta_gt03 && h_dt_LS_dEta_lt03_etaboth) {
      draw_dEta_overlay_allcent(h_dt_LS_nom.get(),
                                h_dt_LS_dEta_lt03.get(),
                                h_dt_LS_dEta_gt03.get(),
                                h_dt_LS_dEta_lt03_etaboth.get(), isMB, r, true);
    } else {
      std::cerr << "Missing LS dt dEta hists in cache for " << rs << std::endl;
    }

    std::unique_ptr<TH1D> h_dt_v2_lt01   = load_LS_dt("LS_dEta_v2_lt01");
    std::unique_ptr<TH1D> h_dt_v2_01to03 = load_LS_dt("LS_dEta_v2_01to03");
    std::unique_ptr<TH1D> h_dt_v2_gt03   = load_LS_dt("LS_dEta_v2_gt03");
    if (h_dt_LS_nom && h_dt_v2_lt01 && h_dt_v2_01to03 && h_dt_v2_gt03) {
      draw_dEta_overlay_v2_dt_allcent(h_dt_LS_nom.get(),
                                      h_dt_v2_lt01.get(),
                                      h_dt_v2_01to03.get(),
                                      h_dt_v2_gt03.get(), isMB, r);
    } else {
      std::cerr << "Missing LS dt v2 dEta hists in cache for " << rs << std::endl;
    }
  }
}

void draw_dt_per_centrality(bool isMB)
{
  std::vector<std::unique_ptr<TF1>> fits(kNR);
  for (int r = 0; r < kNR; ++r) {
    fits[r] = load_timing_correction_fit(isMB, r);
    if (!fits[r]) return;
  }

  std::unique_ptr<TFile> fin(TFile::Open(get_input_path(isMB).c_str(), "READ"));
  if (!fin || fin->IsZombie()) {
    std::cerr << "Cannot open input: " << get_input_path(isMB) << std::endl;
    return;
  }
  TTree *tree = dynamic_cast<TTree *>(fin->Get("tree"));
  if (!tree) {
    std::cerr << "Cannot find tree 'tree' in " << get_input_path(isMB) << std::endl;
    return;
  }
  setup_tree(tree);

  const int nptbins = get_n_ptbins(isMB);

  // Per-R containers: [r][cent][pt]
  std::vector<std::vector<std::vector<std::unique_ptr<TH1D>>>> h_dt(kNR);
  std::vector<std::vector<std::vector<long>>> n_filled(
      kNR, std::vector<std::vector<long>>(nCentBins, std::vector<long>(nptbins, 0)));

  std::vector<std::vector<std::vector<std::unique_ptr<TH1D>>>> h_t(kNR);
  std::vector<std::vector<std::vector<long>>> n_filled_t(
      kNR, std::vector<std::vector<long>>(nCentBins, std::vector<long>(nptbins, 0)));

  std::vector<std::vector<std::unique_ptr<TH1D>>> h_dt_incl(kNR);
  std::vector<std::vector<std::unique_ptr<TH1D>>> h_t_incl(kNR);
  std::vector<std::vector<long>> n_filled_incl(kNR, std::vector<long>(nCentBins, 0));

  std::vector<std::vector<std::vector<std::unique_ptr<TH1D>>>> h_t_mbdcut(kNR);
  std::vector<std::vector<std::vector<long>>> n_filled_t_mbdcut(
      kNR, std::vector<std::vector<long>>(nCentBins, std::vector<long>(nptbins, 0)));
  std::vector<std::vector<std::unique_ptr<TH1D>>> h_t_mbdcut_incl(kNR);
  std::vector<std::vector<long>> n_filled_t_mbdcut_incl(kNR, std::vector<long>(nCentBins, 0));

  std::vector<std::unique_ptr<TH1D>> h_t_mbdcut1ns_incl_allcent(kNR);
  std::vector<long> n_filled_t_mbdcut1ns_incl_allcent(kNR, 0);
  std::vector<std::unique_ptr<TH1D>> h_t_vzcut_incl_allcent(kNR);
  std::vector<long> n_filled_t_vzcut_incl_allcent(kNR, 0);
  std::vector<std::unique_ptr<TH1D>> h_t_vzetacut_incl_allcent(kNR);
  std::vector<long> n_filled_t_vzetacut_incl_allcent(kNR, 0);

  std::vector<std::unique_ptr<TH1D>> h_t_LS_nom_incl_allcent(kNR);
  std::vector<std::unique_ptr<TH1D>> h_t_LS_dEta_lt03_incl_allcent(kNR);
  std::vector<std::unique_ptr<TH1D>> h_t_LS_dEta_gt03_incl_allcent(kNR);
  std::vector<std::unique_ptr<TH1D>> h_t_LS_dEta_lt03_etaboth_incl_allcent(kNR);
  std::vector<long> n_filled_LS_nom(kNR, 0);
  std::vector<long> n_filled_LS_dEta_lt03(kNR, 0);
  std::vector<long> n_filled_LS_dEta_gt03(kNR, 0);
  std::vector<long> n_filled_LS_dEta_lt03_etaboth(kNR, 0);

  std::vector<std::unique_ptr<TH1D>> h_dt_LS_nom_incl_allcent(kNR);
  std::vector<std::unique_ptr<TH1D>> h_dt_LS_dEta_lt03_incl_allcent(kNR);
  std::vector<std::unique_ptr<TH1D>> h_dt_LS_dEta_gt03_incl_allcent(kNR);
  std::vector<std::unique_ptr<TH1D>> h_dt_LS_dEta_lt03_etaboth_incl_allcent(kNR);
  std::vector<std::unique_ptr<TH1D>> h_dt_LS_dEta_v2_lt01(kNR);
  std::vector<std::unique_ptr<TH1D>> h_dt_LS_dEta_v2_01to03(kNR);
  std::vector<std::unique_ptr<TH1D>> h_dt_LS_dEta_v2_gt03(kNR);

  for (int r = 0; r < kNR; ++r) {
    const char *rs = kJetRSuffix[r];
    h_dt[r].resize(nCentBins);
    h_t[r].resize(nCentBins);
    h_dt_incl[r].resize(nCentBins);
    h_t_incl[r].resize(nCentBins);
    h_t_mbdcut[r].resize(nCentBins);
    h_t_mbdcut_incl[r].resize(nCentBins);
    for (int ic = 0; ic < nCentBins; ++ic) {
      h_dt[r][ic].reserve(nptbins);
      h_t[r][ic].reserve(nptbins);
      h_t_mbdcut[r][ic].reserve(nptbins);
      for (int ip = 0; ip < nptbins; ++ip) {
        h_dt[r][ic].emplace_back(new TH1D(Form("h_dt_dijet1_cent%d_pt%d_isMB%d_%s",
                                                ic, ip, isMB ? 1 : 0, rs),
                                           "", kNDtBins, kDtMin, kDtMax));
        h_dt[r][ic].back()->SetDirectory(nullptr);
        h_dt[r][ic].back()->Sumw2();
        h_t[r][ic].emplace_back(new TH1D(Form("h_t_dijet1_cent%d_pt%d_isMB%d_%s",
                                               ic, ip, isMB ? 1 : 0, rs),
                                          "", kNTBins, kTMin, kTMax));
        h_t[r][ic].back()->SetDirectory(nullptr);
        h_t[r][ic].back()->Sumw2();
        h_t_mbdcut[r][ic].emplace_back(new TH1D(
            Form("h_t_mbdcut_dijet1_cent%d_pt%d_isMB%d_%s", ic, ip, isMB ? 1 : 0, rs),
            "", kNTBins, kTMin, kTMax));
        h_t_mbdcut[r][ic].back()->SetDirectory(nullptr);
        h_t_mbdcut[r][ic].back()->Sumw2();
      }
      h_dt_incl[r][ic].reset(new TH1D(Form("h_dt_dijet1_cent%d_ptincl_isMB%d_%s",
                                            ic, isMB ? 1 : 0, rs),
                                       "", kNDtBins, kDtMin, kDtMax));
      h_dt_incl[r][ic]->SetDirectory(nullptr);
      h_dt_incl[r][ic]->Sumw2();
      h_t_incl[r][ic].reset(new TH1D(Form("h_t_dijet1_cent%d_ptincl_isMB%d_%s",
                                           ic, isMB ? 1 : 0, rs),
                                      "", kNTBins, kTMin, kTMax));
      h_t_incl[r][ic]->SetDirectory(nullptr);
      h_t_incl[r][ic]->Sumw2();
      h_t_mbdcut_incl[r][ic].reset(new TH1D(
          Form("h_t_mbdcut_dijet1_cent%d_ptincl_isMB%d_%s", ic, isMB ? 1 : 0, rs),
          "", kNTBins, kTMin, kTMax));
      h_t_mbdcut_incl[r][ic]->SetDirectory(nullptr);
      h_t_mbdcut_incl[r][ic]->Sumw2();
    }

    h_t_mbdcut1ns_incl_allcent[r].reset(new TH1D(
        Form("h_t_mbdcut1ns_dijet1_ptincl_allcent_isMB%d_%s", isMB ? 1 : 0, rs),
        "", kNTBins, kTMin, kTMax));
    h_t_mbdcut1ns_incl_allcent[r]->SetDirectory(nullptr);
    h_t_mbdcut1ns_incl_allcent[r]->Sumw2();

    h_t_vzcut_incl_allcent[r].reset(new TH1D(
        Form("h_t_vzcut_dijet1_ptincl_allcent_isMB%d_%s", isMB ? 1 : 0, rs),
        "", kNTBins, kTMin, kTMax));
    h_t_vzcut_incl_allcent[r]->SetDirectory(nullptr);
    h_t_vzcut_incl_allcent[r]->Sumw2();

    h_t_vzetacut_incl_allcent[r].reset(new TH1D(
        Form("h_t_vzetacut_dijet1_ptincl_allcent_isMB%d_%s", isMB ? 1 : 0, rs),
        "", kNTBins, kTMin, kTMax));
    h_t_vzetacut_incl_allcent[r]->SetDirectory(nullptr);
    h_t_vzetacut_incl_allcent[r]->Sumw2();

    auto make_t_hist = [&](const char *tag) {
      std::unique_ptr<TH1D> h(new TH1D(
          Form("h_t_%s_dijet1_ptincl_allcent_isMB%d_%s", tag, isMB ? 1 : 0, rs),
          "", kNTBins, kTMin, kTMax));
      h->SetDirectory(nullptr);
      h->Sumw2();
      return h;
    };
    h_t_LS_nom_incl_allcent[r]           = make_t_hist("LS_nom");
    h_t_LS_dEta_lt03_incl_allcent[r]     = make_t_hist("LS_dEta_lt03");
    h_t_LS_dEta_gt03_incl_allcent[r]     = make_t_hist("LS_dEta_gt03");
    h_t_LS_dEta_lt03_etaboth_incl_allcent[r] = make_t_hist("LS_dEta_lt03_etaboth");

    auto make_dt_hist = [&](const char *tag) {
      std::unique_ptr<TH1D> h(new TH1D(
          Form("h_dt_%s_dijet1_ptincl_allcent_isMB%d_%s", tag, isMB ? 1 : 0, rs),
          "", kNDtBins, kDtMin, kDtMax));
      h->SetDirectory(nullptr);
      h->Sumw2();
      return h;
    };
    h_dt_LS_nom_incl_allcent[r]           = make_dt_hist("LS_nom");
    h_dt_LS_dEta_lt03_incl_allcent[r]     = make_dt_hist("LS_dEta_lt03");
    h_dt_LS_dEta_gt03_incl_allcent[r]     = make_dt_hist("LS_dEta_gt03");
    h_dt_LS_dEta_lt03_etaboth_incl_allcent[r] = make_dt_hist("LS_dEta_lt03_etaboth");
    h_dt_LS_dEta_v2_lt01[r]      = make_dt_hist("LS_dEta_v2_lt01");
    h_dt_LS_dEta_v2_01to03[r]    = make_dt_hist("LS_dEta_v2_01to03");
    h_dt_LS_dEta_v2_gt03[r]      = make_dt_hist("LS_dEta_v2_gt03");
  }

  const Long64_t nentries = tree->GetEntries();
  for (Long64_t ie = 0; ie < nentries; ++ie) {
    tree->GetEntry(ie);
    if (ie % 200000 == 0) {
      std::cout << "Entry " << ie << " / " << nentries << " (isMB=" << isMB << ")" << std::endl;
    }
    if (!PassAnalysisEventCut(vz, mbd_nhits_south, mbd_nhits_north, mbd_charge_sum)) continue;
    const int icent = FindCentBin(centbin);
    if (icent < 0) continue;

    const bool pass_mbd_mean_cut = std::abs(mbd_mean_time) < kMbdMeanTimeCut;
    const bool pass_mbd_mean_cut_tight = std::abs(mbd_mean_time) < kMbdMeanTimeCutTight;
    const bool pass_vz_tight = std::abs(vz) < kVzCutTight;

    for (int r = 0; r < kNR; ++r) {
      if (!isdijet[r]) continue;

      const int jlead = find_jet_sub_index(r, leading_subjet_eta[r], leading_subjet_phi[r]);
      const int jsub  = find_jet_sub_index(r, subleading_subjet_eta[r], subleading_subjet_phi[r]);
      const double shift_lead = (jlead >= 0) ? fits[r]->Eval(jet_sub_emcalfrac[r][jlead]) : 0.0;
      const double shift_sub  = (jsub  >= 0) ? fits[r]->Eval(jet_sub_emcalfrac[r][jsub])  : 0.0;
      const double t_lead = leading_subjet_mbd_time[r]    - shift_lead;
      const double t_sub  = subleading_subjet_mbd_time[r] - shift_sub;
      const double dt = t_lead - t_sub;

      const double dijet_dEta = std::abs(leading_subjet_eta[r] - subleading_subjet_eta[r]);

      for (int j = 0; j < nJetsSub[r]; ++j) {
        if (std::abs(jet_sub_eta[r][j]) >= jet_eta_cut_r[r]) continue;
        const double pt_corr = ApplyOOInSituJESCorrection(jet_sub_calib_pt[r][j], r);
        const double t_corr =
            jet_sub_mbd_time[r][j] - fits[r]->Eval(jet_sub_emcalfrac[r][j]);

        const int ipt = find_timing_ptbin(pt_corr, isMB);
        if (ipt >= 0) {
          h_dt[r][icent][ipt]->Fill(dt);
          n_filled[r][icent][ipt] += 1;
          h_t[r][icent][ipt]->Fill(t_corr);
          n_filled_t[r][icent][ipt] += 1;
          if (pass_mbd_mean_cut) {
            h_t_mbdcut[r][icent][ipt]->Fill(t_corr);
            n_filled_t_mbdcut[r][icent][ipt] += 1;
          }
        }

        if (pt_corr > kInclusivePtCut) {
          h_dt_incl[r][icent]->Fill(dt);
          h_t_incl[r][icent]->Fill(t_corr);
          n_filled_incl[r][icent] += 1;
          if (pass_mbd_mean_cut) {
            h_t_mbdcut_incl[r][icent]->Fill(t_corr);
            n_filled_t_mbdcut_incl[r][icent] += 1;
          }
          if (pass_mbd_mean_cut_tight) {
            h_t_mbdcut1ns_incl_allcent[r]->Fill(t_corr);
            n_filled_t_mbdcut1ns_incl_allcent[r] += 1;
          }
          if (pass_vz_tight) {
            h_t_vzcut_incl_allcent[r]->Fill(t_corr);
            n_filled_t_vzcut_incl_allcent[r] += 1;
            if (std::abs(leading_subjet_eta[r])    < kEtaCutTight &&
                std::abs(subleading_subjet_eta[r]) < kEtaCutTight) {
              h_t_vzetacut_incl_allcent[r]->Fill(t_corr);
              n_filled_t_vzetacut_incl_allcent[r] += 1;
            }
          }
        }
      }

      const double pt_lead_corr =
          ApplyOOInSituJESCorrection(leading_subjet_pt_calib[r], r);
      if (pt_lead_corr > kInclusivePtCut) {
        h_t_LS_nom_incl_allcent[r]->Fill(t_lead);
        h_t_LS_nom_incl_allcent[r]->Fill(t_sub);
        h_dt_LS_nom_incl_allcent[r]->Fill(dt);
        n_filled_LS_nom[r] += 2;

        if (dijet_dEta < kDEtaV2Lo) {
          h_dt_LS_dEta_v2_lt01[r]->Fill(dt);
        } else if (dijet_dEta < kDEtaV2Hi) {
          h_dt_LS_dEta_v2_01to03[r]->Fill(dt);
        } else {
          h_dt_LS_dEta_v2_gt03[r]->Fill(dt);
        }
        if (dijet_dEta < kDEtaSplit) {
          h_t_LS_dEta_lt03_incl_allcent[r]->Fill(t_lead);
          h_t_LS_dEta_lt03_incl_allcent[r]->Fill(t_sub);
          h_dt_LS_dEta_lt03_incl_allcent[r]->Fill(dt);
          n_filled_LS_dEta_lt03[r] += 2;
          if (std::abs(leading_subjet_eta[r])    < kEtaLeadSubleadCut &&
              std::abs(subleading_subjet_eta[r]) < kEtaLeadSubleadCut) {
            h_t_LS_dEta_lt03_etaboth_incl_allcent[r]->Fill(t_lead);
            h_t_LS_dEta_lt03_etaboth_incl_allcent[r]->Fill(t_sub);
            h_dt_LS_dEta_lt03_etaboth_incl_allcent[r]->Fill(dt);
            n_filled_LS_dEta_lt03_etaboth[r] += 2;
          }
        } else {
          h_t_LS_dEta_gt03_incl_allcent[r]->Fill(t_lead);
          h_t_LS_dEta_gt03_incl_allcent[r]->Fill(t_sub);
          h_dt_LS_dEta_gt03_incl_allcent[r]->Fill(dt);
          n_filled_LS_dEta_gt03[r] += 2;
        }
      }
    }
  }

  const std::string plot_dir = get_plot_dir(isMB);
  gSystem->mkdir(plot_dir.c_str(), true);

  // Save raw hists for reference (all R merged into one file)
  const std::string out_root =
      Form("%s/h_dijet1_subjet_dt_isMB%d.root", plot_dir.c_str(), isMB ? 1 : 0);
  TFile fout(out_root.c_str(), "RECREATE");
  for (int r = 0; r < kNR; ++r) {
    for (int ic = 0; ic < nCentBins; ++ic) {
      for (int ip = 0; ip < nptbins; ++ip) {
        h_dt[r][ic][ip]->Write();
      }
      h_dt_incl[r][ic]->Write();
    }
  }
  fout.Close();

  const std::string out_root_t =
      Form("%s/h_dijet1_subjet_t_isMB%d.root", plot_dir.c_str(), isMB ? 1 : 0);
  TFile fout_t(out_root_t.c_str(), "RECREATE");
  for (int r = 0; r < kNR; ++r) {
    for (int ic = 0; ic < nCentBins; ++ic) {
      for (int ip = 0; ip < nptbins; ++ip) {
        h_t[r][ic][ip]->Write();
      }
      h_t_incl[r][ic]->Write();
    }
  }
  fout_t.Close();

  const std::string out_root_t_mbdcut =
      Form("%s/h_dijet1_subjet_t_mbdmeancut3ns_isMB%d.root",
           plot_dir.c_str(), isMB ? 1 : 0);
  TFile fout_t_mbdcut(out_root_t_mbdcut.c_str(), "RECREATE");
  for (int r = 0; r < kNR; ++r) {
    for (int ic = 0; ic < nCentBins; ++ic) {
      for (int ip = 0; ip < nptbins; ++ip) {
        h_t_mbdcut[r][ic][ip]->Write();
      }
      h_t_mbdcut_incl[r][ic]->Write();
    }
    h_t_mbdcut1ns_incl_allcent[r]->Write();
  }
  fout_t_mbdcut.Close();

  const std::string out_root_vzetacut =
      Form("%s/h_dijet1_subjet_t_vzetacut_isMB%d.root",
           plot_dir.c_str(), isMB ? 1 : 0);
  TFile fout_vzetacut(out_root_vzetacut.c_str(), "RECREATE");
  for (int r = 0; r < kNR; ++r) {
    h_t_vzcut_incl_allcent[r]                ->Write();
    h_t_vzetacut_incl_allcent[r]             ->Write();
    h_t_LS_nom_incl_allcent[r]               ->Write();
    h_t_LS_dEta_lt03_incl_allcent[r]         ->Write();
    h_t_LS_dEta_gt03_incl_allcent[r]         ->Write();
    h_t_LS_dEta_lt03_etaboth_incl_allcent[r] ->Write();
    h_dt_LS_nom_incl_allcent[r]               ->Write();
    h_dt_LS_dEta_lt03_incl_allcent[r]         ->Write();
    h_dt_LS_dEta_gt03_incl_allcent[r]         ->Write();
    h_dt_LS_dEta_lt03_etaboth_incl_allcent[r] ->Write();
    h_dt_LS_dEta_v2_lt01[r]                   ->Write();
    h_dt_LS_dEta_v2_01to03[r]                 ->Write();
    h_dt_LS_dEta_v2_gt03[r]                   ->Write();
  }
  fout_vzetacut.Close();

  for (int r = 0; r < kNR; ++r) {
    draw_dt_plots(h_dt[r], n_filled[r], isMB, r, false);
    draw_dt_plots(h_dt[r], n_filled[r], isMB, r, true);
    draw_t_plots(h_t[r], n_filled_t[r], isMB, r, false);
    draw_t_plots(h_t[r], n_filled_t[r], isMB, r, true);
    draw_inclusive_plot(h_dt_incl[r], n_filled_incl[r], isMB, r, true,  false);
    draw_inclusive_plot(h_dt_incl[r], n_filled_incl[r], isMB, r, true,  true);
    draw_inclusive_plot(h_t_incl[r],  n_filled_incl[r], isMB, r, false, false);
    draw_inclusive_plot(h_t_incl[r],  n_filled_incl[r], isMB, r, false, true);
    draw_inclusive_fit_per_centrality(h_dt_incl[r], n_filled_incl[r], isMB, r, true);
    draw_inclusive_fit_per_centrality(h_t_incl[r],  n_filled_incl[r], isMB, r, false);

    draw_t_plots(h_t_mbdcut[r], n_filled_t_mbdcut[r], isMB, r, false, true);
    draw_t_plots(h_t_mbdcut[r], n_filled_t_mbdcut[r], isMB, r, true,  true);
    draw_inclusive_plot(h_t_mbdcut_incl[r], n_filled_t_mbdcut_incl[r], isMB, r, false, false, true);
    draw_inclusive_plot(h_t_mbdcut_incl[r], n_filled_t_mbdcut_incl[r], isMB, r, false, true,  true);
    draw_mbdcut_overlay_allcent(h_t_incl[r], h_t_mbdcut_incl[r],
                                h_t_mbdcut1ns_incl_allcent[r].get(), isMB, r);
    draw_vzetacut_overlay_allcent(h_t_incl[r],
                                  h_t_vzcut_incl_allcent[r].get(),
                                  h_t_vzetacut_incl_allcent[r].get(), isMB, r);
    draw_dEta_overlay_allcent(h_t_LS_nom_incl_allcent[r].get(),
                              h_t_LS_dEta_lt03_incl_allcent[r].get(),
                              h_t_LS_dEta_gt03_incl_allcent[r].get(),
                              h_t_LS_dEta_lt03_etaboth_incl_allcent[r].get(),
                              isMB, r, false);
    draw_dEta_overlay_allcent(h_dt_LS_nom_incl_allcent[r].get(),
                              h_dt_LS_dEta_lt03_incl_allcent[r].get(),
                              h_dt_LS_dEta_gt03_incl_allcent[r].get(),
                              h_dt_LS_dEta_lt03_etaboth_incl_allcent[r].get(),
                              isMB, r, true);
    draw_dEta_overlay_v2_dt_allcent(h_dt_LS_nom_incl_allcent[r].get(),
                                    h_dt_LS_dEta_v2_lt01[r].get(),
                                    h_dt_LS_dEta_v2_01to03[r].get(),
                                    h_dt_LS_dEta_v2_gt03[r].get(), isMB, r);
  }
}

}  // namespace

void drawDijetSubjetMbdTimeDiff(int trigger_mode = 0, bool redraw_only = false)
{
  gStyle->SetOptStat(0);
  gStyle->SetEndErrorSize(0);

  auto run = [redraw_only](bool isMB) {
    if (redraw_only) redraw_from_cached(isMB);
    else             draw_dt_per_centrality(isMB);
  };

  if (trigger_mode == 0 || trigger_mode == 2) run(false);
  if (trigger_mode == 1 || trigger_mode == 2) run(true);
}
