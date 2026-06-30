// 2D plots of jet MBD time (after emfrac timing-shift correction) vs dijet Δt,
// for dijet1 selection, per (centrality, jet pT bin).
// Fills follow the emcalfrac convention: loop over ALL subjets in each dijet
// event, bin by each subjet's own JES-corrected calib pT. dt is the per-event
// leading - subleading Δt (same dt value used for every subjet in that event).
// Outputs: dijet1_jet12/c_dijet1_subjet_time_vs_dt_cent{ic}_pt{ip}_isMB{0,1}.pdf
#include "TCanvas.h"
#include "TFile.h"
#include "TF1.h"
#include "TH2D.h"
#include "TLegend.h"
#include "TLine.h"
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
constexpr int kNTBins = 120;
constexpr double kTMin = -30.0;
constexpr double kTMax = 30.0;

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

std::unique_ptr<TF1> load_timing_correction_fit(bool isMB)
{
  const std::string path = get_correction_root_path(isMB);
  std::unique_ptr<TFile> fin(TFile::Open(path.c_str(), "READ"));
  if (!fin || fin->IsZombie()) {
    std::cerr << "Cannot open correction file: " << path << std::endl;
    return nullptr;
  }
  TF1 *fit = dynamic_cast<TF1 *>(fin->Get("f_timing_shift_dijet1"));
  if (!fit) {
    std::cerr << "Cannot find f_timing_shift_dijet1 in " << path << std::endl;
    return nullptr;
  }
  std::unique_ptr<TF1> clone(static_cast<TF1 *>(fit->Clone("f_timing_shift_dijet1_loaded")));
  return clone;
}

int find_jet_sub_index(double target_eta, double target_phi)
{
  constexpr double kTol = 1e-3;
  int best = -1;
  double best_dr2 = kTol * kTol;
  for (int j = 0; j < nJetsSub; ++j) {
    const double deta = jet_sub_eta[j] - target_eta;
    double dphi = jet_sub_phi[j] - target_phi;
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
  const std::vector<const char *> needed = {
      "vz",
      "mbd_charge_sum",
      "mbd_nhits_south",
      "mbd_nhits_north",
      "nJets",
      "nJetsSub",
      "jet_sub_eta",
      "jet_sub_phi",
      "jet_sub_calib_pt",
      "jet_sub_mbd_time",
      "jet_sub_emcalfrac",
      "isdijet",
      "leading_subjet_eta",
      "leading_subjet_phi",
      "leading_subjet_mbd_time",
      "leading_subjet_pt_calib",
      "subleading_subjet_eta",
      "subleading_subjet_phi",
      "subleading_subjet_mbd_time",
      "subleading_subjet_pt_calib"};
  for (const char *b : needed) {
    if (tree->GetBranch(b)) tree->SetBranchStatus(b, 1);
  }
}

void draw_time_vs_dt_plots(
    std::vector<std::vector<std::unique_ptr<TH2D>>> &h2,
    const std::vector<std::vector<long>> &n_filled,
    bool isMB)
{
  const double *ptbins = get_ptbins(isMB);
  const int nptbins = get_n_ptbins(isMB);
  const std::string plot_dir = get_plot_dir(isMB);
  gSystem->mkdir(plot_dir.c_str(), true);

  for (int ic = 0; ic < nCentBins; ++ic) {
    for (int ip = 0; ip < nptbins; ++ip) {
      TH2D *h = h2[ic][ip].get();
      if (!h || h->Integral() <= 0) continue;

      const std::string cname =
          Form("c_dijet1_subjet_time_vs_dt_cent%d_pt%d_isMB%d",
               ic, ip, isMB ? 1 : 0);
      TCanvas canvas(cname.c_str(), "", 760, 620);
      canvas.cd();
      canvas.SetTicks(1, 1);
      canvas.SetLeftMargin(0.13);
      canvas.SetRightMargin(0.13);
      canvas.SetTopMargin(0.06);
      canvas.SetBottomMargin(0.11);
      canvas.SetLogz();

      h->SetStats(0);
      h->GetXaxis()->SetTitle(
          "#Deltat = t^{corr}_{lead subjet} - t^{corr}_{sublead subjet} (ns)");
      h->GetYaxis()->SetTitle("Jet t^{corr}_{MBD} (ns)");
      h->GetXaxis()->CenterTitle();
      h->GetYaxis()->CenterTitle();
      h->GetXaxis()->SetTitleOffset(1.2);
      h->GetYaxis()->SetTitleOffset(1.2);
      h->Draw("COLZ");

      dashedLine(-kSubJetMbdTimeCut, kTMin, -kSubJetMbdTimeCut, kTMax,
                 kGray + 2, 2);
      dashedLine( kSubJetMbdTimeCut, kTMin,  kSubJetMbdTimeCut, kTMax,
                  kGray + 2, 2);
      dashedLine(kDtMin, -kSubJetMbdTimeCut, kDtMax, -kSubJetMbdTimeCut,
                 kGray + 2, 2);
      dashedLine(kDtMin,  kSubJetMbdTimeCut, kDtMax,  kSubJetMbdTimeCut,
                 kGray + 2, 2);

      const float xpos = 0.16;
      const float ypos = 0.88;
      const float ydiff = 0.05;
      drawText("#bf{#it{sPHENIX}} Internal", xpos, ypos, 1, 18);
      drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", xpos, ypos - ydiff, 1, 18);
      drawText(Form("Cent. %s", cent_str[ic].c_str()), xpos, ypos - 2 * ydiff, 1, 14);
      drawText(Form("|#eta^{jet}| < %.1f", jet_eta_cut), xpos, ypos - 3 * ydiff, 1, 14);
      drawText("dijet1 selection", xpos, ypos - 4 * ydiff, 1, 14);
      drawText("t^{corr} applied", xpos, ypos - 5 * ydiff, 1, 14);
      drawText(Form("%.0f < p_{T}^{lead jet} < %.0f GeV", ptbins[ip], ptbins[ip + 1]),
               xpos, ypos - 6 * ydiff, 1, 14);
      drawText(Form("Trigger: %s", get_trigger_string(isMB).c_str()),
               xpos, ypos - 7 * ydiff, 1, 14);
      drawText(Form("N = %ld", n_filled[ic][ip]),
               xpos, ypos - 8 * ydiff, 1, 14);

      canvas.SaveAs(Form("%s/%s.pdf", plot_dir.c_str(), cname.c_str()));
    }
  }
}

void run_time_vs_dt(bool isMB)
{
  auto fit = load_timing_correction_fit(isMB);
  if (!fit) return;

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

  std::vector<std::vector<std::unique_ptr<TH2D>>> h2(nCentBins);
  std::vector<std::vector<long>> n_filled(nCentBins, std::vector<long>(nptbins, 0));
  for (int ic = 0; ic < nCentBins; ++ic) {
    h2[ic].reserve(nptbins);
    for (int ip = 0; ip < nptbins; ++ip) {
      h2[ic].emplace_back(new TH2D(
          Form("h_dijet1_subjet_time_vs_dt_cent%d_pt%d_isMB%d",
               ic, ip, isMB ? 1 : 0),
          "",
          kNDtBins, kDtMin, kDtMax,
          kNTBins,  kTMin,  kTMax));
      h2[ic].back()->SetDirectory(nullptr);
      h2[ic].back()->Sumw2();
    }
  }

  const Long64_t nentries = tree->GetEntries();
  for (Long64_t ie = 0; ie < nentries; ++ie) {
    tree->GetEntry(ie);
    if (ie % 200000 == 0) {
      std::cout << "Entry " << ie << " / " << nentries
                << " (isMB=" << isMB << ")" << std::endl;
    }
    if (!PassAnalysisEventCut(vz, mbd_nhits_south, mbd_nhits_north, mbd_charge_sum)) continue;
    const int icent = FindCentBin(mbd_charge_sum);
    if (icent < 0) continue;
    if (!isdijet) continue;

    const int jlead = find_jet_sub_index(leading_subjet_eta, leading_subjet_phi);
    const int jsub  = find_jet_sub_index(subleading_subjet_eta, subleading_subjet_phi);
    const double shift_lead = (jlead >= 0) ? fit->Eval(jet_sub_emcalfrac[jlead]) : 0.0;
    const double shift_sub  = (jsub  >= 0) ? fit->Eval(jet_sub_emcalfrac[jsub])  : 0.0;
    const double t_lead_evt = leading_subjet_mbd_time    - shift_lead;
    const double t_sub_evt  = subleading_subjet_mbd_time - shift_sub;
    const double dt = t_lead_evt - t_sub_evt;

    for (int j = 0; j < nJetsSub; ++j) {
      if (std::abs(jet_sub_eta[j]) >= jet_eta_cut) continue;
      const int ipt = find_timing_ptbin(
          ApplyOOInSituJESCorrection(jet_sub_calib_pt[j]), isMB);
      if (ipt < 0) continue;
      const double t_j = jet_sub_mbd_time[j] - fit->Eval(jet_sub_emcalfrac[j]);
      h2[icent][ipt]->Fill(dt, t_j);
      n_filled[icent][ipt] += 1;
    }
  }

  const std::string plot_dir = get_plot_dir(isMB);
  gSystem->mkdir(plot_dir.c_str(), true);

  const std::string out_root =
      Form("%s/h_dijet1_subjet_time_vs_dt_isMB%d.root",
           plot_dir.c_str(), isMB ? 1 : 0);
  TFile fout(out_root.c_str(), "RECREATE");
  for (int ic = 0; ic < nCentBins; ++ic) {
    for (int ip = 0; ip < nptbins; ++ip) {
      h2[ic][ip]->Write();
    }
  }
  fout.Close();

  draw_time_vs_dt_plots(h2, n_filled, isMB);
}

void redraw_from_cached(bool isMB)
{
  const int nptbins = get_n_ptbins(isMB);
  const std::string in_root =
      Form("%s/h_dijet1_subjet_time_vs_dt_isMB%d.root",
           get_plot_dir(isMB).c_str(), isMB ? 1 : 0);
  std::unique_ptr<TFile> fin(TFile::Open(in_root.c_str(), "READ"));
  if (!fin || fin->IsZombie()) {
    std::cerr << "Cannot open cached file: " << in_root << std::endl;
    return;
  }
  std::vector<std::vector<std::unique_ptr<TH2D>>> h2(nCentBins);
  std::vector<std::vector<long>> n_filled(nCentBins, std::vector<long>(nptbins, 0));
  for (int ic = 0; ic < nCentBins; ++ic) {
    h2[ic].reserve(nptbins);
    for (int ip = 0; ip < nptbins; ++ip) {
      TH2D *src = dynamic_cast<TH2D *>(fin->Get(
          Form("h_dijet1_subjet_time_vs_dt_cent%d_pt%d_isMB%d",
               ic, ip, isMB ? 1 : 0)));
      if (!src) {
        std::cerr << "Missing hist for cent" << ic << " pt" << ip << std::endl;
        h2[ic].emplace_back(nullptr);
        continue;
      }
      std::unique_ptr<TH2D> clone(static_cast<TH2D *>(src->Clone()));
      clone->SetDirectory(nullptr);
      n_filled[ic][ip] = static_cast<long>(clone->GetEntries());
      h2[ic].emplace_back(std::move(clone));
    }
  }
  draw_time_vs_dt_plots(h2, n_filled, isMB);
}

}  // namespace

void drawDijetSubjetTimeVsDt2D(int trigger_mode = 0, bool redraw_only = false)
{
  // trigger_mode: 0 = jet12 only, 1 = MB only, 2 = both
  // redraw_only: skip the event loop and re-draw from cached
  gStyle->SetOptStat(0);
  gStyle->SetPalette(kBird);

  auto run = [redraw_only](bool isMB) {
    if (redraw_only) redraw_from_cached(isMB);
    else             run_time_vs_dt(isMB);
  };

  if (trigger_mode == 0 || trigger_mode == 2) run(false);
  if (trigger_mode == 1 || trigger_mode == 2) run(true);
}
