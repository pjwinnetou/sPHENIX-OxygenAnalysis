// Re-runs the dijet1 subjet t^{corr} fill but only for events with |dt|<3 ns.
// Produces:
//   dijet1_{trig}/h_dijet1_subjet_t_dtcut3ns_isMB{0,1}.root
//   dijet1_{trig}/c_dijet1_subjet_t_dtcut_ptincl_isMB{0,1}_logy.pdf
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

constexpr int kNTBins = 200;
constexpr double kTMin = -40.0;
constexpr double kTMax = 40.0;
constexpr double kInclusivePtCut = 16.0;
constexpr double kDtCutValue = 3.0;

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
  std::unique_ptr<TF1> clone(
      static_cast<TF1 *>(fit->Clone("f_timing_shift_dijet1_loaded")));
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
    if (dr2 < best_dr2) { best_dr2 = dr2; best = j; }
  }
  return best;
}

void setup_tree(TTree *tree)
{
  jettreesetup(tree, false);
  tree->SetBranchStatus("*", 0);
  const std::vector<const char *> needed = {
      "vz", "mbd_charge_sum", "mbd_nhits_south", "mbd_nhits_north",
      "nJetsSub",
      "jet_sub_eta", "jet_sub_phi", "jet_sub_calib_pt",
      "jet_sub_emcalfrac", "jet_sub_mbd_time",
      "isdijet",
      "leading_subjet_eta", "leading_subjet_phi", "leading_subjet_mbd_time",
      "subleading_subjet_eta", "subleading_subjet_phi", "subleading_subjet_mbd_time"};
  for (const char *b : needed) {
    if (tree->GetBranch(b)) tree->SetBranchStatus(b, 1);
  }
}

void draw_inclusive_dtcut(std::vector<std::unique_ptr<TH1D>> &h,
                          const std::vector<long> &n_filled,
                          bool isMB)
{
  const std::string plot_dir = get_plot_dir(isMB);
  gSystem->mkdir(plot_dir.c_str(), true);

  double ymax = 0.0;
  for (int ic = 0; ic < nCentBins; ++ic) {
    TH1D *hh = h[ic].get();
    if (!hh || hh->Integral() <= 0) continue;
    hh->Scale(1.0 / hh->Integral());
    if (hh->GetMaximum() > ymax) ymax = hh->GetMaximum();
  }
  if (ymax <= 0.0) return;

  const std::string cname =
      Form("c_dijet1_subjet_t_dtcut_ptincl_isMB%d_logy", isMB ? 1 : 0);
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

  TH1D *frame = new TH1D(
      Form("h_t_frame_dtcut_ptincl_isMB%d_logy", isMB ? 1 : 0),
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
  drawText(Form("|#eta^{jet}| < %.1f", jet_eta_cut), xpos, ypos - 3 * ydiff, 1, 14);
  drawText("dijet1 selection",      xpos, ypos - 4 * ydiff, 1, 14);
  drawText("t^{corr} applied",      xpos, ypos - 5 * ydiff, 1, 14);
  drawText(Form("p_{T}^{jet} > %.0f GeV", kInclusivePtCut),
           xpos, ypos - 6 * ydiff, 1, 14);
  drawText(Form("Trigger: %s", get_trigger_string(isMB).c_str()),
           xpos, ypos - 7 * ydiff, 1, 14);
  drawText(Form("|#Deltat| < %.0f ns", kDtCutValue),
           xpos, ypos - 8 * ydiff, kAzure + 2, 14);

  canvas.SaveAs(Form("%s/%s.pdf", plot_dir.c_str(), cname.c_str()));
  delete frame;
}

}  // namespace

void drawSubjetTDtCut(bool isMB = false)
{
  std::unique_ptr<TF1> fit = load_timing_correction_fit(isMB);
  if (!fit) return;

  std::unique_ptr<TFile> fin(TFile::Open(get_input_path(isMB).c_str(), "READ"));
  if (!fin || fin->IsZombie()) {
    std::cerr << "Cannot open input " << get_input_path(isMB) << std::endl;
    return;
  }
  TTree *tree = dynamic_cast<TTree *>(fin->Get("tree"));
  if (!tree) {
    std::cerr << "Cannot find tree 'tree'" << std::endl;
    return;
  }
  setup_tree(tree);

  std::vector<std::unique_ptr<TH1D>> h_t_dtcut_incl(nCentBins);
  std::vector<long> n_filled_incl(nCentBins, 0);
  for (int ic = 0; ic < nCentBins; ++ic) {
    h_t_dtcut_incl[ic].reset(new TH1D(
        Form("h_t_dtcut3ns_dijet1_cent%d_ptincl_isMB%d", ic, isMB ? 1 : 0),
        "", kNTBins, kTMin, kTMax));
    h_t_dtcut_incl[ic]->SetDirectory(nullptr);
    h_t_dtcut_incl[ic]->Sumw2();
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
    const double t_lead = leading_subjet_mbd_time   - shift_lead;
    const double t_sub  = subleading_subjet_mbd_time - shift_sub;
    const double dt = t_lead - t_sub;

    if (std::abs(dt) >= kDtCutValue) continue;

    for (int j = 0; j < nJetsSub; ++j) {
      if (std::abs(jet_sub_eta[j]) >= jet_eta_cut) continue;
      const double pt_corr = ApplyOOInSituJESCorrection(jet_sub_calib_pt[j]);
      if (pt_corr <= kInclusivePtCut) continue;
      const double t_corr =
          jet_sub_mbd_time[j] - fit->Eval(jet_sub_emcalfrac[j]);
      h_t_dtcut_incl[icent]->Fill(t_corr);
      n_filled_incl[icent] += 1;
    }
  }

  const std::string plot_dir = get_plot_dir(isMB);
  gSystem->mkdir(plot_dir.c_str(), true);

  const std::string out_root =
      Form("%s/h_dijet1_subjet_t_dtcut3ns_isMB%d.root",
           plot_dir.c_str(), isMB ? 1 : 0);
  TFile fout(out_root.c_str(), "RECREATE");
  for (int ic = 0; ic < nCentBins; ++ic) h_t_dtcut_incl[ic]->Write();
  fout.Close();
  std::cout << "Wrote " << out_root << std::endl;

  draw_inclusive_dtcut(h_t_dtcut_incl, n_filled_incl, isMB);
}
