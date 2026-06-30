#include "TCanvas.h"
#include "TFile.h"
#include "TH2D.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TTree.h"

#include <iostream>
#include <string>
#include <vector>

#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "../Headers/analysiscuts.h"
#include "../Headers/basicplotutils.h"
#include "../Headers/jettreesetup.h"

namespace {

constexpr double kTimingPtBins[] = {19, 25, 30, 40, 50, 60, 70};
constexpr int kNTimingPtBins = sizeof(kTimingPtBins) / sizeof(double) - 1;

struct SelectionConfig {
  std::string tag;
  std::string display_label;
  bool apply_dijet = false;
};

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

void style_histogram(TH2D *hist)
{
  hist->SetDirectory(nullptr);
  hist->GetXaxis()->SetTitle("Jet time - MBD mean time (ns)");
  hist->GetYaxis()->SetTitle("E_{EMCal}/E_{jet}");
  hist->GetXaxis()->CenterTitle();
  hist->GetYaxis()->CenterTitle();
  hist->GetXaxis()->SetRangeUser(-40.0, 40.0);
  hist->GetYaxis()->SetRangeUser(0.0, 1.0);
}

void draw_plot(TH2D *hist,
               const SelectionConfig &config,
               const int ptbin,
               const bool isMB,
               const std::string &plot_dir)
{
  const std::string canvas_name = Form("c_sub_jet_emcalfrac_vs_mbd_time_%s_ptbin%d_isMB%d",
                                       config.tag.c_str(), ptbin, isMB ? 1 : 0);

  TCanvas canvas(canvas_name.c_str(), "", 760, 620);
  canvas.cd();
  canvas.SetTicks(1, 1);
  canvas.SetLeftMargin(0.13);
  canvas.SetRightMargin(0.14);
  canvas.SetTopMargin(0.06);
  canvas.SetBottomMargin(0.11);
  canvas.SetLogz();

  style_histogram(hist);
  hist->SetMinimum(1.0);
  hist->Draw("colz");
  hist->GetZaxis()->SetLabelSize(0.035);
  hist->GetZaxis()->SetTitle("");

  drawText("#bf{#it{sPHENIX}} Internal", 0.64, 0.89, 1, 18);
  drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", 0.64, 0.83, 1, 18);
  drawText(Form("%.0f < p_{T}^{jet} < %.0f GeV",kTimingPtBins[ptbin], kTimingPtBins[ptbin + 1]), 0.64, 0.78, 1, 14);
  drawText(Form("|#eta^{jet}| < %.1f", jet_eta_cut), 0.64, 0.72, 1, 14);
  drawText(Form("%s", config.display_label.c_str()), 0.64, 0.66, 1, 14);

  canvas.SaveAs(Form("%s/%s.pdf", plot_dir.c_str(), canvas_name.c_str()));
}

}  // namespace

void drawSubjetEmcalFracVsTiming2D(bool isMB = false)
{
  gStyle->SetOptStat(0);
  TH1::SetDefaultSumw2();

  const std::string trigger_str = isMB ? "MB" : "jet12";
  const std::string input_path =
      Form("../Skimmer/outree_skimjet_data_trigger_%s_merged.root", trigger_str.c_str());

  TFile *fin = TFile::Open(input_path.c_str(), "READ");
  if (!fin || fin->IsZombie()) {
    std::cerr << "Cannot open input file: " << input_path << std::endl;
    if (fin) fin->Close();
    return;
  }

  TTree *tree = static_cast<TTree *>(fin->Get("tree"));
  if (!tree) {
    std::cerr << "Cannot find tree in input file: " << input_path << std::endl;
    fin->Close();
    return;
  }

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

  const std::vector<SelectionConfig> configs = {
      {"dijet0", "No dijet cut", false},
      {"dijet1", "Dijet selection", true},
  };

  gSystem->mkdir("plots", true);

  std::vector<std::vector<TH2D *>> hists;
  hists.reserve(configs.size());

  for (const SelectionConfig &config : configs) {
    std::vector<TH2D *> config_hists;
    config_hists.reserve(kNTimingPtBins);
    for (int ipt = 0; ipt < kNTimingPtBins; ++ipt) {
      TH2D *hist = new TH2D(Form("h_sub_jet_emcalfrac_vs_mbd_time_%s_ptbin%d", config.tag.c_str(), ipt),"",200, -40.0, 40.0,100, 0.0, 1.0);
      config_hists.push_back(hist);
    }
    hists.push_back(config_hists);
  }

  const Long64_t nentries = tree->GetEntries();
  for (Long64_t ientry = 0; ientry < nentries; ++ientry) {
    tree->GetEntry(ientry);
    if (ientry % 100000 == 0) {
      std::cout << "Processing entry " << ientry << " / " << nentries << std::endl;
    }

    if (!PassAnalysisEventCut(vz, mbd_nhits_south, mbd_nhits_north, mbd_charge_sum)) continue;
    if (FindCentBin(mbd_charge_sum) == -1) continue;
    if (!event_has_accepted_jet()) continue;

    for (size_t iconfig = 0; iconfig < configs.size(); ++iconfig) {
      const SelectionConfig &config = configs[iconfig];
      if (config.apply_dijet && !isdijet) continue;
      if (!config.apply_dijet && isdijet) continue;

      for (int j = 0; j < nJetsSub; ++j) {
        if (std::abs(jet_sub_eta[j]) >= jet_eta_cut) continue;
        const int ptbin = find_timing_ptbin(ApplyOOInSituJESCorrection(jet_sub_calib_pt[j]));
        if (ptbin < 0) continue;

        hists[iconfig][ptbin]->Fill(jet_sub_mbd_time[j], jet_sub_emcalfrac[j]);
      }
    }
  }

  for (size_t iconfig = 0; iconfig < configs.size(); ++iconfig) {
    const SelectionConfig &config = configs[iconfig];
    const std::string plot_dir = Form("plots/%s", config.tag.c_str());
    gSystem->mkdir(plot_dir.c_str(), true);

    for (int ipt = 0; ipt < kNTimingPtBins; ++ipt) {
      draw_plot(hists[iconfig][ipt], config, ipt, isMB, plot_dir);
      delete hists[iconfig][ipt];
    }
  }

  fin->Close();
}
