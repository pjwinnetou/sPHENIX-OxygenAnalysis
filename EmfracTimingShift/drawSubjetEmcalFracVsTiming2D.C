#include "TCanvas.h"
#include "TFile.h"
#include "TH2D.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TTree.h"

#include <iostream>
#include <string>
#include <vector>

#include <sys/wait.h>
#include <unistd.h>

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
               int r,
               const std::string &plot_dir)
{
  const std::string canvas_name = Form("c_sub_jet_emcalfrac_vs_mbd_time_%s_ptbin%d_isMB%d_%s",
                                       config.tag.c_str(), ptbin, isMB ? 1 : 0, kJetRSuffix[r]);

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
  drawText(Form("|#eta^{jet}| < %.1f", jet_eta_cut_r[r]), 0.64, 0.72, 1, 14);
  drawText(Form("%s", config.display_label.c_str()), 0.64, 0.66, 1, 14);
  drawText(Form("anti-k_{T} R = %.1f", kJetR[r]), 0.64, 0.60, 1, 14);

  canvas.SaveAs(Form("%s/%s.pdf", plot_dir.c_str(), canvas_name.c_str()));
}

}  // namespace

void drawSubjetEmcalFracVsTiming2D(bool isMB = false, int nworkers = 60)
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

  auto setup_tree = [](TTree *t) {
    jettreesetup(t, false);
    t->SetBranchStatus("*", 0);
    const std::vector<const char *> common_branches = {
        "vz",
        "centbin",
        "mbd_charge_sum",
        "mbd_nhits_south",
        "mbd_nhits_north",
        "isdijet"};
    for (const char *b : common_branches) {
      if (t->GetBranch(b)) t->SetBranchStatus(b, 1);
    }
    for (int r = 0; r < kNR; ++r) {
      const char *s = kJetRSuffix[r];
      const std::vector<const char *> per_r = {
          Form("nJetsSub_%s", s),
          Form("jet_sub_%s_eta", s),
          Form("jet_sub_%s_mbd_time", s),
          Form("jet_sub_%s_calib_pt", s),
          Form("jet_sub_%s_emcalfrac", s)};
      for (const char *b : per_r) {
        if (t->GetBranch(b)) t->SetBranchStatus(b, 1);
      }
    }
  };
  setup_tree(tree);

  const std::vector<SelectionConfig> configs = {
      {"dijet0", "No dijet cut", false},
      {"dijet1", "Dijet selection", true},
  };

  gSystem->mkdir("plots", true);

  // hists[iconfig][r][ptbin]
  auto make_hists = [&configs]() {
    std::vector<std::vector<std::vector<TH2D *>>> out;
    out.reserve(configs.size());
    for (const SelectionConfig &config : configs) {
      std::vector<std::vector<TH2D *>> config_hists(kNR);
      for (int r = 0; r < kNR; ++r) {
        config_hists[r].reserve(kNTimingPtBins);
        for (int ipt = 0; ipt < kNTimingPtBins; ++ipt) {
          TH2D *hist = new TH2D(Form("h_sub_jet_emcalfrac_vs_mbd_time_%s_ptbin%d_%s", config.tag.c_str(), ipt, kJetRSuffix[r]),
                                "", 200, -40.0, 40.0, 100, 0.0, 1.0);
          hist->SetDirectory(nullptr);
          config_hists[r].push_back(hist);
        }
      }
      out.push_back(config_hists);
    }
    return out;
  };

  std::vector<std::vector<std::vector<TH2D *>>> hists = make_hists();

  const Long64_t nentries = tree->GetEntries();
  fin->Close();

  auto fill_range = [&](const Long64_t first, const Long64_t last, const char *outname) {
    TFile *fw = TFile::Open(input_path.c_str(), "READ");
    if (!fw || fw->IsZombie()) { std::cerr << "worker cannot open input" << std::endl; _exit(1); }
    TTree *tw = static_cast<TTree *>(fw->Get("tree"));
    if (!tw) { std::cerr << "worker cannot find tree" << std::endl; _exit(1); }
    setup_tree(tw);
    auto hw = make_hists();
    for (Long64_t ientry = first; ientry < last; ++ientry) {
      tw->GetEntry(ientry);
      if (ientry % 1000000 == 0) {
        std::cout << "Processing entry " << ientry << " / " << last << std::endl;
      }

      if (!PassAnalysisEventCut(vz, mbd_nhits_south, mbd_nhits_north, mbd_charge_sum)) continue;
      if (FindCentBin(centbin) == -1) continue;

      for (int r = 0; r < kNR; ++r) {
        if (nJetsSub[r] <= 0) continue;
        for (size_t iconfig = 0; iconfig < configs.size(); ++iconfig) {
          const SelectionConfig &config = configs[iconfig];
          if (config.apply_dijet && !isdijet[r]) continue;
          if (!config.apply_dijet && isdijet[r]) continue;

          for (int j = 0; j < nJetsSub[r]; ++j) {
            if (std::abs(jet_sub_eta[r][j]) >= jet_eta_cut_r[r]) continue;
            const int ptbin = find_timing_ptbin(ApplyOOInSituJESCorrection(jet_sub_calib_pt[r][j], r));
            if (ptbin < 0) continue;

            hw[iconfig][r][ptbin]->Fill(jet_sub_mbd_time[r][j], jet_sub_emcalfrac[r][j]);
          }
        }
      }
    }
    TFile *fo = TFile::Open(outname, "RECREATE");
    for (auto &cfg : hw) for (auto &vr : cfg) for (TH2D *h : vr) h->Write();
    fo->Close();
    fw->Close();
  };

  if (nworkers < 1) nworkers = 1;
  const Long64_t per_worker = (nentries + nworkers - 1) / nworkers;
  std::vector<std::string> parts;
  std::vector<pid_t> pids;
  for (int w = 0; w < nworkers; ++w) {
    const Long64_t a = static_cast<Long64_t>(w) * per_worker;
    const Long64_t b = std::min(nentries, a + per_worker);
    if (a >= b) break;
    const std::string out = Form("tmp_emfrac2d_isMB%d_w%03d.root", isMB ? 1 : 0, w);
    parts.push_back(out);
    const pid_t pid = fork();
    if (pid == 0) { fill_range(a, b, out.c_str()); _exit(0); }
    if (pid < 0) { std::cerr << "fork failed" << std::endl; return; }
    pids.push_back(pid);
  }
  bool ok = true;
  for (pid_t pid : pids) { int st = 0; waitpid(pid, &st, 0); if (!WIFEXITED(st) || WEXITSTATUS(st) != 0) ok = false; }
  if (!ok) { std::cerr << "a worker failed" << std::endl; return; }

  for (const std::string &part : parts) {
    TFile *fp = TFile::Open(part.c_str(), "READ");
    if (!fp || fp->IsZombie()) { std::cerr << "cannot open partial file " << part << std::endl; return; }
    for (size_t iconfig = 0; iconfig < configs.size(); ++iconfig) {
      for (int r = 0; r < kNR; ++r) {
        for (int ipt = 0; ipt < kNTimingPtBins; ++ipt) {
          TH2D *hp = static_cast<TH2D *>(fp->Get(hists[iconfig][r][ipt]->GetName()));
          if (!hp) { std::cerr << "missing histogram in " << part << std::endl; return; }
          hists[iconfig][r][ipt]->Add(hp);
        }
      }
    }
    fp->Close();
  }
  for (const std::string &part : parts) gSystem->Unlink(part.c_str());

  for (size_t iconfig = 0; iconfig < configs.size(); ++iconfig) {
    const SelectionConfig &config = configs[iconfig];
    const std::string plot_dir = Form("plots/%s", config.tag.c_str());
    gSystem->mkdir(plot_dir.c_str(), true);

    for (int r = 0; r < kNR; ++r) {
      for (int ipt = 0; ipt < kNTimingPtBins; ++ipt) {
        draw_plot(hists[iconfig][r][ipt], config, ipt, isMB, r, plot_dir);
        delete hists[iconfig][r][ipt];
      }
    }
  }

}
