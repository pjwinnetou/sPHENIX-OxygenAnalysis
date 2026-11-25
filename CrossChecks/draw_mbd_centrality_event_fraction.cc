#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include <sys/wait.h>
#include <unistd.h>

#include "TCanvas.h"
#include "TChain.h"
#include "TFile.h"
#include "TH1D.h"
#include "TSystem.h"
#include "TTree.h"

#include <sstream>

#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "../Headers/analysiscuts.h"
#include "../Headers/basicplotutils.h"

namespace {

constexpr int kMbdHistNBins = 260;
constexpr double kMbdHistLo = 0.0;
constexpr double kMbdHistHi = 260.0;

struct EventCountResult {
  Long64_t baseline = 0;
  Long64_t cent[nCentBins] = {0, 0, 0, 0};
  Long64_t mbd_hist[kMbdHistNBins] = {};
};

std::vector<std::string> SplitCsv(const std::string& csv)
{
  std::vector<std::string> out;
  std::stringstream ss(csv);
  std::string item;
  while (std::getline(ss, item, ',')) {
    if (!item.empty()) out.push_back(item);
  }
  return out;
}

bool CountRange(const std::vector<std::string>& inputs, Long64_t start, Long64_t end, const int worker_id, EventCountResult& out)
{
  TChain* tree = new TChain("towerntup");
  for (const auto& f : inputs) {
    if (tree->Add(f.c_str(), 0) == 0) {
      std::cerr << "ERROR: TChain::Add failed for " << f << std::endl;
      delete tree;
      return false;
    }
  }

  tree->SetBranchStatus("*", 0);
  for (const char* br : {"vz", "centbin", "ScaledTriggerBit", "mbd_charge_south", "mbd_charge_north"}) {
    tree->SetBranchStatus(br, 1);
  }

  float vz_val = 0.;
  int centbin_val = -999;
  bool trigbit[64] = {false};
  float mbd_charge_s = 0.;
  float mbd_charge_n = 0.;
  tree->SetBranchAddress("vz", &vz_val);
  tree->SetBranchAddress("centbin", &centbin_val);
  tree->SetBranchAddress("ScaledTriggerBit", trigbit);
  tree->SetBranchAddress("mbd_charge_south", &mbd_charge_s);
  tree->SetBranchAddress("mbd_charge_north", &mbd_charge_n);

  const Long64_t nentries = tree->GetEntries();
  if (start < 0) start = 0;
  if (end < 0 || end > nentries) end = nentries;
  if (start > end) start = end;
  const Long64_t total_events = end - start;

  std::cout << "Worker " << worker_id
            << ": processing entries " << start << " to " << end
            << " (" << total_events << " events)" << std::endl;

  for (Long64_t i = start; i < end; ++i) {
    const Long64_t processed = i - start;
    if (processed % 1000000 == 0) {
      const double pct = (total_events > 0)
          ? 100.0 * static_cast<double>(processed) / static_cast<double>(total_events)
          : 0.0;
      std::cout << "Worker " << worker_id
                << ": " << processed << "/" << total_events
                << " (" << Form("%.2f", pct) << "%)" << std::endl;
    }
    tree->GetEntry(i);
    const float mbd_charge_sum = mbd_charge_s + mbd_charge_n;
    if (!trigbit[14]) continue;
    if (!PassAnalysisVzCut(vz_val)) continue;

    ++out.baseline;
    if (mbd_charge_sum >= kMbdHistLo && mbd_charge_sum <= kMbdHistHi) {
      int ibin = static_cast<int>((mbd_charge_sum - kMbdHistLo) / (kMbdHistHi - kMbdHistLo) * kMbdHistNBins);
      if (ibin < 0) ibin = 0;
      if (ibin >= kMbdHistNBins) ibin = kMbdHistNBins - 1;
      ++out.mbd_hist[ibin];
    }
    const int cent = (centbin_val >= 0 && centbin_val < 80) ? centbin_val / 20 : -1;
    if (cent >= 0 && cent < nCentBins) ++out.cent[cent];
  }

  std::cout << "Worker " << worker_id
            << ": " << total_events << "/" << total_events
            << " (100.00%)" << std::endl;

  delete tree;
  return true;
}

std::string TempCountFile(const int worker)
{
  return Form("tmp_mbd_centrality_count_%02d.txt", worker);
}


bool WriteCountFile(const std::string& path, const EventCountResult& result)
{
  std::ofstream out(path);
  if (!out) return false;
  out << result.baseline;
  for (int ic = 0; ic < nCentBins; ++ic) out << ' ' << result.cent[ic];
  for (int ib = 0; ib < kMbdHistNBins; ++ib) out << ' ' << result.mbd_hist[ib];
  out << '\n';
  return true;
}

bool ReadCountFile(const std::string& path, EventCountResult& result)
{
  std::ifstream in(path);
  if (!in) return false;
  in >> result.baseline;
  for (int ic = 0; ic < nCentBins; ++ic) in >> result.cent[ic];
  for (int ib = 0; ib < kMbdHistNBins; ++ib) in >> result.mbd_hist[ib];
  return static_cast<bool>(in);
}

}  // namespace

void draw_mbd_centrality_event_fraction(const char* input = "/sphenix/tg/tg01/jets/jpark4/Run25OO/TTrees/DATA/merged/outtree_MBOnly_merged_part01.root,/sphenix/tg/tg01/jets/jpark4/Run25OO/TTrees/DATA/merged/outtree_MBOnly_merged_part02.root,/sphenix/tg/tg01/jets/jpark4/Run25OO/TTrees/DATA/merged/outtree_MBOnly_merged_part03.root,/sphenix/tg/tg01/jets/jpark4/Run25OO/TTrees/DATA/merged/outtree_MBOnly_merged_part04.root,/sphenix/tg/tg01/jets/jpark4/Run25OO/TTrees/DATA/merged/outtree_MBOnly_merged_part05.root,/sphenix/tg/tg01/jets/jpark4/Run25OO/TTrees/DATA/merged/outtree_MBOnly_merged_part06.root,/sphenix/tg/tg01/jets/jpark4/Run25OO/TTrees/DATA/merged/outtree_MBOnly_merged_part07.root,/sphenix/tg/tg01/jets/jpark4/Run25OO/TTrees/DATA/merged/outtree_MBOnly_merged_part08.root,/sphenix/tg/tg01/jets/jpark4/Run25OO/TTrees/DATA/merged/outtree_MBOnly_merged_part09.root,/sphenix/tg/tg01/jets/jpark4/Run25OO/TTrees/DATA/merged/outtree_MBOnly_merged_part10.root,/sphenix/tg/tg01/jets/jpark4/Run25OO/TTrees/DATA/merged/outtree_MBOnly_merged_part11.root,/sphenix/tg/tg01/jets/jpark4/Run25OO/TTrees/DATA/merged/outtree_MBOnly_merged_part12.root",
                                        int nproc = 60,
                                        Long64_t max_events = 0)
{
  if (nproc < 1) nproc = 1;

  const std::vector<std::string> inputs = SplitCsv(input);
  if (inputs.empty()) {
    std::cerr << "ERROR: no input files given" << std::endl;
    return;
  }
  std::cout << "Inputs (" << inputs.size() << "):" << std::endl;
  for (const auto& f : inputs) std::cout << "  " << f << std::endl;

  TChain chain("towerntup");
  for (const auto& f : inputs) {
    if (chain.Add(f.c_str(), 0) == 0) {
      std::cerr << "ERROR: TChain::Add failed for " << f << std::endl;
      return;
    }
  }
  Long64_t nentries = chain.GetEntries();
  std::cout << "Total entries across all inputs: " << nentries << std::endl;
  if (max_events > 0 && max_events < nentries) {
    std::cout << "Capping to first " << max_events << " entries (max_events arg)" << std::endl;
    nentries = max_events;
  }

  if (nentries <= 0) {
    std::cerr << "ERROR: no entries in towerntup" << std::endl;
    return;
  }

  if (nproc > nentries) nproc = static_cast<int>(nentries);
  const Long64_t entries_per_proc = (nentries + nproc - 1) / nproc;

  std::vector<pid_t> pids;
  pids.reserve(nproc);

  for (int ip = 0; ip < nproc; ++ip) {
    const Long64_t start = ip * entries_per_proc;
    const Long64_t end = std::min(start + entries_per_proc, nentries);
    if (start >= end) break;

    const pid_t pid = fork();
    if (pid == 0) {
      EventCountResult partial;
      const bool ok = CountRange(inputs, start, end, ip, partial) && WriteCountFile(TempCountFile(ip), partial);
      _exit(ok ? 0 : 1);
    }
    if (pid < 0) {
      std::cerr << "ERROR: fork failed for worker " << ip << std::endl;
      break;
    }
    pids.push_back(pid);
  }

  bool all_success = true;
  for (pid_t pid : pids) {
    int status = 0;
    if (waitpid(pid, &status, 0) == -1) {
      std::cerr << "ERROR: waitpid failed for process " << pid << std::endl;
      all_success = false;
    } else if (!WIFEXITED(status) || WEXITSTATUS(status) != 0) {
      std::cerr << "ERROR: worker process " << pid << " failed" << std::endl;
      all_success = false;
    }
  }
  if (!all_success) return;

  EventCountResult total;
  for (int ip = 0; ip < static_cast<int>(pids.size()); ++ip) {
    EventCountResult partial;
    if (!ReadCountFile(TempCountFile(ip), partial)) {
      std::cerr << "ERROR: failed to read " << TempCountFile(ip) << std::endl;
      return;
    }
    total.baseline += partial.baseline;
    for (int ic = 0; ic < nCentBins; ++ic) total.cent[ic] += partial.cent[ic];
    for (int ib = 0; ib < kMbdHistNBins; ++ib) total.mbd_hist[ib] += partial.mbd_hist[ib];
    gSystem->Unlink(TempCountFile(ip).c_str());
  }

  TH1D* hFrac = new TH1D("h_mbd_centrality_event_fraction",
                         ";;Fraction of events",
                         nCentBins, 0, nCentBins);
  hFrac->SetDirectory(nullptr);
  hFrac->SetStats(0);
  hFrac->SetBarWidth(0.7);
  hFrac->SetBarOffset(0.15);
  hFrac->SetFillColor(kAzure - 3);
  hFrac->SetLineColor(kAzure + 2);
  hFrac->SetLineWidth(2);


  for (int ic = 0; ic < nCentBins; ++ic) {
    hFrac->GetXaxis()->SetBinLabel(ic + 1, cent_str[ic].c_str());
    const double frac = (total.baseline > 0) ? static_cast<double>(total.cent[ic]) / static_cast<double>(total.baseline) : 0.0;
    const double err = (total.baseline > 0) ? std::sqrt(frac * (1.0 - frac) / static_cast<double>(total.baseline)) : 0.0;
    hFrac->SetBinContent(ic + 1, frac);
    hFrac->SetBinError(ic + 1, err);
  }

  TH1D* hMbdCharge = new TH1D("h_mbd_charge_sum_all",
                              ";MBD charge sum;Events",
                              kMbdHistNBins, kMbdHistLo, kMbdHistHi);
  hMbdCharge->SetDirectory(nullptr);
  hMbdCharge->SetStats(0);
  hMbdCharge->SetLineColor(kBlue + 1);
  hMbdCharge->SetFillColor(kAzure - 9);
  hMbdCharge->SetLineWidth(2);
  for (int ib = 0; ib < kMbdHistNBins; ++ib) {
    hMbdCharge->SetBinContent(ib + 1, static_cast<double>(total.mbd_hist[ib]));
    hMbdCharge->SetBinError(ib + 1, std::sqrt(static_cast<double>(total.mbd_hist[ib])));
  }

  TCanvas* c = new TCanvas("c_mbd_centrality_event_fraction", "", 900, 650);
  c->SetTopMargin(0.08);
  c->SetBottomMargin(0.14);
  c->SetLeftMargin(0.14);
  c->SetRightMargin(0.06);
  c->SetTicks(1, 1);

  hFrac->GetYaxis()->SetRangeUser(0.0, 1.15);
  hFrac->GetXaxis()->SetLabelSize(0.045);
  hFrac->GetYaxis()->SetTitleSize(0.05);
  hFrac->GetYaxis()->SetTitleOffset(1.25);
  hFrac->GetYaxis()->CenterTitle();
  hFrac->Draw("E1");

  double xpos = 0.65, ypos = 0.88, ydiff = 0.06;
  drawText("#bf{#it{sPHENIX}} Internal", xpos, ypos, 1, 22);
  drawText("O+O #sqrt{#it{s}_{NN}} = 200 GeV", xpos, ypos - ydiff, 1, 20);
  drawText("MBD N&S>=1 && vz < 150 cm", xpos, ypos - ydiff * 2, 1, 18);
  drawText("|v_{z}| < 60 cm", xpos, ypos - ydiff * 3, 1, 18);
  drawText("MBD N_{hit}^{N&S}>=1", xpos, ypos - ydiff * 4, 1, 18);
  gSystem->mkdir("plots_mbd_centrality", true);
  c->SaveAs("plots_mbd_centrality/c_mbd_centrality_event_fraction.pdf");

  TCanvas* cMbd = new TCanvas("c_mbd_charge_sum_all", "", 900, 650);
  cMbd->SetTopMargin(0.08);
  cMbd->SetBottomMargin(0.14);
  cMbd->SetLeftMargin(0.14);
  cMbd->SetRightMargin(0.06);
  cMbd->SetTicks(1, 1);
  hMbdCharge->GetXaxis()->SetTitleSize(0.05);
  hMbdCharge->GetYaxis()->SetTitleSize(0.05);
  hMbdCharge->GetYaxis()->SetTitleOffset(1.25);
  hMbdCharge->GetYaxis()->CenterTitle();
  hMbdCharge->Draw("hist");
  drawText("#bf{#it{sPHENIX}} Internal", xpos, ypos, 1, 22);
  drawText("O+O #sqrt{#it{s}_{NN}} = 200 GeV", xpos, ypos - ydiff, 1, 20);
  drawText("MBD N&S>=1 && vz < 150 cm", xpos, ypos - ydiff * 2, 1, 18);
  drawText("|v_{z}| < 60 cm", xpos, ypos - ydiff * 3, 1, 18);
  drawText("MBD N_{hit}^{N&S}>=1", xpos, ypos - ydiff * 4, 1, 18);
  cMbd->SaveAs("plots_mbd_centrality/c_mbd_charge_sum_all.pdf");

  TFile* fout = TFile::Open("mbd_centrality_event_fraction.root", "RECREATE");
  hFrac->Write();
  hMbdCharge->Write();
  fout->Close();

  std::cout << "Baseline events: " << total.baseline << std::endl;
  for (int ic = 0; ic < nCentBins; ++ic) {
    const double frac = (total.baseline > 0) ? static_cast<double>(total.cent[ic]) / static_cast<double>(total.baseline) : 0.0;
    std::cout << cent_str[ic] << ": " << total.cent[ic] << " (" << frac << ")" << std::endl;
  }
  std::cout << "Saved plots_mbd_centrality/c_mbd_centrality_event_fraction.pdf" << std::endl;
}
