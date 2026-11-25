#include "TCanvas.h"
#include "TFile.h"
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

#include <sys/wait.h>
#include <unistd.h>

#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "../Headers/analysiscuts.h"
#include "../Headers/basicplotutils.h"
#include "../Headers/jettreesetup.h"

namespace {

constexpr int kNEmcalFracBins = 70;
constexpr double kEmcalFracMin = -0.2;
constexpr double kEmcalFracMax = 1.2;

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

std::string get_plot_dir(const std::string &dijet_tag, bool isMB)
{
  return Form("%s_%s", dijet_tag.c_str(), get_trigger_string(isMB).c_str());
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
      "isdijet"};
  for (const char *b : common) {
    if (tree->GetBranch(b)) tree->SetBranchStatus(b, 1);
  }
  for (int r = 0; r < kNR; ++r) {
    const char *s = kJetRSuffix[r];
    const std::vector<const char *> per_r = {
        Form("nJetsSub_%s", s),
        Form("jet_sub_%s_eta", s),
        Form("jet_sub_%s_calib_pt", s),
        Form("jet_sub_%s_emcalfrac", s)};
    for (const char *b : per_r) {
      if (tree->GetBranch(b)) tree->SetBranchStatus(b, 1);
    }
  }
}

void fill_and_save(bool isMB, bool require_dijet, int nworkers)
{
  const std::string dijet_tag = require_dijet ? "dijet1" : "dijet0";
  const int nptbins = get_n_ptbins(isMB);

  std::unique_ptr<TFile> fin(TFile::Open(get_input_path(isMB).c_str(), "READ"));
  if (!fin || fin->IsZombie()) {
    std::cerr << "Cannot open input: " << get_input_path(isMB) << std::endl;
    return;
  }
  TTree *tree = dynamic_cast<TTree *>(fin->Get("tree"));
  if (!tree) {
    std::cerr << "Cannot find tree 'tree' in input" << std::endl;
    return;
  }
  setup_tree(tree);

  // h_ef[r][cent][pt]
  std::vector<std::vector<std::vector<std::unique_ptr<TH1D>>>> h_ef(kNR);
  std::vector<std::vector<std::vector<long>>> n_filled(
      kNR, std::vector<std::vector<long>>(nCentBins, std::vector<long>(nptbins, 0)));
  for (int r = 0; r < kNR; ++r) {
    h_ef[r].resize(nCentBins);
    for (int ic = 0; ic < nCentBins; ++ic) {
      h_ef[r][ic].reserve(nptbins);
      for (int ip = 0; ip < nptbins; ++ip) {
        h_ef[r][ic].emplace_back(new TH1D(
            Form("h_emcalfrac_%s_cent%d_pt%d_isMB%d_%s",
                 dijet_tag.c_str(), ic, ip, isMB ? 1 : 0, kJetRSuffix[r]),
            "", kNEmcalFracBins, kEmcalFracMin, kEmcalFracMax));
        h_ef[r][ic].back()->SetDirectory(nullptr);
        h_ef[r][ic].back()->Sumw2();
      }
    }
  }

  const Long64_t nentries = tree->GetEntries();

  auto fill_range = [&](const Long64_t first, const Long64_t last, const char *outname) {
    std::unique_ptr<TFile> fw(TFile::Open(get_input_path(isMB).c_str(), "READ"));
    if (!fw || fw->IsZombie()) { std::cerr << "worker cannot open input" << std::endl; _exit(1); }
    TTree *tw = dynamic_cast<TTree *>(fw->Get("tree"));
    if (!tw) { std::cerr << "worker cannot find tree" << std::endl; _exit(1); }
    setup_tree(tw);
    std::vector<std::vector<std::vector<std::unique_ptr<TH1D>>>> hw(kNR);
    for (int r = 0; r < kNR; ++r) {
      hw[r].resize(nCentBins);
      for (int ic = 0; ic < nCentBins; ++ic) {
        hw[r][ic].reserve(nptbins);
        for (int ip = 0; ip < nptbins; ++ip) {
          hw[r][ic].emplace_back(new TH1D(
              Form("h_emcalfrac_%s_cent%d_pt%d_isMB%d_%s",
                   dijet_tag.c_str(), ic, ip, isMB ? 1 : 0, kJetRSuffix[r]),
              "", kNEmcalFracBins, kEmcalFracMin, kEmcalFracMax));
          hw[r][ic].back()->SetDirectory(nullptr);
          hw[r][ic].back()->Sumw2();
        }
      }
    }
    for (Long64_t ie = first; ie < last; ++ie) {
      tw->GetEntry(ie);
      if (ie % 1000000 == 0) {
        std::cout << "Entry " << ie << " / " << last
                  << " (isMB=" << isMB << ", " << dijet_tag << ")" << std::endl;
      }
      if (!PassAnalysisEventCut(vz, mbd_nhits_south, mbd_nhits_north, mbd_charge_sum)) continue;
      const int icent = FindCentBin(centbin);
      if (icent < 0) continue;

      for (int r = 0; r < kNR; ++r) {
        if (require_dijet  && !isdijet[r]) continue;
        if (!require_dijet &&  isdijet[r]) continue;

        for (int j = 0; j < nJetsSub[r]; ++j) {
          if (std::abs(jet_sub_eta[r][j]) >= jet_eta_cut_r[r]) continue;
          const int ipt = find_timing_ptbin(ApplyOOInSituJESCorrection(jet_sub_calib_pt[r][j], r), isMB);
          if (ipt < 0) continue;
          hw[r][icent][ipt]->Fill(jet_sub_emcalfrac[r][j]);
        }
      }
    }
    TFile *fo = TFile::Open(outname, "RECREATE");
    for (int r = 0; r < kNR; ++r)
      for (int ic = 0; ic < nCentBins; ++ic)
        for (int ip = 0; ip < nptbins; ++ip) hw[r][ic][ip]->Write();
    fo->Close();
  };

  if (nworkers < 1) nworkers = 1;
  const Long64_t per_worker = (nentries + nworkers - 1) / nworkers;
  std::vector<std::string> parts;
  std::vector<pid_t> pids;
  for (int w = 0; w < nworkers; ++w) {
    const Long64_t a = static_cast<Long64_t>(w) * per_worker;
    const Long64_t b = std::min(nentries, a + per_worker);
    if (a >= b) break;
    const std::string out = Form("tmp_bypt_%s_isMB%d_w%03d.root", dijet_tag.c_str(), isMB ? 1 : 0, w);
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
    for (int r = 0; r < kNR; ++r) {
      for (int ic = 0; ic < nCentBins; ++ic) {
        for (int ip = 0; ip < nptbins; ++ip) {
          TH1D *hp = dynamic_cast<TH1D *>(fp->Get(h_ef[r][ic][ip]->GetName()));
          if (!hp) { std::cerr << "missing histogram in " << part << std::endl; return; }
          h_ef[r][ic][ip]->Add(hp);
          n_filled[r][ic][ip] += static_cast<long>(hp->GetEntries());
        }
      }
    }
    fp->Close();
  }
  for (const std::string &part : parts) gSystem->Unlink(part.c_str());

  const std::string plot_dir = get_plot_dir(dijet_tag, isMB);
  gSystem->mkdir(plot_dir.c_str(), true);

  // Cache hists
  const std::string out_root =
      Form("%s/h_%s_subjet_emcalfrac_isMB%d.root",
           plot_dir.c_str(), dijet_tag.c_str(), isMB ? 1 : 0);
  TFile fout(out_root.c_str(), "RECREATE");
  for (int r = 0; r < kNR; ++r) {
    for (int ic = 0; ic < nCentBins; ++ic) {
      for (int ip = 0; ip < nptbins; ++ip) {
        h_ef[r][ic][ip]->Write();
      }
    }
  }
  fout.Close();
}

void draw_from_cache(bool isMB, bool require_dijet)
{
  const std::string dijet_tag = require_dijet ? "dijet1" : "dijet0";
  const int nptbins = get_n_ptbins(isMB);
  const double *ptbins = get_ptbins(isMB);
  const std::string plot_dir = get_plot_dir(dijet_tag, isMB);

  const std::string in_root =
      Form("%s/h_%s_subjet_emcalfrac_isMB%d.root",
           plot_dir.c_str(), dijet_tag.c_str(), isMB ? 1 : 0);
  std::unique_ptr<TFile> fin(TFile::Open(in_root.c_str(), "READ"));
  if (!fin || fin->IsZombie()) {
    std::cerr << "Cannot open cached file: " << in_root << std::endl;
    return;
  }

  for (int r = 0; r < kNR; ++r) {
    std::vector<std::vector<std::unique_ptr<TH1D>>> h_ef(nCentBins);
    std::vector<std::vector<long>> n_filled(nCentBins, std::vector<long>(nptbins, 0));
    for (int ic = 0; ic < nCentBins; ++ic) {
      h_ef[ic].reserve(nptbins);
      for (int ip = 0; ip < nptbins; ++ip) {
        TH1D *src = dynamic_cast<TH1D *>(fin->Get(
            Form("h_emcalfrac_%s_cent%d_pt%d_isMB%d_%s",
                 dijet_tag.c_str(), ic, ip, isMB ? 1 : 0, kJetRSuffix[r])));
        if (!src) {
          std::cerr << "Missing hist for " << kJetRSuffix[r]
                    << " cent" << ic << " pt" << ip << std::endl;
          h_ef[ic].emplace_back(nullptr);
          continue;
        }
        std::unique_ptr<TH1D> clone(static_cast<TH1D *>(src->Clone()));
        clone->SetDirectory(nullptr);
        n_filled[ic][ip] = static_cast<long>(clone->GetEntries());
        h_ef[ic].emplace_back(std::move(clone));
      }
    }

    for (int ip = 0; ip < nptbins; ++ip) {
      double ymax = 0.0;
      for (int ic = 0; ic < nCentBins; ++ic) {
        TH1D *h = h_ef[ic][ip].get();
        if (!h || h->Integral() <= 0) continue;
        h->Scale(1.0 / h->Integral());
        if (h->GetMaximum() > ymax) ymax = h->GetMaximum();
      }
      if (ymax <= 0.0) continue;

      const std::string cname =
          Form("c_%s_subjet_emcalfrac_pt%d_isMB%d_%s",
               dijet_tag.c_str(), ip, isMB ? 1 : 0, kJetRSuffix[r]);
      TCanvas canvas(cname.c_str(), "", 760, 620);
      canvas.cd();
      canvas.SetTicks(1, 1);
      canvas.SetLeftMargin(0.13);
      canvas.SetRightMargin(0.05);
      canvas.SetTopMargin(0.06);
      canvas.SetBottomMargin(0.11);

      TH1D *frame = new TH1D(
          Form("h_ef_frame_%s_pt%d_isMB%d_%s", dijet_tag.c_str(), ip, isMB ? 1 : 0, kJetRSuffix[r]),
          "", 100, kEmcalFracMin, kEmcalFracMax);
      frame->SetDirectory(nullptr);
      frame->SetStats(0);
      frame->GetXaxis()->SetTitle("E_{jet}^{EMCal}/E_{jet}^{Total}");
      frame->GetYaxis()->SetTitle("Normalized counts");
      frame->GetXaxis()->CenterTitle();
      frame->GetYaxis()->CenterTitle();
      frame->GetXaxis()->SetTitleOffset(1.2);
      frame->GetYaxis()->SetRangeUser(0.0, 1.30 * ymax);
      frame->Draw();

      TLegend leg(0.16, 0.62, 0.46, 0.88);
      leg.SetBorderSize(0);
      leg.SetFillStyle(0);
      leg.SetTextSize(0.030);

      for (int ic = 0; ic < nCentBins; ++ic) {
        TH1D *h = h_ef[ic][ip].get();
        if (!h || h->Integral() <= 0) continue;
        h->SetLineColor(color[ic]);
        h->SetMarkerColor(color[ic]);
        h->SetLineWidth(2);
        h->Draw("hist same");
        leg.AddEntry(h,
                     Form("Cent. %s  (N=%ld)", cent_str[ic].c_str(), n_filled[ic][ip]),
                     "l");
      }
      leg.Draw();

      const float xpos = 0.66;
      const float ypos = 0.88;
      const float ydiff = 0.06;
      drawText("#bf{#it{sPHENIX}} Internal", xpos, ypos, 1, 18);
      drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", xpos, ypos - ydiff, 1, 18);
      drawText("|v_{z}| < 60 cm",       xpos, ypos - 2 * ydiff, 1, 14);
      drawText(Form("|#eta^{jet}| < %.1f", jet_eta_cut_r[r]), xpos, ypos - 3 * ydiff, 1, 14);
      drawText(Form("%s selection", dijet_tag.c_str()), xpos, ypos - 4 * ydiff, 1, 14);
      drawText(Form("%.0f < p_{T}^{jet} < %.0f GeV", ptbins[ip], ptbins[ip + 1]),
               xpos, ypos - 5 * ydiff, 1, 14);
      drawText(Form("Trigger: %s", get_trigger_string(isMB).c_str()),
               xpos, ypos - 6 * ydiff, 1, 14);
      drawText(Form("anti-k_{T} R = %.1f", kJetR[r]),
               xpos, ypos - 7 * ydiff, 1, 14);

      canvas.SaveAs(Form("%s/%s.pdf", plot_dir.c_str(), cname.c_str()));
      delete frame;
    }
  }
}

void run(bool isMB, bool require_dijet, bool redraw_only, int nworkers)
{
  if (!redraw_only) fill_and_save(isMB, require_dijet, nworkers);
  draw_from_cache(isMB, require_dijet);
}

}  // namespace

void drawSubjetEmcalFracByPtCent(int dijet_mode = 2,
                                 int trigger_mode = 0,
                                 bool redraw_only = false,
                                 int nworkers = 60)
{
  gStyle->SetOptStat(0);
  gStyle->SetEndErrorSize(0);

  std::vector<bool> isMB_list;
  if (trigger_mode == 0 || trigger_mode == 2) isMB_list.push_back(false);
  if (trigger_mode == 1 || trigger_mode == 2) isMB_list.push_back(true);

  std::vector<bool> dijet_list;
  if (dijet_mode == 0 || dijet_mode == 2) dijet_list.push_back(false);  // dijet0
  if (dijet_mode == 1 || dijet_mode == 2) dijet_list.push_back(true);   // dijet1

  for (bool isMB : isMB_list) {
    for (bool require_dijet : dijet_list) {
      run(isMB, require_dijet, redraw_only, nworkers);
    }
  }
}
