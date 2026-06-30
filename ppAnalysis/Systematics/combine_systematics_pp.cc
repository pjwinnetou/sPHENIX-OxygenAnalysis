// combine_systematics_pp.cc
//
// Combines pp systematic uncertainties on the cross section quadratically.
// Mirrors OO Systematics/combine_systematics.cc style: each source as
// up/down lines, total as bold black, legend outside the right axis,
// sPHENIX labels top-left.
//
// Registered sources: JES, JER, Prior, Iteration. To add a new one,
// append to the `sources` vector.
//
// Observable:
//   pp cross section: hist names h_unc_xs_{src}_{var}, e.g. h_unc_xs_jes_up
//
// Output:
//   systematics_combined_pp.root — individual + total relative uncertainty hists
//   plots/c_sys_xs_pp.pdf         — single summary canvas

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TLine.h"
#include "TStyle.h"
#include "TSystem.h"

#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"

namespace
{
struct SysSource {
  std::string name;   // short key, e.g. "jes"
  std::string label;  // legend text
  std::string file;   // path to ROOT file with h_unc_xs_* histograms
  int         color;
};

std::string get_histname(const std::string& src_name, const std::string& var)
{
  return Form("h_unc_xs_%s_%s", src_name.c_str(), var.c_str());
}

// Envelope-based quadratic sum (same convention as OO combine_systematics.cc):
//   up   gets max(vu, vd, 0)
//   down gets min(vu, vd, 0)
// Then quadrature sum across sources.
void make_total(const std::vector<TH1D*>& hs_up, const std::vector<TH1D*>& hs_down,
                TH1D* htot_up, TH1D* htot_down)
{
  for (int ib = 1; ib <= htot_up->GetNbinsX(); ++ib) {
    double sum2_pos = 0.0, sum2_neg = 0.0;
    for (size_t is = 0; is < hs_up.size(); ++is) {
      const double vu = hs_up[is]->GetBinContent(ib);
      const double vd = hs_down[is]->GetBinContent(ib);

      double pos = 0.0, neg = 0.0;
      if (vu > 0 && vd > 0) {
        pos = std::max(vu, vd);
        neg = 0.0;
      } else if (vu < 0 && vd < 0) {
        pos = 0.0;
        neg = std::min(vu, vd);
      } else {
        pos = std::max({vu, vd, 0.0});
        neg = std::min({vu, vd, 0.0});
      }
      sum2_pos += pos * pos;
      sum2_neg += neg * neg;
    }
    htot_up->SetBinContent(ib,    std::sqrt(sum2_pos));
    htot_up->SetBinError(ib,   0.0);
    htot_down->SetBinContent(ib, -std::sqrt(sum2_neg));
    htot_down->SetBinError(ib, 0.0);
  }
}

void draw_sys_canvas(const std::vector<TH1D*>&   hs_up,
                     const std::vector<TH1D*>&   hs_down,
                     TH1D*                       htot_up,
                     TH1D*                       htot_down,
                     const std::vector<SysSource>& sources,
                     const std::string&          plot_dir,
                     const double                xmin,
                     const double                xmax,
                     const double                ymin,
                     const double                ymax)
{
  TCanvas* c = new TCanvas("c_sys_xs_pp", "c_sys_xs_pp", 700, 600);
  c->SetTicks(1, 1);
  c->SetLeftMargin(0.13);
  c->SetRightMargin(0.24);   // extra space for legend outside the axis
  c->SetTopMargin(0.05);
  c->SetBottomMargin(0.10);

  TH1D* hframe = static_cast<TH1D*>(htot_up->Clone("hframe_tmp"));
  hframe->SetDirectory(nullptr);
  hframe->Reset("ICES");
  hframe->SetMinimum(ymin);
  hframe->SetMaximum(ymax);
  hframe->SetTitle("");
  hframe->GetXaxis()->SetTitle("p_{T}^{jet} [GeV]");
  hframe->GetYaxis()->SetTitle("Relative uncertainty");
  hframe->GetXaxis()->CenterTitle();
  hframe->GetYaxis()->CenterTitle();
  hframe->GetXaxis()->SetRangeUser(xmin, xmax);
  hframe->Draw("AXIS");

  TLine* l0 = new TLine(xmin, 0.0, xmax, 0.0);
  l0->SetLineColor(kGray + 1);
  l0->SetLineStyle(1);
  l0->Draw();

  for (size_t is = 0; is < sources.size(); ++is) {
    hs_up[is]->GetXaxis()->SetRangeUser(xmin, xmax);
    hs_up[is]->SetLineColor(sources[is].color);
    hs_up[is]->SetLineWidth(2);
    hs_up[is]->Draw("HIST SAME");

    hs_down[is]->GetXaxis()->SetRangeUser(xmin, xmax);
    hs_down[is]->SetLineColor(sources[is].color);
    hs_down[is]->SetLineWidth(2);
    hs_down[is]->Draw("HIST SAME");
  }

  htot_up->GetXaxis()->SetRangeUser(xmin, xmax);
  htot_up->SetLineColor(kBlack);
  htot_up->SetLineWidth(3);
  htot_up->Draw("HIST SAME");

  htot_down->GetXaxis()->SetRangeUser(xmin, xmax);
  htot_down->SetLineColor(kBlack);
  htot_down->SetLineWidth(3);
  htot_down->Draw("HIST SAME");

  TLegend* leg = new TLegend(0.81, 0.50, 0.95, 0.75);
  SetLegendStyle(leg);
  leg->SetTextSize(0.033);
  leg->AddEntry(htot_up, "Total", "L");
  for (size_t is = 0; is < sources.size(); ++is)
    leg->AddEntry(hs_up[is], sources[is].label.c_str(), "L");
  leg->Draw();

  const double lx = 0.16, ly = 0.88, dy = 0.07;
  drawText("#bf{#it{sPHENIX}} Internal",            lx, ly,         kBlack, 21);
  drawText("p+p #kern[-0.34]{#sqrt{s}} = 200 GeV",  lx, ly - dy,    kBlack, 18);
  drawText("anti-k_{t} #it{R}=0.4, |#eta^{jet}| < 0.7",  lx, ly - 2*dy,  kBlack, 18);

  gSystem->mkdir(plot_dir.c_str(), true);
  c->SaveAs(Form("%s/c_sys_xs_pp.pdf", plot_dir.c_str()));
  delete hframe;
  delete c;
}
} // namespace

void combine_systematics_pp()
{
  gStyle->SetOptStat(0);
  gStyle->SetEndErrorSize(0);

  const std::string plot_dir = "plots";

  std::vector<SysSource> sources = {
    {"jes",   "JES",   "JES/jes_systematics_pp.root",     kBlue  + 1},
    {"jer",   "JER",   "JER/jer_systematics_pp.root",     kRed   + 1},
    {"prior", "Prior", "Prior/prior_systematics_pp.root", kGreen + 2},
    {"unfold", "Iteration", "Unfolding/unfolding_systematics_pp.root", kMagenta + 2},
  };

  std::vector<TFile*> ffiles;
  for (const auto& src : sources) {
    TFile* f = TFile::Open(src.file.c_str(), "READ");
    if (!f || f->IsZombie()) {
      std::cerr << "combine_systematics_pp: cannot open " << src.file << std::endl;
      return;
    }
    ffiles.push_back(f);
  }

  TFile* fout = TFile::Open("systematics_combined_pp.root", "RECREATE");
  if (!fout || fout->IsZombie()) {
    std::cerr << "combine_systematics_pp: cannot create output file" << std::endl;
    return;
  }

  std::vector<TH1D*> hs_up, hs_down;
  for (size_t is = 0; is < sources.size(); ++is) {
    const std::string hname_up   = get_histname(sources[is].name, "up");
    const std::string hname_down = get_histname(sources[is].name, "down");

    TH1D* hup   = static_cast<TH1D*>(ffiles[is]->Get(hname_up.c_str()));
    TH1D* hdown = static_cast<TH1D*>(ffiles[is]->Get(hname_down.c_str()));
    if (!hup || !hdown) {
      std::cerr << "combine_systematics_pp: missing " << hname_up
                << " or " << hname_down << " in " << sources[is].file << std::endl;
      return;
    }

    TH1D* hup_out = static_cast<TH1D*>(hup->Clone(
        Form("h_sys_%s_up_xs", sources[is].name.c_str())));
    hup_out->SetDirectory(nullptr);

    TH1D* hdown_out = static_cast<TH1D*>(hdown->Clone(
        Form("h_sys_%s_down_xs", sources[is].name.c_str())));
    hdown_out->SetDirectory(nullptr);

    fout->cd();
    hup_out->Write();
    hdown_out->Write();

    hs_up.push_back(hup_out);
    hs_down.push_back(hdown_out);
  }

  TH1D* htot_up   = static_cast<TH1D*>(hs_up[0]->Clone("h_sys_total_up_xs"));
  TH1D* htot_down = static_cast<TH1D*>(hs_up[0]->Clone("h_sys_total_down_xs"));
  htot_up->SetDirectory(nullptr);
  htot_down->SetDirectory(nullptr);
  htot_up->Reset();
  htot_down->Reset();
  make_total(hs_up, hs_down, htot_up, htot_down);

  fout->cd();
  htot_up->Write();
  htot_down->Write();

  // pp cross section is drawn in [19, 70] GeV (matching get_final_spectra.cc).
  // Systematics are populated in truth bins 3-9 (centers 21.5..65 GeV).
  const double xmin = 19.0;
  const double xmax = 70.0;
  // y-range covers JES + JER total band — JES alone reaches ~0.5 at 65 GeV.
  const double ymin = -0.7;
  const double ymax =  0.7;
  draw_sys_canvas(hs_up, hs_down, htot_up, htot_down, sources, plot_dir, xmin, xmax, ymin, ymax);

  fout->Close();
  for (auto* f : ffiles) f->Close();

  std::cout << "Done → systematics_combined_pp.root + " << plot_dir << "/c_sys_xs_pp.pdf" << std::endl;
}
