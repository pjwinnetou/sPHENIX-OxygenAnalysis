#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TFile.h"
#include "TF1.h"
#include "TGraphAsymmErrors.h"
#include "TH1D.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TSystem.h"

#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "/sphenix/user/jpark4/Utility/commonUtility.h"

#include "../Headers/basicplotutils.h"

// Pol1 fits of the MC MBD-efficiency hists (heffall_*, heffall_pt_*). Reads
// mbdeff_mc_dijet{0,1}.root, writes mbdeff_effall_fits_mc_dijet{0,1}.root, and
// drops per-cent PDFs into mbd_effall_plots_mc_dijet{0,1}/.

namespace {
constexpr const char* kBaseDir =
    "/sphenix/user/jpark4/Analysis/Oxygen/sPHENIX-OxygenAnalysis/Corrections";

struct Cfg {
  std::string xtitle;
  double fit_min, fit_max, draw_min, draw_max;
};

double reduced_chi2(const TF1* fit)
{
  if (!fit || fit->GetNDF() <= 0) return std::numeric_limits<double>::infinity();
  return fit->GetChisquare() / fit->GetNDF();
}

// Count bins inside the fit range that carry a usable (binomial) error.
int count_fit_points(const TH1D* h, const Cfg& cfg)
{
  int n = 0;
  for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
    const double xc = h->GetBinCenter(ib);
    if (xc < cfg.fit_min || xc > cfg.fit_max) continue;
    if (h->GetBinError(ib) > 0.0) ++n;
  }
  return n;
}

TF1* fit_linear(TH1D* h, double xmin, double xmax, const char* name)
{
  if (!h) return nullptr;
  TF1* fit = new TF1(name, "[0] + [1]*x", xmin, xmax);
  fit->SetParameters(0.9, 0.0);
  fit->SetLineColor(kBlue + 1);
  fit->SetLineWidth(2);
  h->Fit(fit, "QRSN0");
  return fit;
}

void draw_plot(TH1D* hist, TGraphAsymmErrors* graph, TF1* linear, const std::string& label,
               const std::string& output_dir, const Cfg& cfg, const std::string& stem)
{
  TCanvas* c = new TCanvas(Form("c_%s", hist->GetName()), "", 800, 700);
  SetBasicCanvas(c);
  c->SetLeftMargin(0.14); c->SetBottomMargin(0.13);
  c->SetTopMargin(0.08);  c->SetRightMargin(0.04);
  c->SetTicks(1, 1);

  TH1D* frame = static_cast<TH1D*>(hist->Clone(Form("hframe_%s", hist->GetName())));
  frame->SetDirectory(nullptr); frame->Reset(); frame->SetTitle("");
  frame->GetXaxis()->SetTitle(cfg.xtitle.c_str());
  frame->GetYaxis()->SetTitle("MBD efficiency");
  frame->GetXaxis()->SetTitle("Jet Energy [GeV]");
  frame->GetXaxis()->SetRangeUser(cfg.draw_min, cfg.draw_max);
  frame->GetYaxis()->SetRangeUser(0.6, 1.35);
  frame->GetXaxis()->CenterTitle(); frame->GetYaxis()->CenterTitle();
  frame->GetXaxis()->SetTitleSize(0.045); frame->GetYaxis()->SetTitleSize(0.045);
  frame->GetXaxis()->SetLabelSize(0.040); frame->GetYaxis()->SetLabelSize(0.040);
  frame->GetYaxis()->SetTitleOffset(1.45);
  frame->GetXaxis()->SetNdivisions(505); frame->GetYaxis()->SetNdivisions(505);
  frame->Draw();
  if (graph) {
    graph->SetMarkerStyle(20);
    graph->SetMarkerSize(1.3);
    graph->SetMarkerColor(kBlack);
    graph->SetLineColor(kBlack);
    graph->SetLineWidth(2);
    graph->Draw("P E1 SAME");
  } else {
    hist->SetMarkerStyle(20);
    hist->SetMarkerSize(1.3);
    hist->SetMarkerColor(kBlack);
    hist->SetLineColor(kBlack);
    hist->SetLineWidth(2);
    hist->GetXaxis()->SetRangeUser(cfg.draw_min, cfg.draw_max);
    hist->Draw("E1 X0 SAME");
  }
  frame->Draw("AXIS SAME");

  if (linear) {
    linear->SetLineColor(kBlue + 1); linear->SetLineWidth(3); linear->SetLineStyle(1);
    // Keep the TF1's fit range (no SetRange override) so the line stops at
    // the actual fit boundary instead of extrapolating in cent3.
    linear->Draw("same");
  }

  TLegend* leg = new TLegend(0.38, 0.71, 0.62, 0.82);
  SetLegendStyle(leg); leg->SetTextSize(0.030);
  leg->AddEntry(graph ? static_cast<TObject*>(graph) : static_cast<TObject*>(hist), "MC", "lep");
  if (linear) leg->AddEntry(linear, "Fit", "l");
  leg->Draw();

  double xpos = 0.65, ypos = 0.86;
  double ydiff = 0.05;
  drawText("#bf{#it{sPHENIX}} Internal",           xpos, ypos, 1, 22);
  drawText("O+O #sqrt{#it{s}_{NN}} = 200 GeV",     xpos, ypos - ydiff, 1, 21);
  drawText("Pythia + Hijing", xpos, ypos - 2 * ydiff, 1, 18);
  drawText("|#eta| < 0.7", xpos, ypos - 3 * ydiff, 1, 18);
  drawText("anti-k_{t} R=0.4", xpos, ypos - 4 * ydiff, 1, 18);
  drawText(label.c_str(), xpos, ypos - 5 * ydiff, 1, 18);
  dashedLine(10,1,75,1,1,1);
  c->SaveAs((output_dir + "/" + stem + ".pdf").c_str());
  delete frame; delete leg; delete c;
}

void run_one(TFile* fin, TFile* fout, const std::string& output_dir,
             const std::vector<std::string>& names, const Cfg& cfg, bool applyDijetCut)
{
  for (const std::string& name : names) {
    TH1D* h_in = static_cast<TH1D*>(fin->Get(name.c_str()));
    if (!h_in) { std::cerr << "Missing " << name << std::endl; continue; }
    TH1D* h = static_cast<TH1D*>(h_in->Clone(name.c_str()));
    h->SetDirectory(nullptr);

    const std::string g_in_name = std::string("g_") + name;
    TGraphAsymmErrors* g_in = static_cast<TGraphAsymmErrors*>(fin->Get(g_in_name.c_str()));
    TGraphAsymmErrors* g = nullptr;
    if (g_in) {
      g = static_cast<TGraphAsymmErrors*>(g_in->Clone(g_in_name.c_str()));
    }

    if (count_fit_points(h, cfg) < 2) {
      std::cerr << "Not enough pts " << name << std::endl; delete h; delete g; continue;
    }

    TF1* linear = fit_linear(h, cfg.fit_min, cfg.fit_max,
                             Form("f_linear_%s", name.c_str()));
    const double chi2 = reduced_chi2(linear);

    std::string label = name;
    const std::string heff_e_pref  = "heffall_";
    const std::string heff_pt_pref = "heffall_pt_";
    auto extract_label = [](const std::string& n, const std::string& pref) {
      if (n == pref + "all") return std::string("0-100%");
      if (n.rfind(pref + "cent", 0) == 0) {
        int icent = std::stoi(n.substr((pref + "cent").size()));
        return std::string(cent_str[icent]);
      }
      return std::string("");
    };
    std::string lab_e  = extract_label(name, heff_e_pref);
    std::string lab_pt = extract_label(name, heff_pt_pref);
    if (!lab_pt.empty())     label = lab_pt;
    else if (!lab_e.empty()) label = lab_e;

    draw_plot(h, g, linear, label, output_dir, cfg, name);

    fout->cd();
    h->Write(name.c_str(), TObject::kOverwrite);
    if (g)      g->Write(Form("g_%s", name.c_str()), TObject::kOverwrite);
    if (linear) linear->Write(Form("f_linear_%s", name.c_str()), TObject::kOverwrite);

    std::cout << name << " [" << (applyDijetCut ? "dijet1" : "dijet0")
              << "]: chi2/ndf(linear)=" << chi2 << std::endl;

    delete linear; delete h; delete g;
  }
}
}  // namespace

void fit_mbdeff_effall_mc(const bool applyDijetCut = false)
{
  gStyle->SetOptStat(0);
  gStyle->SetEndErrorSize(0);

  const std::string dijet_tag   = applyDijetCut ? "_dijet1" : "_dijet0";
  const std::string output_dir  = std::string(kBaseDir) + "/mbd_effall_plots_mc" + dijet_tag;
  const std::string output_file = std::string(kBaseDir) + "/mbdeff_effall_fits_mc" + dijet_tag + ".root";
  const std::string input_file  = std::string(kBaseDir) + "/mbdeff_mc" + dijet_tag + ".root";

  gSystem->mkdir(output_dir.c_str(), true);

  TFile* fin = TFile::Open(input_file.c_str(), "READ");
  if (!fin || fin->IsZombie()) { std::cerr << "Failed to open " << input_file << std::endl; return; }
  TFile* fout = TFile::Open(output_file.c_str(), "RECREATE");
  if (!fout || fout->IsZombie()) { std::cerr << "Failed to create " << output_file << std::endl; fin->Close(); return; }

  {
    Cfg cfg{ "jet energy [GeV]", 10.0, 70.0, 10.0, 75.0 };
    std::vector<std::string> names = {"heffall_cent0","heffall_cent1","heffall_cent2",
                                      "heffall_cent3","heffall_all"};
    run_one(fin, fout, output_dir, names, cfg, applyDijetCut);
  }
  {
    Cfg cfg{ "jet p_{T}^{calib} [GeV]", 8.0, 60.0, 8.0, 65.0 };
    std::vector<std::string> names = {"heffall_pt_cent0","heffall_pt_cent1","heffall_pt_cent2",
                                      "heffall_pt_cent3","heffall_pt_all"};
    run_one(fin, fout, output_dir, names, cfg, applyDijetCut);
  }

  fout->Close(); fin->Close();
  std::cout << "fit_mbdeff_effall_mc: wrote " << output_file << std::endl;
}
