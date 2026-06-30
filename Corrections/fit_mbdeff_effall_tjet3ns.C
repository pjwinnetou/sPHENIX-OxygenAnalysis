#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TFile.h"
#include "TF1.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TSystem.h"

#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "/sphenix/user/jpark4/Utility/commonUtility.h"

#include "../Headers/basicplotutils.h"

// Twin of fit_mbdeff_effall.C for the t_jet ±3 ns variant. Reads
// mbdeff_tjet3ns_dijet{0,1}.root and produces both E- and pT-binned fits.
// Plots land in mbdeff_effall_plots_dijet{0,1}/heffall*_tjet3ns_*.pdf, fits in
// mbdeff_effall_fits_tjet3ns_dijet{0,1}.root.

namespace
{
  constexpr const char* kBaseDir =
      "/sphenix/user/jpark4/Analysis/Oxygen/sPHENIX-OxygenAnalysis/Corrections";

  struct Cfg {
    std::string heff_prefix;
    std::string hden_prefix;
    std::string xtitle;
    std::string file_suffix;
    double fit_min, fit_max, draw_min, draw_max;
  };

  double reduced_chi2(const TF1* fit)
  {
    if (!fit || fit->GetNDF() <= 0) return std::numeric_limits<double>::infinity();
    return fit->GetChisquare() / fit->GetNDF();
  }

  TGraphErrors* make_graph(TH1D* hist, TH1D* hden, const Cfg& cfg)
  {
    std::vector<double> x, y, ey;
    for (int ib = 1; ib <= hist->GetNbinsX(); ++ib) {
      const double xc = hist->GetBinCenter(ib);
      const double v = hist->GetBinContent(ib);
      double e = hist->GetBinError(ib);
      const double den = hden ? hden->GetBinContent(ib) : 1.0;
      if (xc < cfg.fit_min || xc > cfg.fit_max) continue;
      if (!std::isfinite(v) || !std::isfinite(e)) continue;
      if (den <= 0.0) continue;
      if (e <= 0.0) e = 1.0 / std::sqrt(den);
      x.push_back(xc); y.push_back(v); ey.push_back(e);
    }
    TGraphErrors* g = new TGraphErrors(x.size());
    g->SetName(Form("g_%s", hist->GetName()));
    for (int i = 0; i < static_cast<int>(x.size()); ++i) {
      g->SetPoint(i, x[i], y[i]);
      g->SetPointError(i, 0.0, ey[i]);
    }
    SetGraphStyle2(g, 8, 0);
    g->SetMarkerSize(1.3);
    g->SetLineWidth(2);
    g->SetTitle(Form(";%s;MBD efficiency", cfg.xtitle.c_str()));
    return g;
  }

  TF1* fit_linear(TGraphErrors* g, double xmin, double xmax, const char* name)
  {
    if (!g || g->GetN() < 2) return nullptr;
    TF1* fit = new TF1(name, "[0] + [1]*x", xmin, xmax);
    fit->SetParameters(0.9, 0.0);
    fit->SetLineColor(kBlue + 1);
    fit->SetLineWidth(2);
    g->Fit(fit, "QRSN0");
    return fit;
  }

  void draw_plot(TH1D* hist, TGraphErrors* g, TF1* linear, const std::string& label,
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
    frame->GetXaxis()->SetRangeUser(cfg.draw_min, cfg.draw_max);
    frame->GetYaxis()->SetRangeUser(0.0, 1.35);
    frame->GetXaxis()->CenterTitle(); frame->GetYaxis()->CenterTitle();
    frame->GetXaxis()->SetTitleSize(0.045); frame->GetYaxis()->SetTitleSize(0.045);
    frame->GetXaxis()->SetLabelSize(0.040); frame->GetYaxis()->SetLabelSize(0.040);
    frame->GetYaxis()->SetTitleOffset(1.45);
    frame->GetXaxis()->SetNdivisions(505); frame->GetYaxis()->SetNdivisions(505);
    frame->Draw();
    g->Draw("P SAME");
    frame->Draw("AXIS SAME");

    if (linear) {
      linear->SetLineColor(kBlue + 1); linear->SetLineWidth(3); linear->SetLineStyle(1);
      linear->SetRange(cfg.draw_min, cfg.draw_max);
      linear->Draw("same");
    }

    TLegend* leg = new TLegend(0.38, 0.51, 0.62, 0.62);
    SetLegendStyle(leg); leg->SetTextSize(0.032);
    leg->AddEntry(g, "Data", "lep");
    if (linear) leg->AddEntry(linear, "Fit", "l");
    leg->Draw();

    drawText("#bf{#it{sPHENIX}} Internal",            0.58, 0.84, 1, 24);
    drawText("O+O #sqrt{#it{s}_{NN}} = 200 GeV",     0.58, 0.78, 1, 22);
    drawText(label.c_str(),                           0.58, 0.72, 1, 20);
    drawText("|t_{jet} - shift| < 3 ns",              0.58, 0.66, 1, 18);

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

      std::string dname = name;
      if (dname.rfind(cfg.heff_prefix, 0) == 0)
        dname = cfg.hden_prefix + dname.substr(cfg.heff_prefix.size());
      TH1D* hden = static_cast<TH1D*>(fin->Get(dname.c_str()));

      TGraphErrors* g = make_graph(h, hden, cfg);
      if (!g || g->GetN() < 2) { std::cerr << "Not enough pts " << name << std::endl;
                                 delete g; delete h; continue; }

      TF1* linear = fit_linear(g, cfg.fit_min, cfg.fit_max,
                               Form("f_linear_%s%s", name.c_str(), cfg.file_suffix.c_str()));
      const double chi2 = reduced_chi2(linear);

      std::string label = name;
      const std::string heffall_e_pref = "heffall_";
      const std::string heffall_pt_pref = "heffall_pt_";
      auto extract_cent = [](const std::string& n, const std::string& pref) {
        if (n == pref + "all") return std::string("0-100%");
        if (n.rfind(pref + "cent", 0) == 0) {
          int icent = std::stoi(n.substr((pref + "cent").size()));
          return std::string(cent_str[icent]);
        }
        return std::string("");
      };
      std::string lab_e  = extract_cent(name, heffall_e_pref);
      std::string lab_pt = extract_cent(name, heffall_pt_pref);
      if (!lab_e.empty())  label = lab_e;
      else if (!lab_pt.empty()) label = lab_pt;

      // file stem: insert "_tjet3ns" before the cent tag, e.g.
      //   heffall_cent0    → heffall_tjet3ns_cent0
      //   heffall_pt_cent0 → heffall_pt_tjet3ns_cent0
      std::string stem;
      auto inject = [&](const std::string& pref) {
        return pref + "tjet3ns_" + name.substr(pref.size());
      };
      if (name.rfind(heffall_pt_pref, 0) == 0)     stem = inject(heffall_pt_pref);
      else if (name.rfind(heffall_e_pref, 0) == 0) stem = inject(heffall_e_pref);
      else                                          stem = name + "_tjet3ns";

      draw_plot(h, g, linear, label, output_dir, cfg, stem);

      fout->cd();
      h->Write(Form("%s_tjet3ns", name.c_str()), TObject::kOverwrite);
      g->Write(Form("g_%s_tjet3ns", name.c_str()), TObject::kOverwrite);
      if (linear) linear->Write(Form("f_linear_%s_tjet3ns", name.c_str()), TObject::kOverwrite);

      std::cout << name << " [" << (applyDijetCut ? "dijet1" : "dijet0")
                << "]: chi2/ndf(linear)=" << chi2 << std::endl;

      delete linear; delete g; delete h;
    }
  }
}

void fit_mbdeff_effall_tjet3ns(const bool applyDijetCut = false)
{
  gStyle->SetOptStat(0);
  gStyle->SetEndErrorSize(0);

  const std::string dijet_tag  = applyDijetCut ? "_dijet1" : "_dijet0";
  const std::string output_dir = std::string(kBaseDir) + "/mbdeff_effall_plots" + dijet_tag;
  const std::string output_file = std::string(kBaseDir) + "/mbdeff_effall_fits_tjet3ns" + dijet_tag + ".root";
  const std::string input_file  = std::string(kBaseDir) + "/mbdeff_tjet3ns" + dijet_tag + ".root";

  gSystem->mkdir(output_dir.c_str(), true);

  TFile* fin = TFile::Open(input_file.c_str(), "READ");
  if (!fin || fin->IsZombie()) { std::cerr << "Failed to open " << input_file << std::endl; return; }
  TFile* fout = TFile::Open(output_file.c_str(), "RECREATE");
  if (!fout || fout->IsZombie()) { std::cerr << "Failed to create " << output_file << std::endl; fin->Close(); return; }

  // E-binned
  {
    Cfg cfg{ "heffall_", "hdenall_",
             "jet energy [GeV]",
             "_E",
             10.0, 70.0, 10.0, 75.0 };
    std::vector<std::string> names = {"heffall_cent0","heffall_cent1","heffall_cent2",
                                      "heffall_cent3","heffall_all"};
    run_one(fin, fout, output_dir, names, cfg, applyDijetCut);
  }
  // pT-binned
  {
    Cfg cfg{ "heffall_pt_", "hdenall_pt_",
             "jet p_{T}^{calib} [GeV]",
             "_pt",
             8.0, 60.0, 8.0, 65.0 };
    std::vector<std::string> names = {"heffall_pt_cent0","heffall_pt_cent1","heffall_pt_cent2",
                                      "heffall_pt_cent3","heffall_pt_all"};
    run_one(fin, fout, output_dir, names, cfg, applyDijetCut);
  }

  fout->Close(); fin->Close();
  std::cout << "fit_mbdeff_effall_tjet3ns: wrote " << output_file << std::endl;
}
