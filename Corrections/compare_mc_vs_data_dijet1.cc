// Overlay MC dijet1 vs data dijet1 (tjet3ns variant — no MBD-time subtraction).
// Reads:
//   mbdeff_mc_dijet1.root         (MC, heffall_*, heffall_pt_*)
//   mbdeff_tjet3ns_dijet1.root    (data, |t_jet - shift| < 3 ns)
// Writes:
//   mbd_effall_plots_mc_dijet1_vs_data/c_mc_vs_data_heffall(_pt)_*.pdf
//   compare_mc_vs_data_dijet1.{root,pdf}
//   compare_mc_vs_data_dijet1_pt.pdf

#include <iostream>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TF1.h"
#include "TFile.h"
#include "TGraphAsymmErrors.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TLine.h"
#include "TStyle.h"
#include "TSystem.h"

#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"

#include "../Headers/basicplotutils.h"

namespace {
struct Cfg { std::string xtitle; double xmin, xmax; };

void run_one(TFile* fmc, TFile* fdata, TFile* ffit_mc, TFile* ffit_data,
             TFile* fout, const char* plot_dir,
             const std::vector<std::string>& names,
             const std::vector<std::string>& labels,
             const Cfg& cfg, const std::string& multipdf)
{
  for (size_t i = 0; i < names.size(); ++i) {
    TH1D* hmc   = static_cast<TH1D*>(fmc  ->Get(names[i].c_str()));
    // Data hist+graph come from the fit-output file (rebinned to match the fit binning).
    TH1D* hdata = ffit_data ? static_cast<TH1D*>(ffit_data->Get(names[i].c_str()))
                            : static_cast<TH1D*>(fdata    ->Get(names[i].c_str()));
    if (!hmc || !hdata) { std::cerr << "Missing " << names[i] << std::endl; continue; }

    const std::string g_name = std::string("g_") + names[i];
    TGraphAsymmErrors* gmc   = static_cast<TGraphAsymmErrors*>(fmc->Get(g_name.c_str()));
    TGraphAsymmErrors* gdata = ffit_data ? static_cast<TGraphAsymmErrors*>(ffit_data->Get(g_name.c_str()))
                                         : static_cast<TGraphAsymmErrors*>(fdata    ->Get(g_name.c_str()));
    if (!gmc || !gdata) { std::cerr << "Missing " << g_name << std::endl; continue; }

    const std::string fit_mc_name   = std::string("f_linear_") + names[i];
    const std::string fit_data_name = std::string("f_linear_") + names[i];
    TF1* fit_mc   = ffit_mc   ? static_cast<TF1*>(ffit_mc  ->Get(fit_mc_name.c_str()))   : nullptr;
    TF1* fit_data = ffit_data ? static_cast<TF1*>(ffit_data->Get(fit_data_name.c_str())) : nullptr;
    if (fit_mc)   fit_mc   = static_cast<TF1*>(fit_mc  ->Clone(Form("%s_mcvsdata", fit_mc_name.c_str())));
    if (fit_data) fit_data = static_cast<TF1*>(fit_data->Clone(Form("%s_mcvsdata", fit_data_name.c_str())));

    hmc   = static_cast<TH1D*>(hmc  ->Clone(Form("%s_mc_dijet1",   names[i].c_str())));
    hdata = static_cast<TH1D*>(hdata->Clone(Form("%s_data_dijet1", names[i].c_str())));
    hmc  ->SetDirectory(nullptr);
    hdata->SetDirectory(nullptr);

    gmc   = static_cast<TGraphAsymmErrors*>(gmc  ->Clone(Form("%s_mc_dijet1",   g_name.c_str())));
    gdata = static_cast<TGraphAsymmErrors*>(gdata->Clone(Form("%s_data_dijet1", g_name.c_str())));

    gdata->SetMarkerStyle(kOpenCircle); gdata->SetMarkerSize(1.0);
    gdata->SetMarkerColor(kBlack);      gdata->SetLineColor(kBlack);      gdata->SetLineWidth(2);
    gmc  ->SetMarkerStyle(kOpenSquare); gmc  ->SetMarkerSize(1.0);
    gmc  ->SetMarkerColor(kRed + 1);    gmc  ->SetLineColor(kRed + 1);    gmc  ->SetLineWidth(2);

    TCanvas* c = new TCanvas(Form("c_mc_vs_data_%s", names[i].c_str()), "", 800, 700);
    SetBasicCanvas(c);
    c->SetLeftMargin(0.14); c->SetBottomMargin(0.13);
    c->SetTopMargin(0.08);  c->SetRightMargin(0.04);
    c->SetTicks(1, 1);

    TH1D* frame = static_cast<TH1D*>(hmc->Clone(Form("hframe_%s_mcvsdata", names[i].c_str())));
    frame->SetDirectory(nullptr); frame->Reset(); frame->SetTitle("");
    // Suppress the inherited (red) baseline that TH1::Paint draws across the
    // bottom of an empty histogram with the cloned line color.
    frame->SetLineColor(0); frame->SetLineWidth(0);
    frame->GetXaxis()->SetTitle(cfg.xtitle.c_str());
    frame->GetYaxis()->SetTitle("MBD efficiency");
    frame->GetXaxis()->SetRangeUser(cfg.xmin, cfg.xmax);
    frame->GetYaxis()->SetRangeUser(0.6, 1.35);
    frame->GetXaxis()->CenterTitle(); frame->GetYaxis()->CenterTitle();
    frame->GetXaxis()->SetTitleSize(0.045); frame->GetYaxis()->SetTitleSize(0.045);
    frame->GetXaxis()->SetLabelSize(0.040); frame->GetYaxis()->SetLabelSize(0.040);
    frame->GetYaxis()->SetTitleOffset(1.45);
    frame->GetXaxis()->SetNdivisions(505); frame->GetYaxis()->SetNdivisions(505);
    frame->Draw();

    gdata->Draw("P E1 SAME");
    gmc  ->Draw("P E1 SAME");

    // Draw the fit only over its own fit range (avoids misleading extrapolation
    // in cent3, which is fit only over [10,30] / [8,25]).
    if (fit_data) {
      fit_data->SetLineColor(kBlack);   fit_data->SetLineWidth(3); fit_data->SetLineStyle(1);
      fit_data->SetFillStyle(0);
      fit_data->Draw("same");
    }
    if (fit_mc) {
      fit_mc->SetLineColor(kRed + 1);   fit_mc->SetLineWidth(3); fit_mc->SetLineStyle(1);
      fit_mc->SetFillStyle(0);
      fit_mc->Draw("same");
    }

    TLine* lunity = new TLine(cfg.xmin, 1.0, cfg.xmax, 1.0);
    lunity->SetLineStyle(2); lunity->SetLineColor(kGray + 1); lunity->Draw();

    TLegend* leg = new TLegend(0.40, 0.28, 0.70, 0.40);
    SetLegendStyle(leg); leg->SetTextSize(0.032);
    leg->AddEntry(gdata, "Data", "lep");
    leg->AddEntry(gmc,   "MC",   "lep");
    leg->Draw();

    TLegend* legf = new TLegend(0.70, 0.28, 0.92, 0.40);
    SetLegendStyle(legf); legf->SetTextSize(0.032);
    if (fit_data) legf->AddEntry(fit_data, "Data fit", "l");
    if (fit_mc)   legf->AddEntry(fit_mc,   "MC fit",   "l");
    legf->Draw();

    drawText("#bf{#it{sPHENIX}} Internal",        0.58, 0.855, 1, 24);
    drawText("O+O #sqrt{#it{s}_{NN}} = 200 GeV",  0.58, 0.795, 1, 22);
    drawText(Form("|#eta| < 0.7, %s", labels[i].c_str()), 0.58, 0.735, 1, 20);

    const std::string out_pdf =
        std::string(plot_dir) + "/c_mc_vs_data_" + names[i] + ".pdf";
    c->SaveAs(out_pdf.c_str());

    if (i == 0) c->SaveAs((multipdf + "(").c_str());
    else if (i + 1 == names.size()) c->SaveAs((multipdf + ")").c_str());
    else c->SaveAs(multipdf.c_str());

    fout->cd();
    hmc  ->Write();
    hdata->Write();
    gmc  ->Write();
    gdata->Write();
    if (fit_mc)   fit_mc  ->Write();
    if (fit_data) fit_data->Write();

    delete frame; delete leg; delete legf; delete c;
    delete fit_mc; delete fit_data;
    delete gmc; delete gdata;
  }
}
}  // namespace

void compare_mc_vs_data_dijet1()
{
  gStyle->SetOptStat(0);
  gStyle->SetEndErrorSize(0);

  TFile* fmc   = TFile::Open("mbdeff_mc_dijet1.root", "READ");
  TFile* fdata = TFile::Open("mbdeff_dijet1.root",    "READ");
  if (!fmc || fmc->IsZombie() || !fdata || fdata->IsZombie()) {
    std::cerr << "compare_mc_vs_data_dijet1: cannot open MC or data dijet1 file" << std::endl;
    return;
  }

  TFile* ffit_mc   = TFile::Open("mbdeff_effall_fits_mc_dijet1.root",  "READ");
  TFile* ffit_data = TFile::Open("mbdeff_effall_fits_dijet1.root", "READ");
  if (!ffit_mc || ffit_mc->IsZombie()) {
    std::cerr << "compare_mc_vs_data_dijet1: cannot open MC fit file (fits will be skipped)" << std::endl;
    ffit_mc = nullptr;
  }
  if (!ffit_data || ffit_data->IsZombie()) {
    std::cerr << "compare_mc_vs_data_dijet1: cannot open data fit file (fits will be skipped)" << std::endl;
    ffit_data = nullptr;
  }

  const char* plot_dir = "mbd_effall_plots_mc_dijet1_vs_data";
  gSystem->mkdir(plot_dir, true);

  TFile* fout = TFile::Open("compare_mc_vs_data_dijet1.root", "RECREATE");
  const std::vector<std::string> labels = {"0-20%", "20-40%", "40-60%", "60-80%", "0-100%"};

  {
    Cfg cfg{"jet energy [GeV]", 10.0, 75.0};
    std::vector<std::string> names = {"heffall_cent0","heffall_cent1","heffall_cent2",
                                      "heffall_cent3","heffall_all"};
    run_one(fmc, fdata, ffit_mc, ffit_data, fout, plot_dir, names, labels, cfg,
            "compare_mc_vs_data_dijet1.pdf");
  }
  {
    Cfg cfg{"jet p_{T}^{calib} [GeV]", 8.0, 65.0};
    std::vector<std::string> names = {"heffall_pt_cent0","heffall_pt_cent1","heffall_pt_cent2",
                                      "heffall_pt_cent3","heffall_pt_all"};
    run_one(fmc, fdata, ffit_mc, ffit_data, fout, plot_dir, names, labels, cfg,
            "compare_mc_vs_data_dijet1_pt.pdf");
  }

  fout->Close(); fmc->Close(); fdata->Close();
  if (ffit_mc)   ffit_mc  ->Close();
  if (ffit_data) ffit_data->Close();
  std::cout << "compare_mc_vs_data_dijet1: wrote compare_mc_vs_data_dijet1{,_pt}.pdf + per-cent PDFs in "
            << plot_dir << "/" << std::endl;
}
