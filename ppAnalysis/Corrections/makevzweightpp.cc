#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TLine.h"
#include "TLatex.h"
#include "TPad.h"
#include "TStyle.h"
#include "TSystem.h"

namespace
{
constexpr double kRatioMin = 0.0;
constexpr double kRatioMax = 3.0;
constexpr double kVzPlotMin = -60.0;
constexpr double kVzPlotMax = 60.0;

TH1D* load_hist(TFile* fin, const char* name, const char* clone_name)
{
    if (!fin) return nullptr;
    TH1D* h = static_cast<TH1D*>(fin->Get(name));
    if (!h) return nullptr;
    TH1D* clone = static_cast<TH1D*>(h->Clone(clone_name));
    clone->SetDirectory(nullptr);
    return clone;
}

TH1D* make_normalized_clone(TH1D* h, const char* name)
{
    TH1D* hnorm = static_cast<TH1D*>(h->Clone(name));
    hnorm->SetDirectory(nullptr);
    const double integral = hnorm->Integral();
    if (integral > 0.0) hnorm->Scale(1.0 / integral);
    return hnorm;
}

void draw_text(const char* text, double x, double y, double size = 0.035)
{
    TLatex latex;
    latex.SetNDC();
    latex.SetTextFont(42);
    latex.SetTextSize(size);
    latex.DrawLatex(x, y, text);
}

void draw_vz_ratio_panel(TH1D* hdata, TH1D* hmc, TH1D* hratio, const char* outname)
{
    TH1D* hdata_norm = make_normalized_clone(hdata, "h_vz_data_norm_draw");
    TH1D* hmc_norm = make_normalized_clone(hmc, "h_vz_mc_norm_draw");
    TH1D* hratio_draw = static_cast<TH1D*>(hratio->Clone("h_vz_ratio_draw"));
    hratio_draw->SetDirectory(nullptr);

    TCanvas* c = new TCanvas("c_vz_data_mc_ratio_panel_pp", "", 800, 800);
    TPad* pad1 = new TPad("pad1", "", 0.0, 0.30, 1.0, 1.0);
    TPad* pad2 = new TPad("pad2", "", 0.0, 0.0, 1.0, 0.30);

    pad1->SetLeftMargin(0.15);
    pad1->SetRightMargin(0.05);
    pad1->SetBottomMargin(0.0);
    pad1->SetTopMargin(0.10);
    pad1->SetTicks(1, 1);
    pad1->SetLogy();
    pad1->Draw();

    pad2->SetLeftMargin(0.15);
    pad2->SetRightMargin(0.05);
    pad2->SetBottomMargin(0.35);
    pad2->SetTopMargin(0.0);
    pad2->SetTicks(1, 1);
    pad2->SetGridy();
    pad2->Draw();

    hdata_norm->SetLineColor(kBlack);
    hdata_norm->SetMarkerColor(kBlack);
    hdata_norm->SetMarkerStyle(kFullCircle);
    hdata_norm->SetMarkerSize(1.0);
    hdata_norm->SetLineWidth(2);

    hmc_norm->SetLineColor(kRed + 1);
    hmc_norm->SetMarkerColor(kRed + 1);
    hmc_norm->SetMarkerStyle(kOpenCircle);
    hmc_norm->SetMarkerSize(0.9);
    hmc_norm->SetLineWidth(2);

    pad1->cd();
    hdata_norm->SetTitle("");
    hdata_norm->GetXaxis()->SetTitle("v_{z} [cm]");
    hdata_norm->GetYaxis()->SetTitle("Normalized counts");
    hdata_norm->GetXaxis()->CenterTitle();
    hdata_norm->GetYaxis()->CenterTitle();
    hdata_norm->GetXaxis()->SetLabelSize(0.0);
    hdata_norm->GetXaxis()->SetTitleSize(0.0);
    hdata_norm->GetYaxis()->SetTitleSize(0.05);
    hdata_norm->GetYaxis()->SetLabelSize(0.045);
    hdata_norm->GetYaxis()->SetTitleOffset(1.35);
    hdata_norm->GetXaxis()->SetRangeUser(kVzPlotMin, kVzPlotMax);
    hmc_norm->GetXaxis()->SetRangeUser(kVzPlotMin, kVzPlotMax);

    const int first_bin = hdata_norm->GetXaxis()->FindBin(kVzPlotMin + 1e-6);
    const int last_bin = hdata_norm->GetXaxis()->FindBin(kVzPlotMax - 1e-6);
    double ymax = 0.0;
    double ymin = 1e9;
    for (TH1D* h : {hdata_norm, hmc_norm}) {
        for (int ib = first_bin; ib <= last_bin; ++ib) {
            const double value = h->GetBinContent(ib);
            ymax = std::max(ymax, value);
            if (value > 0.0) ymin = std::min(ymin, value);
        }
    }
    if (ymax <= 0.0) ymax = 1.0;
    if (ymin >= 1e9) ymin = ymax * 1e-3;
    hdata_norm->GetYaxis()->SetRangeUser(std::max(1e-8, 0.5 * ymin), 30.0 * ymax);
    hdata_norm->Draw("EP");
    hmc_norm->Draw("EP SAME");

    TLegend* leg = new TLegend(0.35, 0.66, 0.67, 0.82);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.035);
    leg->AddEntry(hdata_norm, "Data", "lep");
    leg->AddEntry(hmc_norm, "MC", "lep");
    leg->Draw();

    draw_text("#bf{#it{sPHENIX}} Internal", 0.62, 0.85, 0.040);
    draw_text("pp #sqrt{s} = 200 GeV", 0.62, 0.79, 0.035);
    draw_text("|#eta| < 0.7", 0.62, 0.73, 0.035);
    draw_text("Calib. p_{T} > 16 GeV", 0.62, 0.67, 0.035);
    draw_text("Dijet selection", 0.62, 0.61, 0.035);

    pad2->cd();
    hratio_draw->SetLineColor(kBlack);
    hratio_draw->SetMarkerColor(kBlack);
    hratio_draw->SetMarkerStyle(kFullCircle);
    hratio_draw->SetMarkerSize(0.95);
    hratio_draw->SetLineWidth(2);
    hratio_draw->GetXaxis()->SetTitle("v_{z} [cm]");
    hratio_draw->GetYaxis()->SetTitle("Data / MC");
    hratio_draw->GetXaxis()->CenterTitle();
    hratio_draw->GetYaxis()->CenterTitle();
    hratio_draw->GetYaxis()->SetRangeUser(kRatioMin, kRatioMax);
    hratio_draw->GetXaxis()->SetTitleSize(0.12);
    hratio_draw->GetXaxis()->SetLabelSize(0.11);
    hratio_draw->GetYaxis()->SetTitleSize(0.10);
    hratio_draw->GetYaxis()->SetLabelSize(0.09);
    hratio_draw->GetYaxis()->SetTitleOffset(0.55);
    hratio_draw->GetYaxis()->SetNdivisions(505);
    hratio_draw->GetXaxis()->SetTickLength(0.09);
    hratio_draw->GetXaxis()->SetRangeUser(kVzPlotMin, kVzPlotMax);
    hratio_draw->Draw("EP");

    TLine* line = new TLine(kVzPlotMin, 1.0, kVzPlotMax, 1.0);
    line->SetLineStyle(2);
    line->SetLineWidth(2);
    line->Draw("same");

    c->SaveAs(outname);

    delete line;
    delete leg;
    delete pad1;
    delete pad2;
    delete c;
    delete hdata_norm;
    delete hmc_norm;
    delete hratio_draw;
}
}

void makevzweightpp()
{
    gStyle->SetOptStat(0);
    gSystem->mkdir("weightoutput", true);
    gSystem->mkdir("weightplots", true);

    TFile* fdata = TFile::Open("../HistMaker/hist_ppData_vz_jetpt.root", "READ");
    TFile* fmc = TFile::Open("../HistMaker/hist_ppMC_vz_jetpt.root", "READ");
    if (!fdata || fdata->IsZombie()) {
        std::cerr << "ERROR: cannot open ../HistMaker/hist_ppData_vz_jetpt.root" << std::endl;
        return;
    }
    if (!fmc || fmc->IsZombie()) {
        std::cerr << "ERROR: cannot open ../HistMaker/hist_ppMC_vz_jetpt.root" << std::endl;
        fdata->Close();
        return;
    }

    TH1D* hDataVz = load_hist(fdata, "h_vz", "h_vz_data");
    TH1D* hMCVz = load_hist(fmc, "h_vz", "h_vz_mc");
    fdata->Close();
    fmc->Close();

    if (!hDataVz || !hMCVz) {
        std::cerr << "ERROR: failed to load h_vz from one or both HistMaker outputs" << std::endl;
        delete hDataVz;
        delete hMCVz;
        return;
    }

    if (hDataVz->Integral() <= 0.0 || hMCVz->Integral() <= 0.0) {
        std::cerr << "ERROR: empty vz histogram detected. "
                  << "Data integral = " << hDataVz->Integral()
                  << ", MC integral = " << hMCVz->Integral() << std::endl;
        delete hDataVz;
        delete hMCVz;
        return;
    }

    TH1D* hDataVzNorm = make_normalized_clone(hDataVz, "h_vz_data_norm_tmp");
    TH1D* hMCVzNorm = make_normalized_clone(hMCVz, "h_vz_mc_norm_tmp");
    TH1D* hVzRatio = static_cast<TH1D*>(hDataVzNorm->Clone("h_vz_ratio"));
    hVzRatio->SetDirectory(nullptr);
    hVzRatio->SetTitle(";v_{z} [cm];Data / MC");
    hVzRatio->Divide(hMCVzNorm);

    TFile* fout = TFile::Open("weightoutput/out_weights_datamc_vzweight.root", "RECREATE");
    hDataVz->Write("h_vz_data");
    hMCVz->Write("h_vz_mc");
    hVzRatio->Write("h_vz_ratio");
    fout->Close();

    draw_vz_ratio_panel(hDataVz, hMCVz, hVzRatio, "weightplots/c_vz_data_mc_ratio_panel_vzweight.pdf");

    delete hDataVz;
    delete hMCVz;
    delete hDataVzNorm;
    delete hMCVzNorm;
    delete hVzRatio;
}
