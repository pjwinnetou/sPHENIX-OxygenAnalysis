#include <cmath>
#include <iostream>
#include <limits>
#include <string>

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

#include "../../Headers/basicplotutils.h"
#include "../../Corrections/eff_kbjeffrey_helper.h"

// Falling-logistic fit + draw of the pp MC MBD-efficiency. Reads
// mbdeff_mc_pp.root (hnumall, hdenall), rebins both by 2, recomputes the
// efficiency via mbdeff::compute_eff_pair, fits with
//   f(E) = p_low + (p_high - p_low) / (1 + exp((E - E0)/sigma))
// Writes the rebinned heffall + fit to mbdeff_effall_fits_mc_pp.root and a
// PDF into mbd_effall_plots_mc_pp/.

namespace {
constexpr const char* kBaseDir =
    "/sphenix/user/jpark4/Analysis/Oxygen/sPHENIX-OxygenAnalysis/ppAnalysis/Corrections";

struct Cfg {
    std::string xtitle;
    double fit_min, fit_max, draw_min, draw_max;
};

double reduced_chi2(const TF1* fit)
{
    if (!fit || fit->GetNDF() <= 0) return std::numeric_limits<double>::infinity();
    return fit->GetChisquare() / fit->GetNDF();
}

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

TF1* fit_logistic(TH1D* h, double xmin, double xmax, const char* name)
{
    if (!h) return nullptr;
    // p_low + (p_high - p_low) / (1 + exp((x - E0)/sigma))
    // [0]=p_low, [1]=p_high, [2]=E0, [3]=sigma
    TF1* fit = new TF1(name,
                       "[0] + ([1] - [0]) / (1.0 + TMath::Exp((x - [2])/[3]))",
                       xmin, xmax);
    fit->SetParNames("p_low", "p_high", "E0", "sigma");
    fit->SetParameters(0.30, 0.70, 35.0, 10.0);
    fit->SetParLimits(0, 0.0, 1.0);
    fit->SetParLimits(1, 0.0, 1.0);
    fit->SetParLimits(2, xmin, xmax);
    fit->SetParLimits(3, 0.5, 50.0);
    fit->SetLineColor(kBlue + 1);
    fit->SetLineWidth(2);
    h->Fit(fit, "QRSN0");
    return fit;
}

// Sharper-tailed alternative to the logistic: complementary-erf, which
// approaches its plateaus as exp(-z^2) instead of exp(-z). Helps when the
// data plateau is reached faster than the logistic tail allows.
//   f(x) = p_low + (p_high - p_low) * 0.5 * Erfc((x - E0)/sigma)
//   [0]=p_low (high-x asymptote), [1]=p_high (low-x asymptote), [2]=E0, [3]=sigma
TF1* fit_erfc(TH1D* h, double xmin, double xmax, const char* name)
{
    if (!h) return nullptr;
    TF1* fit = new TF1(name,
                       "[0] + ([1] - [0]) * 0.5 * TMath::Erfc((x - [2])/[3])",
                       xmin, xmax);
    fit->SetParNames("p_low", "p_high", "E0", "sigma");
    fit->SetParameters(0.15, 0.85, 20.0, 12.0);
    fit->SetParLimits(0, 0.0, 1.0);
    fit->SetParLimits(1, 0.0, 1.0);
    fit->SetParLimits(2, xmin, xmax);
    fit->SetParLimits(3, 0.5, 50.0);
    fit->SetLineColor(kBlue + 1);
    fit->SetLineWidth(2);
    h->Fit(fit, "QRSN0");
    return fit;
}

// Exponential decay to a plateau:
//   f(x) = p_low + A * exp(-x/tau)
//   [0]=p_low (high-x asymptote), [1]=A (amplitude), [2]=tau (decay scale)
// 3 parameters, no asymptote/transition degeneracy — usually the cleanest
// fit for monotone-falling-to-plateau data.
TF1* fit_expdecay(TH1D* h, double xmin, double xmax, const char* name)
{
    if (!h) return nullptr;
    TF1* fit = new TF1(name,
                       "[0] + [1] * TMath::Exp(-x/[2])",
                       xmin, xmax);
    fit->SetParNames("p_low", "A", "tau");
    fit->SetParameters(0.15, 0.70, 20.0);
    fit->SetParLimits(0, 0.0, 1.0);
    fit->SetParLimits(1, 0.0, 1.5);
    fit->SetParLimits(2, 1.0, 200.0);
    fit->SetLineColor(kBlue + 1);
    fit->SetLineWidth(2);
    h->Fit(fit, "QRSN0");
    return fit;
}

// Hill / generalized-logistic (sigmoid with power-law tails). Often a better
// fit than the standard logistic when the data plateaus are reached gradually
// (slow tails) but the transition itself is sharp:
//   f(x) = p_low + (p_high - p_low) / (1 + (x/E0)^n)
//   [0]=p_low (high-x asymptote), [1]=p_high (low-x asymptote),
//   [2]=E0 (half-fall point), [3]=n (Hill exponent / steepness)
TF1* fit_hill(TH1D* h, double xmin, double xmax, const char* name)
{
    if (!h) return nullptr;
    TF1* fit = new TF1(name,
                       "[0] + ([1] - [0]) / (1.0 + TMath::Power(x/[2], [3]))",
                       xmin, xmax);
    fit->SetParNames("p_low", "p_high", "E0", "n");
    fit->SetParameters(0.10, 0.85, 25.0, 2.0);
    fit->SetParLimits(0, 0.0, 1.0);
    fit->SetParLimits(1, 0.0, 1.0);
    fit->SetParLimits(2, std::max(1e-3, xmin), xmax);
    fit->SetParLimits(3, 0.2, 10.0);
    fit->SetLineColor(kBlue + 1);
    fit->SetLineWidth(2);
    h->Fit(fit, "QRSN0");
    return fit;
}

// Stretched exponential / Weibull-shaped sigmoid. n>1 gives a steeper-than-
// exponential transition with relatively flat tails on both sides — useful
// when neither logistic nor pure exponential captures the central slope.
//   f(x) = p_low + A * exp(-(x/[2])^[3])
TF1* fit_stretched(TH1D* h, double xmin, double xmax, const char* name)
{
    if (!h) return nullptr;
    TF1* fit = new TF1(name,
                       "[0] + [1] * TMath::Exp(-TMath::Power(x/[2], [3]))",
                       xmin, xmax);
    fit->SetParNames("p_low", "A", "E0", "n");
    fit->SetParameters(0.10, 0.75, 30.0, 1.3);
    fit->SetParLimits(0, 0.0, 1.0);
    fit->SetParLimits(1, 0.0, 1.5);
    fit->SetParLimits(2, std::max(1e-3, xmin), xmax);
    fit->SetParLimits(3, 0.3, 5.0);
    fit->SetLineColor(kBlue + 1);
    fit->SetLineWidth(2);
    h->Fit(fit, "QRSN0");
    return fit;
}

using FitFnPtr = TF1* (*)(TH1D*, double, double, const char*);

void draw_plot(TH1D* hist, TGraphAsymmErrors* graph, TF1* linear,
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
    frame->GetYaxis()->SetRangeUser(0.0, 1.1);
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
        linear->SetRange(cfg.fit_min, cfg.fit_max);
        linear->Draw("same");
    }

    TLegend* leg = new TLegend(0.38, 0.71, 0.62, 0.82);
    SetLegendStyle(leg); leg->SetTextSize(0.030);
    leg->AddEntry(graph ? static_cast<TObject*>(graph) : static_cast<TObject*>(hist), "MC", "lep");
    if (linear) leg->AddEntry(linear, "Fit", "l");
    leg->Draw();

    double xpos = 0.65, ypos = 0.86;
    double ydiff = 0.05;
    drawText("#bf{#it{sPHENIX}} Internal",       xpos, ypos,             1, 22);
    drawText("pp #sqrt{s} = 200 GeV",            xpos, ypos -     ydiff, 1, 21);
    drawText("Pythia",                           xpos, ypos - 2 * ydiff, 1, 18);
    drawText("|#eta| < 0.7",                     xpos, ypos - 3 * ydiff, 1, 18);
    drawText("anti-k_{t} #it{R}=0.4",            xpos, ypos - 4 * ydiff, 1, 18);
    dashedLine(cfg.draw_min, 1, cfg.draw_max, 1, 1, 1);
    c->SaveAs((output_dir + "/" + stem + ".pdf").c_str());
    delete frame; delete leg; delete c;
}

void run_one(TFile* fin, TFile* fout, const std::string& output_dir,
             const std::string& name, const Cfg& cfg,
             const std::string& num_in_name = "hnumall",
             const std::string& den_in_name = "hdenall",
             int rebin = 2,
             FitFnPtr fit_fn = fit_logistic)
{
    TH1D* hnum_in = static_cast<TH1D*>(fin->Get(num_in_name.c_str()));
    TH1D* hden_in = static_cast<TH1D*>(fin->Get(den_in_name.c_str()));
    if (!hnum_in || !hden_in) {
        std::cerr << "Missing " << num_in_name << " / " << den_in_name << std::endl; return;
    }
    TH1D* hnum = static_cast<TH1D*>(hnum_in->Clone((num_in_name + "_rebin").c_str()));
    TH1D* hden = static_cast<TH1D*>(hden_in->Clone((den_in_name + "_rebin").c_str()));
    hnum->SetDirectory(nullptr);
    hden->SetDirectory(nullptr);
    if (rebin > 1) {
        hnum->Rebin(rebin);
        hden->Rebin(rebin);
    }

    auto pe = mbdeff::compute_eff_pair(hnum, hden, name);
    TH1D* h = pe.h;
    TGraphAsymmErrors* g = pe.g;
    if (!h) {
        std::cerr << "compute_eff_pair failed" << std::endl;
        delete hnum; delete hden; return;
    }

    if (count_fit_points(h, cfg) < 4) {
        std::cerr << "Not enough pts " << name << std::endl;
        delete h; delete g; delete hnum; delete hden; return;
    }

    TF1* fitfn = fit_fn(h, cfg.fit_min, cfg.fit_max,
                        Form("f_fit_%s", name.c_str()));
    const double chi2 = reduced_chi2(fitfn);

    draw_plot(h, g, fitfn, output_dir, cfg, name);

    fout->cd();
    h   ->Write(name.c_str(),                          TObject::kOverwrite);
    hnum->Write((num_in_name + "_rebin").c_str(),      TObject::kOverwrite);
    hden->Write((den_in_name + "_rebin").c_str(),      TObject::kOverwrite);
    if (g)     g    ->Write(Form("g_%s",     name.c_str()), TObject::kOverwrite);
    if (fitfn) fitfn->Write(Form("f_fit_%s", name.c_str()), TObject::kOverwrite);

    std::cout << name << ": chi2/ndf=" << chi2 << "  params:";
    for (int ip = 0; ip < fitfn->GetNpar(); ++ip) {
        std::cout << " " << fitfn->GetParName(ip) << "=" << fitfn->GetParameter(ip);
    }
    std::cout << std::endl;

    delete fitfn; delete h; delete g; delete hnum; delete hden;
}
}  // namespace

void fit_mbdeffpp_effall_mc()
{
    gStyle->SetOptStat(0);
    gStyle->SetEndErrorSize(0);

    const std::string output_dir  = std::string(kBaseDir) + "/mbd_effall_plots_mc_pp";
    const std::string output_file = std::string(kBaseDir) + "/mbdeff_effall_fits_mc_pp.root";
    const std::string input_file  = std::string(kBaseDir) + "/mbdeff_mc_pp.root";

    gSystem->mkdir(output_dir.c_str(), true);

    TFile* fin = TFile::Open(input_file.c_str(), "READ");
    if (!fin || fin->IsZombie()) { std::cerr << "Failed to open " << input_file << std::endl; return; }
    TFile* fout = TFile::Open(output_file.c_str(), "RECREATE");
    if (!fout || fout->IsZombie()) { std::cerr << "Failed to create " << output_file << std::endl;
                                     fin->Close(); return; }

    Cfg cfg{ "Leading jet energy [GeV]", 5.0, 70.0, 5.0, 75.0 };
    run_one(fin, fout, output_dir, "heffall", cfg);

    // Per-event, leading reco-sub jet ENERGY (fine 1 GeV bins, 0-100).
    // Rebin by 4 → 4 GeV fit bins, suppresses high-E bin-to-bin noise so the
    // fit isn't dragged by a few outliers.
    // Fit only the physically meaningful region: leading reco-sub jet E in
    // [5, 70] GeV. Below 5 GeV is noise; above 70 GeV the bins are statistics-
    // limited and pull the fit unphysically.
    Cfg cfg_reco{ "Leading reco-sub jet E [GeV]", 5.0, 70.0, 0.0, 100.0 };
    run_one(fin, fout, output_dir, "heffall_reco", cfg_reco,
            "hnumall_reco", "hdenall_reco", /*rebin=*/4, fit_stretched);

    fout->Close(); fin->Close();
    std::cout << "fit_mbdeffpp_effall_mc: wrote " << output_file << std::endl;
}
