#include <iostream>
#include <string>
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLegend.h"
#include "TLine.h"
#include "TStyle.h"
#include "TSystem.h"
#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "../Headers/basicplotutils.h"
#include "../Headers/analysiscuts.h"

// Companion to investigate_dip.C — reads the diagnostic ROOT and produces
// per-pT-slice eta-phi ratio maps, 1D ratio overlays vs eta/phi, and p_{T}
// shape diagnostics (raw, calibrated). Plus a Jet-energy 16-19 GeV focal
// window family (miss/ratio/MB&Live vs run, vs eta, vs phi).
// Saves into plotdir/.

namespace {

constexpr int kNSlice = 5;
const char* const kSliceTag[kNSlice]   = {"pt10_15", "pt15_18", "pt18_22", "pt22_26", "pt26_32"};
const char* const kSliceLabel[kNSlice] = {"10 < p_{T}^{calib.} < 15", "15 < p_{T}^{calib.} < 18",
                                          "18 < p_{T}^{calib.} < 22", "22 < p_{T}^{calib.} < 26",
                                          "26 < p_{T}^{calib.} < 32"};
const int kSliceColor[kNSlice] = {kAzure+2, kGreen+2, kRed+1, kOrange+7, kViolet+1};

void style_hist(TH1* h, int col, int marker, float msize = 1.0)
{
    h->SetMarkerColor(col);
    h->SetLineColor(col);
    h->SetMarkerStyle(marker);
    h->SetMarkerSize(msize);
    h->SetLineWidth(2);
}

// Manual binomial ratio: r = num/den with sigma_r = sqrt(p(1-p)/N_den).
// Avoids TH1::Divide("B") edge cases when Sumw2 is set on the inputs.
void binomial_ratio_1d(const TH1D* num, const TH1D* den, TH1D* out)
{
    for (int i = 1; i <= out->GetNbinsX(); ++i) {
        const double n = num->GetBinContent(i);
        const double d = den->GetBinContent(i);
        if (d <= 0.0) { out->SetBinContent(i, 0.0); out->SetBinError(i, 0.0); continue; }
        const double p  = n / d;
        const double pc = std::max(0.0, std::min(1.0, p));
        out->SetBinContent(i, p);
        out->SetBinError  (i, std::sqrt(pc * (1.0 - pc) / d));
    }
}

void binomial_ratio_2d(const TH2D* num, const TH2D* den, TH2D* out)
{
    for (int ix = 1; ix <= out->GetNbinsX(); ++ix) {
        for (int iy = 1; iy <= out->GetNbinsY(); ++iy) {
            const double n = num->GetBinContent(ix, iy);
            const double d = den->GetBinContent(ix, iy);
            if (d <= 0.0) { out->SetBinContent(ix, iy, 0.0); out->SetBinError(ix, iy, 0.0); continue; }
            const double p  = n / d;
            const double pc = std::max(0.0, std::min(1.0, p));
            out->SetBinContent(ix, iy, p);
            out->SetBinError  (ix, iy, std::sqrt(pc * (1.0 - pc) / d));
        }
    }
}

void draw_etaphi_ratio(TFile* f, const char* plotdir)
{
    for (int s = 0; s < kNSlice; ++s) {
        TH2D* num = (TH2D*)f->Get(Form("h2_etaphi_live_%s", kSliceTag[s]));
        TH2D* den = (TH2D*)f->Get(Form("h2_etaphi_mb_%s",   kSliceTag[s]));
        if (!num || !den) continue;

        // --- (a) ratio = Live/MB ----------------------------------------
        TH2D* ratio = (TH2D*)num->Clone(Form("h2_etaphi_ratio_%s", kSliceTag[s]));
        ratio->SetDirectory(nullptr);
        binomial_ratio_2d(num, den, ratio);
        ratio->SetTitle(Form("Live/MB ratio, %s GeV", kSliceLabel[s]));
        {
            TCanvas* c = new TCanvas(Form("c_etaphi_ratio_%s", kSliceTag[s]), "", 720, 600);
            c->SetTicks(1, 1);
            c->SetLeftMargin(0.13); c->SetRightMargin(0.15);
            c->SetTopMargin(0.10);  c->SetBottomMargin(0.13);
            ratio->GetXaxis()->SetTitle("#eta^{jet}");
            ratio->GetYaxis()->SetTitle("#phi^{jet}");
            ratio->GetZaxis()->SetTitle("Live/MB");
            ratio->GetXaxis()->CenterTitle(); ratio->GetYaxis()->CenterTitle();
            ratio->GetXaxis()->SetTitleSize(0.05); ratio->GetYaxis()->SetTitleSize(0.05);
            ratio->GetXaxis()->SetLabelSize(0.04); ratio->GetYaxis()->SetLabelSize(0.04);
            ratio->SetMinimum(0.0); ratio->SetMaximum(1.0);
            ratio->Draw("COLZ");
            drawText("#bf{#it{sPHENIX}} Internal", 0.16, 0.92, kBlack, 16);
            drawText("O+O #sqrt{s_{NN}} = 200 GeV", 0.50, 0.92, kBlack, 16);
            drawText(Form("%s GeV", kSliceLabel[s]), 0.16, 0.86, kBlack, 16);
            c->SaveAs(Form("%s/c_etaphi_ratio_%s.pdf", plotdir, kSliceTag[s]));
            delete c;
        }

        // --- (b) missing = MB - Live (absolute count of jets *not* firing) -
        TH2D* missing = (TH2D*)den->Clone(Form("h2_etaphi_missing_%s", kSliceTag[s]));
        missing->SetDirectory(nullptr);
        missing->Add(num, -1.0);
        missing->SetTitle(Form("Missing (MB - Live), %s GeV", kSliceLabel[s]));
        {
            TCanvas* c = new TCanvas(Form("c_etaphi_missing_%s", kSliceTag[s]), "", 720, 600);
            c->SetTicks(1, 1);
            c->SetLeftMargin(0.13); c->SetRightMargin(0.15);
            c->SetTopMargin(0.10);  c->SetBottomMargin(0.13);
            missing->GetXaxis()->SetTitle("#eta^{jet}");
            missing->GetYaxis()->SetTitle("#phi^{jet}");
            missing->GetZaxis()->SetTitle("MB - Live (jets)");
            missing->GetXaxis()->CenterTitle(); missing->GetYaxis()->CenterTitle();
            missing->GetXaxis()->SetTitleSize(0.05); missing->GetYaxis()->SetTitleSize(0.05);
            missing->GetXaxis()->SetLabelSize(0.04); missing->GetYaxis()->SetLabelSize(0.04);
            missing->SetMinimum(0.0);
            missing->Draw("COLZ");
            drawText("#bf{#it{sPHENIX}} Internal", 0.16, 0.92, kBlack, 16);
            drawText("O+O #sqrt{s_{NN}} = 200 GeV", 0.50, 0.92, kBlack, 16);
            drawText(Form("%s GeV  (MB-Live)", kSliceLabel[s]), 0.16, 0.86, kBlack, 16);
            c->SaveAs(Form("%s/c_etaphi_missing_%s.pdf", plotdir, kSliceTag[s]));
            delete c;
        }

        // --- (c) inefficiency = 1 - ratio (eta-phi map of dropout fraction) ---
        TH2D* ineff = (TH2D*)ratio->Clone(Form("h2_etaphi_inefficiency_%s", kSliceTag[s]));
        ineff->SetDirectory(nullptr);
        for (int ix = 1; ix <= ineff->GetNbinsX(); ++ix) {
            for (int iy = 1; iy <= ineff->GetNbinsY(); ++iy) {
                const double r = ratio->GetBinContent(ix, iy);
                const double e = ratio->GetBinError(ix, iy);
                ineff->SetBinContent(ix, iy, (den->GetBinContent(ix, iy) > 0) ? (1.0 - r) : 0.0);
                ineff->SetBinError  (ix, iy, e);
            }
        }
        ineff->SetTitle(Form("1 - Live/MB, %s GeV", kSliceLabel[s]));
        {
            TCanvas* c = new TCanvas(Form("c_etaphi_inefficiency_%s", kSliceTag[s]), "", 720, 600);
            c->SetTicks(1, 1);
            c->SetLeftMargin(0.13); c->SetRightMargin(0.15);
            c->SetTopMargin(0.10);  c->SetBottomMargin(0.13);
            ineff->GetXaxis()->SetTitle("#eta^{jet}");
            ineff->GetYaxis()->SetTitle("#phi^{jet}");
            ineff->GetZaxis()->SetTitle("1 - Live/MB");
            ineff->GetXaxis()->CenterTitle(); ineff->GetYaxis()->CenterTitle();
            ineff->GetXaxis()->SetTitleSize(0.05); ineff->GetYaxis()->SetTitleSize(0.05);
            ineff->GetXaxis()->SetLabelSize(0.04); ineff->GetYaxis()->SetLabelSize(0.04);
            ineff->SetMinimum(0.0); ineff->SetMaximum(1.0);
            ineff->Draw("COLZ");
            drawText("#bf{#it{sPHENIX}} Internal", 0.16, 0.92, kBlack, 16);
            drawText("O+O #sqrt{s_{NN}} = 200 GeV", 0.50, 0.92, kBlack, 16);
            drawText(Form("%s GeV  (1-eff)", kSliceLabel[s]), 0.16, 0.86, kBlack, 16);
            c->SaveAs(Form("%s/c_etaphi_inefficiency_%s.pdf", plotdir, kSliceTag[s]));
            delete c;
        }
    }
}

// Per-slice 1D projections of the *missing* jets (MB - Live) vs eta and vs phi,
// overlaid across slices so any localized eta/phi dropout is visible.
void draw_missing_1d_overlay(TFile* f, const char* plotdir, const char* var, const char* xtitle,
                             const char* outname)
{
    TCanvas* c = new TCanvas(Form("c_missing_1d_%s", var), "", 800, 600);
    c->SetTicks(1, 1);
    c->SetLeftMargin(0.13); c->SetRightMargin(0.05);
    c->SetTopMargin(0.06);  c->SetBottomMargin(0.13);
    TLegend* leg = new TLegend(0.18, 0.66, 0.55, 0.90);
    SetLegendStyle(leg); leg->SetTextSize(0.035);

    bool drawn = false;
    for (int s = 0; s < kNSlice; ++s) {
        TH1D* num = (TH1D*)f->Get(Form("h_%s_live_%s", var, kSliceTag[s]));
        TH1D* den = (TH1D*)f->Get(Form("h_%s_mb_%s",   var, kSliceTag[s]));
        if (!num || !den) continue;
        TH1D* m = (TH1D*)den->Clone(Form("h_%s_missing_%s", var, kSliceTag[s]));
        m->SetDirectory(nullptr);
        m->Add(num, -1.0);
        // Normalize per slice so shapes are comparable.
        if (m->Integral() > 0) m->Scale(1.0 / m->Integral());
        style_hist(m, kSliceColor[s], kFullCircle, 1.0);
        m->GetXaxis()->SetTitle(xtitle);
        m->GetYaxis()->SetTitle("Missing jets (MB-Live), shape");
        m->GetXaxis()->CenterTitle(); m->GetYaxis()->CenterTitle();
        m->GetYaxis()->SetRangeUser(0.0, m->GetMaximum() * 1.6);
        m->Draw(drawn ? "E SAME" : "E");
        drawn = true;
        leg->AddEntry(m, Form("%s GeV", kSliceLabel[s]), "PE");
    }
    if (drawn) {
        leg->Draw("same");
        drawText("#bf{#it{sPHENIX}} Internal", 0.16, 0.92, kBlack, 16);
        drawText("O+O #sqrt{s_{NN}} = 200 GeV", 0.50, 0.92, kBlack, 16);
        c->SaveAs(Form("%s/%s", plotdir, outname));
    }
    delete c;
}

void draw_1d_ratio_overlay(TFile* f, const char* plotdir,
                           const char* var, const char* xtitle, const char* outname)
{
    TCanvas* c = new TCanvas(Form("c_%s_ratio_overlay", var), "", 800, 600);
    c->SetTicks(1, 1);
    c->SetLeftMargin(0.13); c->SetRightMargin(0.05);
    c->SetTopMargin(0.06);  c->SetBottomMargin(0.13);

    TLegend* leg = new TLegend(0.18, 0.18, 0.55, 0.42);
    SetLegendStyle(leg); leg->SetTextSize(0.035);

    bool drawn = false;
    for (int s = 0; s < kNSlice; ++s) {
        TH1D* num = (TH1D*)f->Get(Form("h_%s_live_%s", var, kSliceTag[s]));
        TH1D* den = (TH1D*)f->Get(Form("h_%s_mb_%s",   var, kSliceTag[s]));
        if (!num || !den) continue;
        TH1D* r = (TH1D*)num->Clone(Form("h_%s_ratio_%s", var, kSliceTag[s]));
        r->SetDirectory(nullptr);
        binomial_ratio_1d(num, den, r);
        style_hist(r, kSliceColor[s], kFullCircle, 1.0);
        r->GetXaxis()->SetTitle(xtitle);
        r->GetYaxis()->SetTitle("Live/MB");
        r->GetXaxis()->CenterTitle();
        r->GetYaxis()->CenterTitle();
        r->GetYaxis()->SetRangeUser(0.0, 1.1);
        r->Draw(drawn ? "E SAME" : "E");
        drawn = true;
        leg->AddEntry(r, Form("%s GeV", kSliceLabel[s]), "PE");
    }
    if (drawn) {
        leg->Draw("same");
        drawText("#bf{#it{sPHENIX}} Internal", 0.16, 0.92, kBlack, 16);
        drawText("O+O #sqrt{s_{NN}} = 200 GeV", 0.50, 0.92, kBlack, 16);
        c->SaveAs(Form("%s/%s", plotdir, outname));
    }
    delete c;
}

void draw_pt_diagnostics(TFile* f, const char* plotdir)
{
    auto draw_pair = [&](const char* hmb_name, const char* hlive_name,
                         const char* xtitle, const char* outname) {
        TH1D* hmb   = (TH1D*)f->Get(hmb_name);
        TH1D* hlive = (TH1D*)f->Get(hlive_name);
        if (!hmb || !hlive) return;
        TH1D* r = (TH1D*)hlive->Clone(Form("%s_ratio", hlive_name));
        r->SetDirectory(nullptr);
        binomial_ratio_1d(hlive, hmb, r);

        TCanvas* c = new TCanvas(Form("c_%s", outname), "", 700, 750);
        c->SetTicks(1, 1);
        TPad* p_top = new TPad("p_top", "", 0, 0.32, 1, 1);
        TPad* p_bot = new TPad("p_bot", "", 0, 0,    1, 0.32);
        p_top->SetBottomMargin(0.00); p_top->SetTopMargin(0.06);
        p_top->SetLeftMargin(0.13);   p_top->SetRightMargin(0.05);
        p_top->SetTicks(1, 1);
        p_bot->SetTopMargin(0.00);    p_bot->SetBottomMargin(0.30);
        p_bot->SetLeftMargin(0.13);   p_bot->SetRightMargin(0.05);
        p_bot->SetTicks(1, 1);
        p_top->Draw(); p_bot->Draw();

        p_top->cd(); p_top->SetLogy();
        style_hist(hmb,   kBlack,  kFullCircle, 1.1);
        style_hist(hlive, kRed+1,  kFullSquare, 1.0);
        hmb->GetXaxis()->SetRangeUser(0, 60);
        hmb->GetXaxis()->SetLabelSize(0);
        hmb->GetYaxis()->SetTitle("Counts");
        hmb->GetYaxis()->SetTitleSize(0.052);
        hmb->GetYaxis()->SetTitleOffset(1.15);
        hmb->GetYaxis()->SetLabelSize(0.048);
        hmb->GetYaxis()->CenterTitle();
        hmb->SetMinimum(0.5);
        hmb->SetMaximum(std::max(hmb->GetMaximum(), hlive->GetMaximum()) * 50.);
        hmb->Draw("PE");
        hlive->Draw("PE same");
        TLegend* leg = new TLegend(0.37, 0.42, 0.8, 0.58);
        SetLegendStyle(leg); leg->SetTextSize(0.035);
        leg->AddEntry(hmb,   "MBD N&S>=1 + |vz| < 150 cm",                 "PE");
        leg->AddEntry(hlive, "MBD N&S>=1 + |vz| < 150 cm + Jet12 (Live)",  "PE");
        leg->Draw("same");
        drawText("#bf{#it{sPHENIX}} Internal", 0.62, 0.88, kBlack, 18);
        drawText("O+O #sqrt{s_{NN}} = 200 GeV", 0.62, 0.825, kBlack, 16);
        drawText("anti-k_{t} R = 0.4, |#eta^{jet}| < 0.7", 0.62, 0.770, kBlack, 16);

        p_bot->cd();
        style_hist(r, kBlack, kFullCircle, 1.0);
        r->GetXaxis()->SetRangeUser(0, 60);
        r->GetXaxis()->SetTitle(xtitle);
        r->GetYaxis()->SetTitle("Jet12/MB");
        r->GetXaxis()->SetTitleSize(0.13); r->GetXaxis()->SetLabelSize(0.11);
        r->GetYaxis()->SetTitleSize(0.10); r->GetYaxis()->SetLabelSize(0.10);
        r->GetXaxis()->SetTitleOffset(0.95);
        r->GetYaxis()->SetTitleOffset(0.57);
        r->GetYaxis()->SetNdivisions(505);
        r->GetYaxis()->SetRangeUser(0.0, 1.25);
        r->GetYaxis()->CenterTitle();
        r->GetXaxis()->CenterTitle();
        r->Draw("PE");
        TLine* l1 = new TLine(0, 1, 60, 1);
        l1->SetLineStyle(2); l1->SetLineColor(kGray+2); l1->Draw("same");

        c->SaveAs(Form("%s/c_%s.pdf", plotdir, outname));
        delete c;
    };

    draw_pair("h_pt_raw_mb",                "h_pt_raw_live",
              "p_{T}^{raw} [GeV]",                          "ratio_vs_pt_raw");
    draw_pair("h_pt_calib_uncorrected_mb",  "h_pt_calib_uncorrected_live",
              "p_{T}^{calib.} (no in-situ) [GeV]",          "ratio_vs_pt_calib_noinsitu");
}

// Miss counts vs RunNumber in a fixed pT window (default 15-20 GeV).
// Every bin in the source 2D histo = exactly one run number, so this plot
// has one point per run, no rebinning. Also prints the top runs by MB count
// in the window so we can see which runs carry the bulk of the statistics.
void draw_miss_vs_run_window(TFile* f, const char* plotdir,
                             double pt_lo = 15.0, double pt_hi = 20.0,
                             int top_n = 15)
{
    TH2D* num2 = (TH2D*)f->Get("h2_run_vs_ptjes_live");
    TH2D* den2 = (TH2D*)f->Get("h2_run_vs_ptjes_mb");
    if (!num2 || !den2) return;

    // Project Y range [pt_lo, pt_hi) onto run axis. FindBin returns the
    // bin containing the coordinate; for the upper edge we go FindBin(x)-1
    // so the upper bin is exclusive.
    const int yb_lo = den2->GetYaxis()->FindBin(pt_lo);
    const int yb_hi = den2->GetYaxis()->FindBin(pt_hi) - 1;

    TH1D* h_mb   = den2->ProjectionX("h_mb_window",   yb_lo, yb_hi);
    TH1D* h_live = num2->ProjectionX("h_live_window", yb_lo, yb_hi);
    h_mb->SetDirectory(nullptr); h_live->SetDirectory(nullptr);

    TH1D* h_miss = (TH1D*)h_mb->Clone("h_miss_window");
    h_miss->SetDirectory(nullptr);
    h_miss->Add(h_live, -1.0);

    // Print top-N runs by MB count in the window.
    std::vector<std::pair<int, double>> mb_per_run;
    mb_per_run.reserve(h_mb->GetNbinsX());
    for (int bx = 1; bx <= h_mb->GetNbinsX(); ++bx) {
        const double v = h_mb->GetBinContent(bx);
        if (v <= 0) continue;
        const int run = (int)std::round(h_mb->GetXaxis()->GetBinCenter(bx));
        mb_per_run.emplace_back(run, v);
    }
    std::sort(mb_per_run.begin(), mb_per_run.end(),
              [](const auto& a, const auto& b){ return a.second > b.second; });
    std::cout << "Top " << top_n << " runs by MB count in [" << pt_lo
              << ", " << pt_hi << ") GeV:" << std::endl;
    for (int i = 0; i < (int)mb_per_run.size() && i < top_n; ++i) {
        std::cout << "  run " << mb_per_run[i].first
                  << "   MB = "    << (long long)mb_per_run[i].second
                  << ",  Live = "  << (long long)h_live->GetBinContent(h_live->GetXaxis()->FindBin(mb_per_run[i].first))
                  << ",  miss = "  << (long long)h_miss->GetBinContent(h_miss->GetXaxis()->FindBin(mb_per_run[i].first))
                  << std::endl;
    }

    // (1) Miss counts vs run (every run is its own bin).
    {
        TCanvas* c = new TCanvas(Form("c_miss_vs_run_pt%.0f_%.0f", pt_lo, pt_hi), "", 1200, 600);
        c->SetTicks(1, 1);
        c->SetLeftMargin(0.10); c->SetRightMargin(0.04);
        c->SetTopMargin(0.08);  c->SetBottomMargin(0.13);
        style_hist(h_miss, kRed+1, kFullCircle, 0.6);
        h_miss->GetXaxis()->SetTitle("RunNumber");
        h_miss->GetYaxis()->SetTitle(Form("MB - Live (jets), %.0f < p_{T}^{calib.} < %.0f GeV", pt_lo, pt_hi));
        h_miss->GetXaxis()->CenterTitle(); h_miss->GetYaxis()->CenterTitle();
        h_miss->GetXaxis()->SetTitleSize(0.045); h_miss->GetYaxis()->SetTitleSize(0.040);
        h_miss->GetXaxis()->SetLabelSize(0.040); h_miss->GetYaxis()->SetLabelSize(0.040);
        h_miss->GetXaxis()->SetRangeUser(82349.5, 82750.5);
        h_miss->Draw("E");
        drawText("#bf{#it{sPHENIX}} Internal",   0.12, 0.93, kBlack, 16);
        drawText("O+O #sqrt{s_{NN}} = 200 GeV",  0.42, 0.93, kBlack, 16);
        drawText(Form("%.0f < p_{T}^{calib.} < %.0f GeV", pt_lo, pt_hi),
                 0.65, 0.93, kBlack, 14);
        c->SaveAs(Form("%s/c_miss_vs_run_pt%.0f_%.0f.pdf", plotdir, pt_lo, pt_hi));
        delete c;
    }

    // (1b) Live/MB ratio (pass-fraction) vs RunNumber, one point per run.
    {
        TH1D* h_ratio = (TH1D*)h_mb->Clone(Form("h_ratio_window_pt%.0f_%.0f", pt_lo, pt_hi));
        h_ratio->SetDirectory(nullptr);
        binomial_ratio_1d(h_live, h_mb, h_ratio);

        TCanvas* c = new TCanvas(Form("c_ratio_vs_run_pt%.0f_%.0f", pt_lo, pt_hi), "", 1200, 600);
        c->SetTicks(1, 1);
        c->SetLeftMargin(0.10); c->SetRightMargin(0.04);
        c->SetTopMargin(0.08);  c->SetBottomMargin(0.13);
        style_hist(h_ratio, kBlack, kFullCircle, 0.6);
        h_ratio->GetXaxis()->SetTitle("RunNumber");
        h_ratio->GetYaxis()->SetTitle("Live / MB  (pass / all)");
        h_ratio->GetXaxis()->CenterTitle(); h_ratio->GetYaxis()->CenterTitle();
        h_ratio->GetXaxis()->SetTitleSize(0.045); h_ratio->GetYaxis()->SetTitleSize(0.045);
        h_ratio->GetXaxis()->SetLabelSize(0.040); h_ratio->GetYaxis()->SetLabelSize(0.040);
        h_ratio->GetXaxis()->SetRangeUser(82349.5, 82750.5);
        h_ratio->GetYaxis()->SetRangeUser(0.0, 1.25);
        h_ratio->Draw("E");
        TLine* l1 = new TLine(82349.5, 1.0, 82750.5, 1.0);
        l1->SetLineStyle(2); l1->SetLineColor(kGray + 2); l1->Draw("same");
        drawText("#bf{#it{sPHENIX}} Internal",   0.12, 0.93, kBlack, 16);
        drawText("O+O #sqrt{s_{NN}} = 200 GeV",  0.42, 0.93, kBlack, 16);
        drawText(Form("%.0f < p_{T}^{calib.} < %.0f GeV", pt_lo, pt_hi),
                 0.62, 0.93, kBlack, 14);
        c->SaveAs(Form("%s/c_ratio_vs_run_pt%.0f_%.0f.pdf", plotdir, pt_lo, pt_hi));
        delete c;
    }

    // (2) Companion: MB and Live overlaid vs run (so the user sees the
    // absolute statistics per run too).
    {
        TCanvas* c = new TCanvas(Form("c_mb_live_vs_run_pt%.0f_%.0f", pt_lo, pt_hi), "", 1200, 600);
        c->SetTicks(1, 1);
        c->SetLeftMargin(0.10); c->SetRightMargin(0.04);
        c->SetTopMargin(0.08);  c->SetBottomMargin(0.13);
        c->SetLogy();
        style_hist(h_mb,   kBlack, kFullCircle,  0.6);
        style_hist(h_live, kRed+1, kFullSquare,  0.6);
        h_mb->GetXaxis()->SetTitle("RunNumber");
        h_mb->GetYaxis()->SetTitle("Counts (per run)");
        h_mb->GetXaxis()->CenterTitle(); h_mb->GetYaxis()->CenterTitle();
        h_mb->GetXaxis()->SetTitleSize(0.045); h_mb->GetYaxis()->SetTitleSize(0.045);
        h_mb->GetXaxis()->SetLabelSize(0.040); h_mb->GetYaxis()->SetLabelSize(0.040);
        h_mb->SetMinimum(0.5);
        h_mb->SetMaximum(std::max(h_mb->GetMaximum(), h_live->GetMaximum()) * 5.);
        h_mb->Draw("E");
        h_live->Draw("E same");
        TLegend* leg = new TLegend(0.12, 0.74, 0.40, 0.88);
        SetLegendStyle(leg); leg->SetTextSize(0.035);
        leg->AddEntry(h_mb,   "MB (denom)",    "PE");
        leg->AddEntry(h_live, "Live (numer)",  "PE");
        leg->Draw("same");
        drawText("#bf{#it{sPHENIX}} Internal",  0.42, 0.93, kBlack, 16);
        drawText("O+O #sqrt{s_{NN}} = 200 GeV", 0.42, 0.88, kBlack, 14);
        drawText(Form("%.0f < p_{T}^{calib.} < %.0f GeV", pt_lo, pt_hi),
                 0.62, 0.93, kBlack, 14);
        c->SaveAs(Form("%s/c_mb_live_vs_run_pt%.0f_%.0f.pdf", plotdir, pt_lo, pt_hi));
        delete c;
    }
}

void draw_run_dependence(TFile* f, const char* plotdir)
{
    // Cut runs into N_PERIOD equal-statistics chunks (by MB integral over all
    // selected jets) and overlay the full ratio-vs-pT curve for each period.
    // Splits are guaranteed clean: histogram bins are 1 run wide and centered
    // on integer run numbers, so a period boundary always falls between two
    // runs, never inside a run.
    TH2D* num2 = (TH2D*)f->Get("h2_run_vs_ptjes_live");
    TH2D* den2 = (TH2D*)f->Get("h2_run_vs_ptjes_mb");
    if (!num2 || !den2) return;

    const int kNRunPeriod = 6;
    const int nrun_bins = den2->GetNbinsX();
    TH1D* mb_runproj = den2->ProjectionX("__mb_runproj");
    mb_runproj->SetDirectory(nullptr);
    const double total = mb_runproj->Integral();
    if (total <= 0) { delete mb_runproj; return; }

    // Find run-bin edges so each period has ~total/kNRunPeriod jets.
    std::vector<int> period_bin_lo(kNRunPeriod + 1, 1);
    {
        double running = 0.0;
        int target_idx = 1;
        for (int bx = 1; bx <= nrun_bins; ++bx) {
            running += mb_runproj->GetBinContent(bx);
            while (target_idx < kNRunPeriod &&
                   running >= (target_idx * total / kNRunPeriod)) {
                period_bin_lo[target_idx] = bx + 1;
                ++target_idx;
            }
        }
        period_bin_lo[kNRunPeriod] = nrun_bins + 1;
    }
    delete mb_runproj;

    // Run-range string per period using integer bin centers (bin low-edge
    // is x.5, the run is x+0.5 i.e. (int)GetBinCenter).
    std::vector<int>         run_lo_p(kNRunPeriod, 0), run_hi_p(kNRunPeriod, 0);
    std::vector<std::string> run_label(kNRunPeriod);
    for (int p = 0; p < kNRunPeriod; ++p) {
        const int blo = period_bin_lo[p];
        const int bhi = period_bin_lo[p + 1] - 1;
        if (bhi < blo) { run_label[p] = "(empty)"; continue; }
        run_lo_p[p] = (int)std::round(num2->GetXaxis()->GetBinCenter(blo));
        run_hi_p[p] = (int)std::round(num2->GetXaxis()->GetBinCenter(bhi));
        run_label[p] = Form("%d-%d", run_lo_p[p], run_hi_p[p]);
    }
    std::cout << "draw_run_dependence: run-period boundaries (clean on run #):\n";
    for (int p = 0; p < kNRunPeriod; ++p)
        std::cout << "  period " << (p + 1) << ": runs " << run_label[p] << std::endl;

    TCanvas* c = new TCanvas("c_run_period_ratio_vs_pt", "", 900, 700);
    c->SetTicks(1, 1);
    c->SetLeftMargin(0.12); c->SetRightMargin(0.05);
    c->SetTopMargin(0.08);  c->SetBottomMargin(0.13);

    TLegend* leg = new TLegend(0.55, 0.20, 0.92, 0.50);
    SetLegendStyle(leg); leg->SetTextSize(0.030);

    const int period_color[6] = {kBlack, kAzure+2, kGreen+2, kOrange+7, kRed+1, kViolet+1};

    bool drawn = false;
    for (int p = 0; p < kNRunPeriod; ++p) {
        const int blo = period_bin_lo[p];
        const int bhi = period_bin_lo[p + 1] - 1;
        if (bhi < blo) continue;

        TH1D* hn = num2->ProjectionY(Form("__numpy_%d", p), blo, bhi);
        TH1D* hd = den2->ProjectionY(Form("__denpy_%d", p), blo, bhi);
        hn->SetDirectory(nullptr); hd->SetDirectory(nullptr);
        if (hd->Integral() <= 0) { delete hn; delete hd; continue; }
        TH1D* r = (TH1D*)hn->Clone(Form("h_period_ratio_%d", p));
        r->SetDirectory(nullptr);
        binomial_ratio_1d(hn, hd, r);
        delete hn; delete hd;

        // Light rebin for legibility (1 GeV bins → 2 GeV).
        r->Rebin(2);
        style_hist(r, period_color[p], kFullCircle, 0.9);
        r->GetXaxis()->SetTitle("p_{T}^{calib.} [GeV]");
        r->GetYaxis()->SetTitle("Live/MB");
        r->GetXaxis()->CenterTitle(); r->GetYaxis()->CenterTitle();
        r->GetXaxis()->SetTitleSize(0.05); r->GetYaxis()->SetTitleSize(0.05);
        r->GetXaxis()->SetLabelSize(0.04); r->GetYaxis()->SetLabelSize(0.04);
        r->GetXaxis()->SetRangeUser(0, 60);
        r->GetYaxis()->SetRangeUser(0.0, 1.15);
        r->Draw(drawn ? "E SAME" : "E");
        drawn = true;
        leg->AddEntry(r, Form("Runs %s", run_label[p].c_str()), "PE");
    }
    if (drawn) {
        TLine* l1 = new TLine(0, 1, 60, 1);
        l1->SetLineStyle(2); l1->SetLineColor(kGray + 2); l1->Draw("same");
        leg->Draw("same");
        drawText("#bf{#it{sPHENIX}} Internal", 0.14, 0.92, kBlack, 16);
        drawText("O+O #sqrt{s_{NN}} = 200 GeV",  0.45, 0.92, kBlack, 16);
        drawText("Equal-statistics run periods", 0.14, 0.86, kBlack, 14);
        c->SaveAs(Form("%s/c_run_period_ratio_vs_pt.pdf", plotdir));
    }
    delete c;

    // Companion: integrated ratio per period in each pT slice (scalar per
    // period × slice). One canvas, x-axis = period index, lines = slices.
    TCanvas* c2 = new TCanvas("c_run_period_ratio_per_slice", "", 900, 600);
    c2->SetTicks(1, 1);
    c2->SetLeftMargin(0.12); c2->SetRightMargin(0.05);
    c2->SetTopMargin(0.08);  c2->SetBottomMargin(0.18);

    TLegend* leg2 = new TLegend(0.14, 0.22, 0.55, 0.50);
    SetLegendStyle(leg2); leg2->SetTextSize(0.030);

    bool drawn2 = false;
    for (int s = 0; s < kNSlice; ++s) {
        TH1D* num_s = (TH1D*)f->Get(Form("h_run_live_%s", kSliceTag[s]));
        TH1D* den_s = (TH1D*)f->Get(Form("h_run_mb_%s",   kSliceTag[s]));
        if (!num_s || !den_s) continue;
        TH1D* hr = new TH1D(Form("h_period_ratio_slice%d", s), ";run period;Live/MB",
                            kNRunPeriod, 0.5, kNRunPeriod + 0.5);
        hr->SetDirectory(nullptr); hr->Sumw2();
        for (int p = 0; p < kNRunPeriod; ++p) {
            const int blo = period_bin_lo[p];
            const int bhi = period_bin_lo[p + 1] - 1;
            if (bhi < blo) continue;
            double n_err = 0., d_err = 0.;
            const double n = num_s->IntegralAndError(blo, bhi, n_err);
            const double d = den_s->IntegralAndError(blo, bhi, d_err);
            if (d <= 0) continue;
            const double r = n / d;
            // Binomial-ish error: sqrt(r*(1-r)/d)
            const double e = std::sqrt(std::max(0.0, r * (1.0 - r) / d));
            hr->SetBinContent(p + 1, r);
            hr->SetBinError  (p + 1, e);
        }
        // Label x-axis bins with the run range of each period.
        for (int p = 0; p < kNRunPeriod; ++p) {
            hr->GetXaxis()->SetBinLabel(p + 1, run_label[p].c_str());
        }
        style_hist(hr, kSliceColor[s], kFullCircle, 1.2);
        hr->GetXaxis()->SetTitle("run period (equal stats)");
        hr->GetYaxis()->SetTitle("Live/MB");
        hr->GetXaxis()->CenterTitle(); hr->GetYaxis()->CenterTitle();
        hr->GetXaxis()->SetTitleSize(0.05); hr->GetYaxis()->SetTitleSize(0.05);
        hr->GetXaxis()->SetLabelSize(0.04); hr->GetYaxis()->SetLabelSize(0.04);
        hr->GetXaxis()->LabelsOption("v");
        hr->GetXaxis()->SetTitleOffset(2.2);
        hr->GetYaxis()->SetRangeUser(0.0, 1.10);
        hr->Draw(drawn2 ? "E SAME" : "E");
        drawn2 = true;
        leg2->AddEntry(hr, Form("%s GeV", kSliceLabel[s]), "PE");
    }
    if (drawn2) {
        leg2->Draw("same");
        drawText("#bf{#it{sPHENIX}} Internal", 0.14, 0.92, kBlack, 16);
        drawText("O+O #sqrt{s_{NN}} = 200 GeV",  0.45, 0.92, kBlack, 16);
        c2->SaveAs(Form("%s/c_run_period_ratio_per_slice.pdf", plotdir));
    }
    delete c2;
}

// (MB, Live) trio for the focal Jet-energy 16-19 GeV window vs an arbitrary
// axis (run / eta / phi). Produces three canvases:
//   c_miss_vs_<var>_e16_19    : MB - Live counts
//   c_ratio_vs_<var>_e16_19   : Live/MB pass fraction with binomial errors
//   c_mb_live_vs_<var>_e16_19 : MB and Live overlaid (log y)
void draw_e16_19_axis(TFile* f, const char* plotdir,
                      const char* var_tag, const char* xtitle,
                      double xrange_lo, double xrange_hi,
                      bool overlay_logy)
{
    TH1D* h_mb   = (TH1D*)f->Get(Form("h_%s_mb_e16_19",   var_tag));
    TH1D* h_live = (TH1D*)f->Get(Form("h_%s_live_e16_19", var_tag));
    if (!h_mb || !h_live) { std::cerr << "missing h_" << var_tag << "_{mb,live}_e16_19\n"; return; }
    h_mb->SetDirectory(nullptr); h_live->SetDirectory(nullptr);

    const std::string elabel = "16 < Jet energy < 19 GeV";

    // (1) miss = MB - Live
    {
        TH1D* h_miss = (TH1D*)h_mb->Clone(Form("h_miss_%s_e16_19", var_tag));
        h_miss->SetDirectory(nullptr);
        h_miss->Add(h_live, -1.0);

        TCanvas* c = new TCanvas(Form("c_miss_vs_%s_e16_19", var_tag), "", 1200, 600);
        c->SetTicks(1, 1);
        c->SetLeftMargin(0.10); c->SetRightMargin(0.04);
        c->SetTopMargin(0.08);  c->SetBottomMargin(0.13);
        style_hist(h_miss, kRed+1, kFullCircle, 0.8);
        h_miss->GetXaxis()->SetTitle(xtitle);
        h_miss->GetYaxis()->SetTitle("MB - Live (jets)");
        h_miss->GetXaxis()->CenterTitle(); h_miss->GetYaxis()->CenterTitle();
        h_miss->GetXaxis()->SetTitleSize(0.045); h_miss->GetYaxis()->SetTitleSize(0.045);
        h_miss->GetXaxis()->SetLabelSize(0.040); h_miss->GetYaxis()->SetLabelSize(0.040);
        h_miss->GetXaxis()->SetRangeUser(xrange_lo, xrange_hi);
        h_miss->Draw("E");
        drawText("#bf{#it{sPHENIX}} Internal",   0.12, 0.93, kBlack, 16);
        drawText("O+O #sqrt{s_{NN}} = 200 GeV",  0.42, 0.93, kBlack, 16);
        drawText(elabel.c_str(),                 0.65, 0.93, kBlack, 14);
        c->SaveAs(Form("%s/c_miss_vs_%s_e16_19.pdf", plotdir, var_tag));
        delete c;
    }

    // (2) ratio = Live/MB
    {
        TH1D* h_ratio = (TH1D*)h_mb->Clone(Form("h_ratio_%s_e16_19", var_tag));
        h_ratio->SetDirectory(nullptr);
        binomial_ratio_1d(h_live, h_mb, h_ratio);

        TCanvas* c = new TCanvas(Form("c_ratio_vs_%s_e16_19", var_tag), "", 1200, 600);
        c->SetTicks(1, 1);
        c->SetLeftMargin(0.10); c->SetRightMargin(0.04);
        c->SetTopMargin(0.08);  c->SetBottomMargin(0.13);
        style_hist(h_ratio, kBlack, kFullCircle, 0.8);
        h_ratio->GetXaxis()->SetTitle(xtitle);
        h_ratio->GetYaxis()->SetTitle("Live / MB  (pass / all)");
        h_ratio->GetXaxis()->CenterTitle(); h_ratio->GetYaxis()->CenterTitle();
        h_ratio->GetXaxis()->SetTitleSize(0.045); h_ratio->GetYaxis()->SetTitleSize(0.045);
        h_ratio->GetXaxis()->SetLabelSize(0.040); h_ratio->GetYaxis()->SetLabelSize(0.040);
        h_ratio->GetXaxis()->SetRangeUser(xrange_lo, xrange_hi);
        h_ratio->GetYaxis()->SetRangeUser(0.0, 1.25);
        h_ratio->Draw("E");
        TLine* l1 = new TLine(xrange_lo, 1.0, xrange_hi, 1.0);
        l1->SetLineStyle(2); l1->SetLineColor(kGray + 2); l1->Draw("same");
        drawText("#bf{#it{sPHENIX}} Internal",   0.12, 0.93, kBlack, 16);
        drawText("O+O #sqrt{s_{NN}} = 200 GeV",  0.42, 0.93, kBlack, 16);
        drawText(elabel.c_str(),                 0.62, 0.93, kBlack, 14);
        c->SaveAs(Form("%s/c_ratio_vs_%s_e16_19.pdf", plotdir, var_tag));
        delete c;
    }

    // (3) MB and Live overlaid
    {
        TCanvas* c = new TCanvas(Form("c_mb_live_vs_%s_e16_19", var_tag), "", 1200, 600);
        c->SetTicks(1, 1);
        c->SetLeftMargin(0.10); c->SetRightMargin(0.04);
        c->SetTopMargin(0.08);  c->SetBottomMargin(0.13);
        if (overlay_logy) c->SetLogy();
        style_hist(h_mb,   kBlack, kFullCircle, 0.8);
        style_hist(h_live, kRed+1, kFullSquare, 0.8);
        h_mb->GetXaxis()->SetTitle(xtitle);
        h_mb->GetYaxis()->SetTitle("Counts");
        h_mb->GetXaxis()->CenterTitle(); h_mb->GetYaxis()->CenterTitle();
        h_mb->GetXaxis()->SetTitleSize(0.045); h_mb->GetYaxis()->SetTitleSize(0.045);
        h_mb->GetXaxis()->SetLabelSize(0.040); h_mb->GetYaxis()->SetLabelSize(0.040);
        h_mb->GetXaxis()->SetRangeUser(xrange_lo, xrange_hi);
        if (overlay_logy) h_mb->SetMinimum(0.5);
        else              h_mb->SetMinimum(0.0);
        h_mb->SetMaximum(std::max(h_mb->GetMaximum(), h_live->GetMaximum()) *
                         (overlay_logy ? 5.0 : 1.4));
        h_mb->Draw("E");
        h_live->Draw("E same");
        TLegend* leg = new TLegend(0.12, 0.74, 0.40, 0.88);
        SetLegendStyle(leg); leg->SetTextSize(0.035);
        leg->AddEntry(h_mb,   "MB (denom)",    "PE");
        leg->AddEntry(h_live, "Live (numer)",  "PE");
        leg->Draw("same");
        drawText("#bf{#it{sPHENIX}} Internal",   0.42, 0.93, kBlack, 16);
        drawText("O+O #sqrt{s_{NN}} = 200 GeV",  0.42, 0.88, kBlack, 14);
        drawText(elabel.c_str(),                 0.62, 0.93, kBlack, 14);
        c->SaveAs(Form("%s/c_mb_live_vs_%s_e16_19.pdf", plotdir, var_tag));
        delete c;
    }
}

void draw_ptraw_vs_ptjes(TFile* f, const char* plotdir)
{
    TH2D* h = (TH2D*)f->Get("h2_ptraw_vs_ptjes_mb");
    if (!h) return;
    TCanvas* c = new TCanvas("c_ptraw_vs_ptjes", "", 720, 600);
    c->SetTicks(1, 1); c->SetLogz();
    c->SetLeftMargin(0.13); c->SetRightMargin(0.15);
    h->GetXaxis()->SetTitle("p_{T}^{calib.} (no in-situ) [GeV]");
    h->GetYaxis()->SetTitle("p_{T}^{calib.} [GeV]");
    h->GetXaxis()->CenterTitle(); h->GetYaxis()->CenterTitle();
    h->Draw("COLZ");
    TLine* lid = new TLine(0, 0, 60, 60);
    lid->SetLineStyle(2); lid->SetLineColor(kGray+2); lid->Draw("same");
    c->SaveAs(Form("%s/c_ptcalib_vs_ptjes_mb.pdf", plotdir));
    delete c;
}

}  // namespace

void draw_investigate_dip(const char* infile = "investigate_dip_part1.root",
                          const char* plotdir = "plots_investigate_dip")
{
    gStyle->SetOptStat(0);
    gStyle->SetPalette(kBird);
    gSystem->mkdir(plotdir, true);

    TFile* f = TFile::Open(infile, "READ");
    if (!f || f->IsZombie()) {
        std::cerr << "Error opening: " << infile << std::endl;
        return;
    }

    draw_etaphi_ratio(f, plotdir);
    draw_missing_1d_overlay(f, plotdir, "eta", "#eta^{jet}", "c_missing_eta_overlay.pdf");
    draw_missing_1d_overlay(f, plotdir, "phi", "#phi^{jet}", "c_missing_phi_overlay.pdf");
    draw_1d_ratio_overlay(f, plotdir, "eta",    "#eta^{jet}", "c_eta_ratio_overlay.pdf");
    draw_1d_ratio_overlay(f, plotdir, "phi",    "#phi^{jet}", "c_phi_ratio_overlay.pdf");
    draw_1d_ratio_overlay(f, plotdir, "emfrac", "f_{EM}",     "c_emfrac_ratio_overlay.pdf");
    draw_1d_ratio_overlay(f, plotdir, "tcorr",  "t_{corr} [ns]", "c_tcorr_ratio_overlay.pdf");
    draw_pt_diagnostics(f, plotdir);
    draw_ptraw_vs_ptjes(f, plotdir);
    draw_run_dependence(f, plotdir);

    // Focal Jet-energy 16-19 GeV window: miss / ratio / MB&Live vs run, eta, phi.
    draw_e16_19_axis(f, plotdir, "run", "RunNumber",     82349.5,         82750.5,        true);
    draw_e16_19_axis(f, plotdir, "eta", "#eta^{jet}",    -0.7,            0.7,            false);
    draw_e16_19_axis(f, plotdir, "phi", "#phi^{jet}",    -TMath::Pi(),    TMath::Pi(),    false);

    // 2D eta-phi maps in the 16-19 GeV window: missing (MB-Live), ratio,
    // inefficiency.
    {
        TH2D* num = (TH2D*)f->Get("h2_etaphi_live_e16_19");
        TH2D* den = (TH2D*)f->Get("h2_etaphi_mb_e16_19");
        if (num && den) {
            const std::string elabel = "16 < Jet energy < 19 GeV";

            // Missing = MB - Live
            TH2D* miss = (TH2D*)den->Clone("h2_etaphi_missing_e16_19");
            miss->SetDirectory(nullptr);
            miss->Add(num, -1.0);
            {
                TCanvas* c = new TCanvas("c_etaphi_missing_e16_19", "", 720, 600);
                c->SetTicks(1, 1);
                c->SetLeftMargin(0.13); c->SetRightMargin(0.15);
                c->SetTopMargin(0.10);  c->SetBottomMargin(0.13);
                miss->GetXaxis()->SetTitle("#eta^{jet}");
                miss->GetYaxis()->SetTitle("#phi^{jet}");
                miss->GetZaxis()->SetTitle("MB - Live (jets)");
                miss->GetXaxis()->CenterTitle(); miss->GetYaxis()->CenterTitle();
                miss->GetXaxis()->SetTitleSize(0.05); miss->GetYaxis()->SetTitleSize(0.05);
                miss->GetXaxis()->SetLabelSize(0.04); miss->GetYaxis()->SetLabelSize(0.04);
                miss->SetMinimum(0.0);
                miss->Draw("COLZ");
                drawText("#bf{#it{sPHENIX}} Internal", 0.16, 0.92, kBlack, 16);
                drawText("O+O #sqrt{s_{NN}} = 200 GeV", 0.50, 0.92, kBlack, 16);
                drawText(elabel.c_str(), 0.16, 0.86, kBlack, 14);
                c->SaveAs(Form("%s/c_etaphi_missing_e16_19.pdf", plotdir));
                delete c;
            }

            // Ratio = Live / MB
            TH2D* ratio = (TH2D*)num->Clone("h2_etaphi_ratio_e16_19");
            ratio->SetDirectory(nullptr);
            binomial_ratio_2d(num, den, ratio);
            {
                TCanvas* c = new TCanvas("c_etaphi_ratio_e16_19", "", 720, 600);
                c->SetTicks(1, 1);
                c->SetLeftMargin(0.13); c->SetRightMargin(0.15);
                c->SetTopMargin(0.10);  c->SetBottomMargin(0.13);
                ratio->GetXaxis()->SetTitle("#eta^{jet}");
                ratio->GetYaxis()->SetTitle("#phi^{jet}");
                ratio->GetZaxis()->SetTitle("Live/MB");
                ratio->GetXaxis()->CenterTitle(); ratio->GetYaxis()->CenterTitle();
                ratio->GetXaxis()->SetTitleSize(0.05); ratio->GetYaxis()->SetTitleSize(0.05);
                ratio->GetXaxis()->SetLabelSize(0.04); ratio->GetYaxis()->SetLabelSize(0.04);
                ratio->SetMinimum(0.0); ratio->SetMaximum(1.0);
                ratio->Draw("COLZ");
                drawText("#bf{#it{sPHENIX}} Internal", 0.16, 0.92, kBlack, 16);
                drawText("O+O #sqrt{s_{NN}} = 200 GeV", 0.50, 0.92, kBlack, 16);
                drawText(elabel.c_str(), 0.16, 0.86, kBlack, 14);
                c->SaveAs(Form("%s/c_etaphi_ratio_e16_19.pdf", plotdir));
                delete c;
            }

            // Inefficiency = 1 - ratio (only where MB > 0)
            TH2D* ineff = (TH2D*)ratio->Clone("h2_etaphi_inefficiency_e16_19");
            ineff->SetDirectory(nullptr);
            for (int ix = 1; ix <= ineff->GetNbinsX(); ++ix) {
                for (int iy = 1; iy <= ineff->GetNbinsY(); ++iy) {
                    const double r = ratio->GetBinContent(ix, iy);
                    const double e = ratio->GetBinError(ix, iy);
                    ineff->SetBinContent(ix, iy, (den->GetBinContent(ix, iy) > 0) ? (1.0 - r) : 0.0);
                    ineff->SetBinError  (ix, iy, e);
                }
            }
            {
                TCanvas* c = new TCanvas("c_etaphi_inefficiency_e16_19", "", 720, 600);
                c->SetTicks(1, 1);
                c->SetLeftMargin(0.13); c->SetRightMargin(0.15);
                c->SetTopMargin(0.10);  c->SetBottomMargin(0.13);
                ineff->GetXaxis()->SetTitle("#eta^{jet}");
                ineff->GetYaxis()->SetTitle("#phi^{jet}");
                ineff->GetZaxis()->SetTitle("1 - Live/MB");
                ineff->GetXaxis()->CenterTitle(); ineff->GetYaxis()->CenterTitle();
                ineff->GetXaxis()->SetTitleSize(0.05); ineff->GetYaxis()->SetTitleSize(0.05);
                ineff->GetXaxis()->SetLabelSize(0.04); ineff->GetYaxis()->SetLabelSize(0.04);
                ineff->SetMinimum(0.0); ineff->SetMaximum(1.0);
                ineff->Draw("COLZ");
                drawText("#bf{#it{sPHENIX}} Internal", 0.16, 0.92, kBlack, 16);
                drawText("O+O #sqrt{s_{NN}} = 200 GeV", 0.50, 0.92, kBlack, 16);
                drawText(elabel.c_str(), 0.16, 0.86, kBlack, 14);
                c->SaveAs(Form("%s/c_etaphi_inefficiency_e16_19.pdf", plotdir));
                delete c;
            }
        } else {
            std::cerr << "Missing h2_etaphi_{mb,live}_e16_19" << std::endl;
        }
    }

    f->Close();
    std::cout << "investigate_dip plots -> " << plotdir << std::endl;
}
