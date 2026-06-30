#include <iostream>
#include <string>
#include "TFile.h"
#include "TH1D.h"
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

static void style_hist(TH1D* h, int col, int marker, float msize = 1.1)
{
    h->SetMarkerColor(col);
    h->SetLineColor(col);
    h->SetMarkerStyle(marker);
    h->SetMarkerSize(msize);
    h->SetLineWidth(2);
}

// Binomial ratio: r = num/den with sigma_r = sqrt(p(1-p)/N_den). Numerator
// is a subset of denominator at the per-bin level (live18 implies the jet
// also fills MB), so this is the correct error and avoids TH1::Divide("B")
// edge cases when Sumw2 was enabled on the inputs.
static void binomial_ratio_1d(const TH1D* num, const TH1D* den, TH1D* out)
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

static void draw_one(TH1D* h_mb, TH1D* h_live, const char* xtitle,
                     const char* canvas_name, const char* outpdf,
                     const std::string& dijet_label,
                     const char* bit_label = "Jet12",
                     const char* timing_label_override = "")
{
    TH1D* h_ratio = (TH1D*)h_live->Clone(Form("%s_ratio", h_live->GetName()));
    h_ratio->SetDirectory(nullptr);
    binomial_ratio_1d(h_live, h_mb, h_ratio);

    style_hist(h_mb,    kBlack,  kFullCircle,  1.1);
    style_hist(h_live,  kRed+1,  kFullSquare,  1.0);
    style_hist(h_ratio, kBlack,  kFullCircle,  1.1);

    TCanvas* c = new TCanvas(canvas_name, "", 700, 750);
    c->SetTicks(1, 1);
    TPad* p_top = new TPad(Form("%s_top", canvas_name), "", 0, 0.32, 1, 1);
    TPad* p_bot = new TPad(Form("%s_bot", canvas_name), "", 0, 0,    1, 0.32);
    p_top->SetBottomMargin(0.00); p_top->SetTopMargin(0.06);
    p_top->SetLeftMargin(0.13);   p_top->SetRightMargin(0.05);
    p_top->SetTicks(1, 1);
    p_bot->SetTopMargin(0.00);    p_bot->SetBottomMargin(0.30);
    p_bot->SetLeftMargin(0.13);   p_bot->SetRightMargin(0.05);
    p_bot->SetTicks(1, 1);
    p_top->Draw(); p_bot->Draw();

    const double xplot_min = 0., xplot_max = 60.;

    p_top->cd();
    p_top->SetLogy();

    const double ymax = std::max(h_mb->GetMaximum(), h_live->GetMaximum()) * 50.;
    const double ymin = 0.5;
    h_mb->GetXaxis()->SetRangeUser(xplot_min, xplot_max);
    h_mb->GetXaxis()->SetLabelSize(0);
    h_mb->GetYaxis()->SetTitle("Counts");
    h_mb->GetYaxis()->SetTitleSize(0.052);
    h_mb->GetYaxis()->SetTitleOffset(1.15);
    h_mb->GetYaxis()->SetLabelSize(0.048);
    h_mb->GetYaxis()->CenterTitle();
    h_mb->GetYaxis()->SetRangeUser(ymin, ymax);
    h_mb->Draw("PE");
    h_live->Draw("PE same");

    TLegend* leg = new TLegend(0.37, 0.42, 0.8, 0.58);
    SetLegendStyle(leg);
    leg->SetTextSize(0.035);
    leg->AddEntry(h_mb,   "MBD N&S>=1 + |vz| < 150 cm",                                  "PE");
    leg->AddEntry(h_live, Form("MBD N&S>=1 + |vz| < 150 cm + %s (Live)", bit_label),     "PE");
    leg->Draw("same");

    const double tx = 0.62, ty0 = 0.88, tdy = 0.055;
    drawText("#bf{#it{sPHENIX}} Internal",                 tx, ty0,          kBlack, 18);
    drawText("O+O #sqrt{s_{NN}} = 200 GeV",                tx, ty0 - 1*tdy,  kBlack, 16);
    drawText("anti-k_{t} R = 0.4, |#eta^{jet}| < 0.7",     tx, ty0 - 2*tdy,  kBlack, 16);
    drawText(Form("|v_{z}| < %.f cm", vzcut),              tx, ty0 - 3*tdy,  kBlack, 16);
    const std::string timing_label = (timing_label_override && timing_label_override[0])
                                         ? std::string(timing_label_override)
                                         : CorrTimingCutLabel();
    drawText(timing_label.c_str(),                         tx, ty0 - 4*tdy,  kBlack, 16);
    if (!dijet_label.empty())
        drawText(dijet_label.c_str(),                      tx, ty0 - 5*tdy,  kBlack, 16);

    p_bot->cd();
    h_ratio->GetXaxis()->SetRangeUser(xplot_min, xplot_max);
    h_ratio->GetXaxis()->SetTitle(xtitle);
    h_ratio->GetYaxis()->SetTitle(Form("%s/MB", bit_label));
    h_ratio->GetXaxis()->SetTitleSize(0.13); h_ratio->GetXaxis()->SetLabelSize(0.11);
    h_ratio->GetYaxis()->SetTitleSize(0.10); h_ratio->GetYaxis()->SetLabelSize(0.10);
    h_ratio->GetXaxis()->SetTitleOffset(0.95);
    h_ratio->GetYaxis()->SetTitleOffset(0.57);
    h_ratio->GetYaxis()->SetNdivisions(505);
    h_ratio->GetYaxis()->SetRangeUser(0.0, 1.25);
    h_ratio->GetYaxis()->CenterTitle();
    h_ratio->GetXaxis()->CenterTitle();
    h_ratio->Draw("PE");

    TLine* l1 = new TLine(xplot_min, 1, xplot_max, 1);
    l1->SetLineStyle(2);
    l1->SetLineColor(kGray + 2);
    l1->Draw("same");

    c->SaveAs(outpdf);
    std::cout << "Saved -> " << outpdf << std::endl;
    delete c;
}

void draw_trigger_eff_ratio(const char* infile = "trigger_eff_hists_part1.root",
                            const char* plotdir = "plots_trigger_eff",
                            const char* dijet1_label_override = "",
                            const char* timing_label_override = "")
{
    gStyle->SetOptStat(0);
    gSystem->mkdir(plotdir, true);

    TFile* f = TFile::Open(infile, "READ");
    if(!f || f->IsZombie()){
        std::cerr << "Error opening: " << infile << std::endl;
        return;
    }

    const char* const dijet_tag[2]   = {"dijet0", "dijet1"};
    const std::string dijet_label[2] = {"",
        (dijet1_label_override && dijet1_label_override[0]) ? std::string(dijet1_label_override)
                                                            : std::string("Dijet cut")};

    // (variant_tag, name_suffix, extra_label)
    struct Variant { const char* tag; const char* suffix; const char* label; };
    const Variant variants[2] = {
        {"leadingjet",      "_lead",    "leading jet"},
        {"leadingjet_eta06","_lead06",  "leading jet, |#eta|<0.6"},
    };

    // Run-exclusion variants. nominal = drops only the 5 always-bad runs;
    // _excldip additionally drops the two dip-spike runs (82700, 82702).
    struct ExclVariant { const char* tag; const char* hsuffix; const char* label; };
    const ExclVariant excls[2] = {
        {"",        "",         ""},
        {"excldip", "_excldip", "excl. runs 82700, 82702"},
    };

    struct Bit { const char* tag; const char* label; };
    const Bit bits[3] = {
        {"livebit16", "Jet bit 16"},
        {"livebit17", "Jet bit 17"},
        {"livebit18", "Jet12"},
    };

    for (int d = 0; d < 2; ++d) {
        const char* dt = dijet_tag[d];
        for (const Variant& v : variants) {
            for (const ExclVariant& ex : excls) {
                TH1D* h_pt_mb = (TH1D*)f->Get(Form("h_sub_jet_pt_calib_mb%s_%s%s", v.suffix, dt, ex.hsuffix));
                TH1D* h_e_mb  = (TH1D*)f->Get(Form("h_sub_jet_e_mb%s_%s%s",        v.suffix, dt, ex.hsuffix));
                if (!h_pt_mb || !h_e_mb) {
                    std::cerr << "Missing MB histograms (" << dt << ", " << v.tag << ", " << ex.tag << ") in " << infile << std::endl;
                    continue;
                }
                h_pt_mb->SetDirectory(nullptr);
                h_e_mb ->SetDirectory(nullptr);

                std::string label_base = dijet_label[d];
                if (!label_base.empty() && v.label[0]) label_base += ", ";
                label_base += v.label;
                if (ex.label[0]) { label_base += ", "; label_base += ex.label; }

                const std::string outtag = ex.tag[0] ? Form("%s_%s_%s", v.tag, dt, ex.tag)
                                                     : Form("%s_%s",     v.tag, dt);

                for (const Bit& bit : bits) {
                    TH1D* h_pt_live = (TH1D*)f->Get(Form("h_sub_jet_pt_calib_%s%s_%s%s", bit.tag, v.suffix, dt, ex.hsuffix));
                    TH1D* h_e_live  = (TH1D*)f->Get(Form("h_sub_jet_e_%s%s_%s%s",        bit.tag, v.suffix, dt, ex.hsuffix));
                    if (!h_pt_live || !h_e_live) continue;
                    h_pt_live->SetDirectory(nullptr);
                    h_e_live ->SetDirectory(nullptr);

                    draw_one(h_pt_mb, h_pt_live, "p_{T}^{calib.} [GeV]",
                             Form("c_trigger_eff_vs_pt_%s_%s", outtag.c_str(), bit.tag),
                             Form("%s/c_trigger_eff_vs_pt_%s_%s.pdf", plotdir, outtag.c_str(), bit.tag),
                             label_base, bit.label, timing_label_override);

                    draw_one(h_e_mb, h_e_live, "Jet energy [GeV]",
                             Form("c_trigger_eff_vs_e_%s_%s", outtag.c_str(), bit.tag),
                             Form("%s/c_trigger_eff_vs_e_%s_%s.pdf", plotdir, outtag.c_str(), bit.tag),
                             label_base, bit.label, timing_label_override);
                }
            }
        }
    }

    f->Close();
}
