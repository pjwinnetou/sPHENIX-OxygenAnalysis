// Draw plots that use the truth-based Gaussian smearing produced by
// apply_truth_smearing.cc.
//
//   Plot #1: MC reco (best-scaled) vs smeared (best-scaled)        — closure
//   Plot #2: data MB vs smeared (best-scaled + r_best_calo weighted) — DvM
//
// Run from TruthETWeight/:
//   root -l -b -q draw_truth_smearing.cc

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TPad.h"
#include "TStyle.h"
#include "TSystem.h"
#include <iostream>

#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "../Headers/basicplotutils.h"

namespace {
void style_main(TH1D *h, int color, int marker)
{
    h->SetMarkerStyle(marker);
    h->SetMarkerColor(color);
    h->SetLineColor(color);
    h->SetLineWidth(2);
    h->SetTitle("");
}

void draw_ratio_overlay(TH1D *h1, TH1D *h2,
                        const char *l1, const char *l2,
                        const char *xtitle, const char *ytitle_main,
                        const char *ytitle_ratio,
                        const char *out_pdf,
                        bool normalize_to_unity,
                        double xmin = -1., double xmax = -1.)
{
    TH1D *h1c = static_cast<TH1D *>(h1->Clone(Form("%s_clone_a", h1->GetName())));
    TH1D *h2c = static_cast<TH1D *>(h2->Clone(Form("%s_clone_b", h2->GetName())));
    h1c->SetDirectory(nullptr);
    h2c->SetDirectory(nullptr);

    if (normalize_to_unity) {
        if (h1c->Integral() > 0) h1c->Scale(1. / h1c->Integral());
        if (h2c->Integral() > 0) h2c->Scale(1. / h2c->Integral());
    }

    TH1D *r = static_cast<TH1D *>(h1c->Clone(Form("%s_ratio_ab", h1->GetName())));
    r->SetDirectory(nullptr);
    r->Divide(h2c);

    style_main(h1c, kBlack,   kFullCircle);
    style_main(h2c, kRed + 1, kOpenSquare);
    style_main(r,   kBlack,   kFullCircle);

    TCanvas *c = new TCanvas(Form("c_%s_%s", h1->GetName(), h2->GetName()), "", 600, 700);
    TPad *p1 = new TPad("p1", "", 0., 0.30, 1., 1.);
    TPad *p2 = new TPad("p2", "", 0., 0.,   1., 0.30);
    p1->SetBottomMargin(0.02); p1->SetTopMargin(0.06);
    p1->SetLeftMargin(0.13);   p1->SetRightMargin(0.05);
    p2->SetTopMargin(0.02);    p2->SetBottomMargin(0.30);
    p2->SetLeftMargin(0.13);   p2->SetRightMargin(0.05);
    p1->SetLogy(); p1->SetTicks(1, 1); p2->SetTicks(1, 1);
    p1->Draw(); p2->Draw();

    if (xmax > xmin) {
        h1c->GetXaxis()->SetRangeUser(xmin, xmax);
        h2c->GetXaxis()->SetRangeUser(xmin, xmax);
        r->GetXaxis()->SetRangeUser(xmin, xmax);
    }

    p1->cd();
    h1c->GetXaxis()->SetLabelSize(0);
    h1c->GetYaxis()->SetTitle(ytitle_main);
    h1c->GetYaxis()->CenterTitle();
    const double ymax = std::max(h1c->GetMaximum(), h2c->GetMaximum());
    const double ymin = std::min(h1c->GetMinimum(1e-9), h2c->GetMinimum(1e-9));
    h1c->GetYaxis()->SetRangeUser(ymin * 1e-2, ymax * 1e+02);
    h1c->Draw("Hist E");
    h2c->Draw("Hist E same");

    TLegend *leg = new TLegend(0.25, 0.45, 0.42, 0.58);
    leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.034);
    leg->AddEntry(h1c, l1, "pl");
    leg->AddEntry(h2c, l2, "pl");
    leg->Draw();

    drawText("#bf{#it{sPHENIX}} Internal", 0.55, 0.87, 1, 21);
    drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", 0.55, 0.80, 1, 21);
    drawText("MB events", 0.55, 0.73, 1, 16);
    drawText("|v_{z}| < 60 cm", 0.55, 0.66, 1, 16);
    drawText("MBD N_{Hit}^{N&S}>=1, charge sum < 200", 0.55, 0.59, 1, 16);


    p2->cd();
    r->GetXaxis()->SetTitle(xtitle);
    r->GetYaxis()->SetTitle(ytitle_ratio);
    r->GetXaxis()->CenterTitle(); r->GetYaxis()->CenterTitle();
    r->GetYaxis()->SetRangeUser(0., 2.);
    r->GetXaxis()->SetTitleSize(0.11); r->GetXaxis()->SetLabelSize(0.09);
    r->GetYaxis()->SetTitleSize(0.10); r->GetYaxis()->SetLabelSize(0.09);
    r->GetYaxis()->SetTitleOffset(0.55); r->GetYaxis()->SetNdivisions(504);
    r->Draw("Hist E");
    const double line_lo = (xmax > xmin) ? xmin : r->GetXaxis()->GetXmin();
    const double line_hi = (xmax > xmin) ? xmax : r->GetXaxis()->GetXmax();
    TLine *line = new TLine(line_lo, 1., line_hi, 1.);
    line->SetLineStyle(2); line->SetLineColor(kGray + 1); line->Draw();

    c->SaveAs(out_pdf);
    std::cout << "Saved " << out_pdf << std::endl;
    delete c;
}
}  // namespace

void draw_truth_smearing()
{
    gStyle->SetOptStat(0);

    const char *plot_dir = "plots";
    gSystem->mkdir(plot_dir, true);

    // Inputs.
    TFile *fH = TFile::Open("histograms_truth_et_weight.root", "READ");
    if (!fH || fH->IsZombie()) { std::cerr << "Cannot open histograms_truth_et_weight.root" << std::endl; return; }
    TFile *fS = TFile::Open("histograms_truth_smearing.root", "READ");
    if (!fS || fS->IsZombie()) { std::cerr << "Cannot open histograms_truth_smearing.root" << std::endl; return; }

    TH1D *h_mc_bestscale  = (TH1D *)fH->Get("h_calo_et_mc_bestscale");
    TH1D *h_data          = (TH1D *)fH->Get("h_calo_et_data");
    TH1D *h_smear_best    = (TH1D *)fS->Get("h_reco_smear_bestscale");
    TH1D *h_smear_best_w  = (TH1D *)fS->Get("h_reco_smear_bestscale_weighted");
    if (!h_mc_bestscale || !h_data || !h_smear_best || !h_smear_best_w) {
        std::cerr << "Missing one or more histograms." << std::endl;
        fH->Close(); fS->Close();
        return;
    }

    // Plot #1: MC reco best-scaled vs smeared best-scaled (closure).
    draw_ratio_overlay(h_mc_bestscale, h_smear_best,
                       "MC reco #times best scale",
                       "truth smeared #times best scale",
                       "Best-scaled total calo E_{T} [GeV]",
                       "Normalized counts", "MC reco / smeared",
                       Form("%s/c_calo_sumet_mc_vs_smear_bestscale.pdf", plot_dir), true);

    // Plot #2: data vs smeared best-scaled + r_best_calo-weighted (replaces
    // the old c_calo_sumet_data_vs_mc_truthprop.pdf). Restrict the drawn x-range
    // to [0, 250] GeV (drawing only — histograms remain full-range).
    draw_ratio_overlay(h_data, h_smear_best_w,
                       "Data MB",
                       "Smeared x scaled x weighted",
                       "Total calo E_{T} [GeV]",
                       "Normalized counts", "Data / smeared",
                       Form("%s/c_calo_sumet_data_vs_mc_truthprop.pdf", plot_dir), true,
                       0., 250.);

    fH->Close();
    fS->Close();
}
