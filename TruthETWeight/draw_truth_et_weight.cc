// Draw plots from histograms_truth_et_weight.root.
//   1) Data vs MC reco calo sumET (with Data/MC ratio panel)
//   2) MC reco calo sumET vs MC truth sumET (with reco/truth ratio panel)
//   plus vz sanity overlays.
//
// Run from TruthETWeight/:
//   root -l -b -q draw_truth_et_weight.cc

#include "TCanvas.h"
#include "TFile.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TF1.h"
#include "TPad.h"
#include "TProfile.h"
#include "TStyle.h"
#include "TSystem.h"
#include <iostream>
#include <vector>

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
                        bool normalize_to_unity)
{
    TH1D *h1c = static_cast<TH1D *>(h1->Clone(Form("%s_clone", h1->GetName())));
    TH1D *h2c = static_cast<TH1D *>(h2->Clone(Form("%s_clone", h2->GetName())));
    h1c->SetDirectory(nullptr);
    h2c->SetDirectory(nullptr);

    if (normalize_to_unity) {
        if (h1c->Integral() > 0) h1c->Scale(1. / h1c->Integral());
        if (h2c->Integral() > 0) h2c->Scale(1. / h2c->Integral());
    }

    TH1D *r = static_cast<TH1D *>(h1c->Clone(Form("%s_ratio", h1->GetName())));
    r->SetDirectory(nullptr);
    r->Divide(h2c);

    style_main(h1c, kBlack,   kFullCircle);
    style_main(h2c, kRed + 1, kOpenSquare);
    style_main(r,   kBlack,   kFullCircle);

    TCanvas *c = new TCanvas(Form("c_%s", h1->GetName()), "", 600, 700);
    TPad *p1 = new TPad("p1", "", 0., 0.30, 1., 1.);
    TPad *p2 = new TPad("p2", "", 0., 0.,   1., 0.30);
    p1->SetBottomMargin(0.02); p1->SetTopMargin(0.06);
    p1->SetLeftMargin(0.13);   p1->SetRightMargin(0.05);
    p2->SetTopMargin(0.02);    p2->SetBottomMargin(0.30);
    p2->SetLeftMargin(0.13);   p2->SetRightMargin(0.05);
    p1->SetLogy(); p1->SetTicks(1, 1); p2->SetTicks(1, 1);
    p1->Draw(); p2->Draw();

    p1->cd();
    h1c->GetXaxis()->SetLabelSize(0);
    h1c->GetYaxis()->SetTitle(ytitle_main);
    h1c->GetYaxis()->CenterTitle();
    const double ymax = std::max(h1c->GetMaximum(), h2c->GetMaximum());
    const double ymin = std::min(h1c->GetMinimum(1e-9), h2c->GetMinimum(1e-9));
    h1c->GetYaxis()->SetRangeUser(ymin * 1e-2, ymax * 1e+02);
    h1c->Draw("Hist E");
    h2c->Draw("Hist E same");

    TLegend *leg = new TLegend(0.59, 0.55, 0.92, 0.65);
    leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.038);
    leg->AddEntry(h1c, l1, "pl");
    leg->AddEntry(h2c, l2, "pl");
    leg->Draw();

    const double xsphenix = 0.55, ysphenix = 0.87, sphydiff = 0.07;
    const double xpos = 0.55, ypos = 0.73, ydiff = 0.06;
    drawText("#bf{#it{sPHENIX}} Internal", xsphenix, ysphenix, 1, 21);
    drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", xsphenix, ysphenix - sphydiff, 1, 21);
    drawText("MB events", xpos, ypos, 1, 16);
    drawText(Form("|v_{z}| < %.0f cm, MBD N&S #geq 1", vzcut), xpos, ypos - ydiff, 1, 16);
    drawText("MBD charge sum < 250", xpos, ypos - 2 * ydiff, 1, 16);

    p2->cd();
    r->GetXaxis()->SetTitle(xtitle);
    r->GetYaxis()->SetTitle(ytitle_ratio);
    r->GetXaxis()->CenterTitle(); r->GetYaxis()->CenterTitle();
    r->GetYaxis()->SetRangeUser(0., 2.5);
    r->GetXaxis()->SetTitleSize(0.11); r->GetXaxis()->SetLabelSize(0.09);
    r->GetYaxis()->SetTitleSize(0.10); r->GetYaxis()->SetLabelSize(0.09);
    r->GetYaxis()->SetTitleOffset(0.55); r->GetYaxis()->SetNdivisions(504);
    r->Draw("Hist E");
    TLine *line = new TLine(r->GetXaxis()->GetXmin(), 1.,
                            r->GetXaxis()->GetXmax(), 1.);
    line->SetLineStyle(2); line->SetLineColor(kGray + 1); line->Draw();

    c->SaveAs(out_pdf);
    std::cout << "Saved " << out_pdf << std::endl;
    delete c;
}

void draw_truth_slices(TH2D *h2, const std::vector<std::pair<double,double>> &edges,
                       const char *out_dir_in)
{
    const std::string out_dir(out_dir_in);
    gSystem->mkdir(out_dir.c_str(), true);

    for (size_t i = 0; i < edges.size(); ++i) {
        const double lo = edges[i].first, hi = edges[i].second;
        const int ilo = h2->GetXaxis()->FindBin(lo + 1e-6);
        const int ihi = h2->GetXaxis()->FindBin(hi - 1e-6);
        TH1D *p = h2->ProjectionY(Form("py_truth_%zu", i), ilo, ihi);
        p->SetDirectory(nullptr);
        const double integ = p->Integral();
        if (integ > 0) p->Scale(1. / integ);
        p->SetMarkerStyle(kFullCircle);
        p->SetMarkerColor(kBlack);
        p->SetLineColor(kBlack);
        p->SetLineWidth(2);
        p->SetTitle("");
        p->GetXaxis()->SetTitle("Reco calo E_{T} [GeV]");
        p->GetYaxis()->SetTitle("Normalized counts");
        p->GetXaxis()->CenterTitle();
        p->GetYaxis()->CenterTitle();
        const double ymax = std::max(p->GetMaximum(), 1e-6);
        const double ymin = std::max(p->GetMinimum(1e-9), 1e-9);
        p->GetYaxis()->SetRangeUser(ymin * 1e-2, ymax * 1e+02);

        TCanvas *c = new TCanvas(Form("c_slice_%zu", i), "", 600, 600);
        c->SetLeftMargin(0.13); c->SetRightMargin(0.05);
        c->SetTopMargin(0.06);  c->SetBottomMargin(0.13);
        c->SetLogy(); c->SetTicks(1, 1);
        p->Draw("Hist E");

        drawText("#bf{#it{sPHENIX}} Internal", 0.18, 0.87, 1, 21);
        drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", 0.18, 0.80, 1, 21);
        drawText("MC MB events", 0.18, 0.73, 1, 16);
        drawText(Form("%.0f < truth #SigmaE_{T} < %.0f GeV", lo, hi), 0.55, 0.87, 1, 21);
        drawText(Form("Entries (proj.): %.0f", integ), 0.55, 0.80, 1, 16);

        const std::string fname = out_dir +
            Form("/c_reco_in_truth_%03.0f_%03.0f.pdf", lo, hi);
        c->SaveAs(fname.c_str());
        delete c;
        delete p;
    }
    std::cout << "Saved " << edges.size() << " slice PDFs in " << out_dir << "/" << std::endl;
}

void draw_profile(TH2D *h2, double xmax, const char *out_pdf, const char *out_root)
{
    TProfile *prof = h2->ProfileX(Form("prof_%s", h2->GetName()), 1, -1, "s");
    prof->SetDirectory(nullptr);
    prof->SetMarkerStyle(kFullCircle);
    prof->SetMarkerColor(kBlack);
    prof->SetLineColor(kBlack);
    prof->SetLineWidth(2);
    prof->SetTitle("");
    prof->GetXaxis()->SetTitle("Truth #SigmaE_{T} [GeV]");
    prof->GetYaxis()->SetTitle("#LT Reco calo E_{T} #GT [GeV]");
    prof->GetXaxis()->CenterTitle();
    prof->GetYaxis()->CenterTitle();
    prof->GetXaxis()->SetRangeUser(0., xmax);
    prof->GetYaxis()->SetRangeUser(-20., xmax);

    TF1 *fpol2 = new TF1(Form("fpol2_%s", h2->GetName()), "pol2", 0., xmax);
    fpol2->SetLineColor(kRed + 1);
    fpol2->SetLineWidth(2);
    fpol2->SetLineStyle(1);
    prof->Fit(fpol2, "RQ0");

    TFile *fout = TFile::Open(out_root, "RECREATE");
    if (fout && !fout->IsZombie()) {
        fout->cd();
        prof->Write("prof_calo_sumet_vs_truth");
        fpol2->Write("f_calo_sumet_vs_truth_pol2");
        fout->Close();
        std::cout << "Saved fit objects to " << out_root << std::endl;
    } else {
        std::cerr << "Could not write fit ROOT file: " << out_root << std::endl;
    }

    TCanvas *c = new TCanvas(Form("cprof_%s", h2->GetName()), "", 600, 600);
    c->SetLeftMargin(0.13); c->SetRightMargin(0.05);
    c->SetTopMargin(0.06);  c->SetBottomMargin(0.13);
    c->SetTicks(1, 1);
    prof->Draw("E1");
    fpol2->Draw("L same");

    TLine *diag = new TLine(0., 0., xmax, xmax);
    diag->SetLineStyle(2); diag->SetLineColor(kGray + 2); diag->Draw();

    const double p0 = fpol2->GetParameter(0);
    const double p1 = fpol2->GetParameter(1);
    const double p2 = fpol2->GetParameter(2);
    const double chi2 = fpol2->GetChisquare();
    const int    ndf  = fpol2->GetNDF();

    drawText("#bf{#it{sPHENIX}} Internal", 0.18, 0.87, 1, 21);
    drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", 0.18, 0.80, 1, 21);
    drawText("MC MB events", 0.18, 0.73, 1, 16);
    drawText("#LT Reco E_{T} #GT per truth #SigmaE_{T} bin", 0.40, 0.30, 1, 16);
    drawText("pol2 fit: p_{0} + p_{1}x + p_{2}x^{2}", 0.40, 0.24, kRed + 1, 16);
    drawText(Form("p_{0} = %.3f, p_{1} = %.4f, p_{2} = %.2e",
                  p0, p1, p2), 0.40, 0.18, kRed + 1, 16);
    drawText(Form("#chi^{2}/ndf = %.1f / %d", chi2, ndf), 0.40, 0.12, kRed + 1, 16);

    c->SaveAs(out_pdf);
    std::cout << "Saved " << out_pdf
              << "  [pol2: " << p0 << " + " << p1 << "*x + " << p2 << "*x^2"
              << ", chi2/ndf=" << chi2 << "/" << ndf << "]" << std::endl;
    delete c;
    delete prof;
}

void draw_2d(TH2D *h2, const char *out_pdf)
{
    TCanvas *c = new TCanvas(Form("c2_%s", h2->GetName()), "", 700, 600);
    c->SetRightMargin(0.13);
    c->SetLeftMargin(0.13);
    c->SetLogz();
    c->SetTicks(1,1);
    h2->SetTitle("");
    h2->GetXaxis()->SetTitle("Truth #SigmaE_{T} [GeV]");
    h2->GetYaxis()->SetTitle("Reco #SigmaE_{T} [GeV]");
    h2->GetXaxis()->CenterTitle();
    h2->GetYaxis()->CenterTitle();
    h2->Draw("colz");

    double xlo = h2->GetXaxis()->GetBinLowEdge(h2->GetXaxis()->GetFirst());
    double xhi = h2->GetXaxis()->GetBinUpEdge(h2->GetXaxis()->GetLast());
    double ylo = h2->GetYaxis()->GetBinLowEdge(h2->GetYaxis()->GetFirst());
    double yhi = h2->GetYaxis()->GetBinUpEdge(h2->GetYaxis()->GetLast());
    double dlo = std::max(xlo, ylo);
    double dhi = std::min(xhi, yhi);
    TLine *diag = new TLine(dlo, dlo, dhi, dhi);
    diag->SetLineStyle(2);
    diag->SetLineColor(kGray + 2);
    diag->Draw();

    drawText("#bf{#it{sPHENIX}} Internal", 0.18, 0.85, 1, 21);
    drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", 0.18, 0.79, 1, 21);
    drawText("Hijing MB", 0.18, 0.73, 1, 16);

    c->SaveAs(out_pdf);
    std::cout << "Saved " << out_pdf << std::endl;
    delete c;
}

void draw_closure_test(TH1D *h_corr, TH1D *h_local, TH1D *h_pol2, const char *out_pdf)
{
    // All three are MC at the best calo scale, just three different paths to get there:
    //   1) Corrections/HistMaker pipeline:    h_corr  = hm_best_calo (from mb_calo_scale_fit.root, unit-normalized)
    //   2) Recomputed here from MC reco:      h_local = h_calo_et_mc_bestscale  (this dir)
    //   3) Truth -> pol2(truth) -> bestscale: h_pol2  = h_truth_pol2_bestscale  (this dir)
    if (!h_corr || !h_local || !h_pol2) {
        std::cerr << "draw_closure_test: missing input histogram(s)" << std::endl;
        return;
    }
    TH1D *hc = static_cast<TH1D *>(h_corr->Clone("h_corr_clone"));
    TH1D *hl = static_cast<TH1D *>(h_local->Clone("h_local_clone"));
    TH1D *hp = static_cast<TH1D *>(h_pol2->Clone("h_pol2_clone"));
    hc->SetDirectory(nullptr); hl->SetDirectory(nullptr); hp->SetDirectory(nullptr);
    if (hc->Integral() > 0) hc->Scale(1. / hc->Integral());
    if (hl->Integral() > 0) hl->Scale(1. / hl->Integral());
    if (hp->Integral() > 0) hp->Scale(1. / hp->Integral());

    style_main(hc, kBlack,    kFullCircle);
    style_main(hl, kAzure+1,  kOpenSquare);
    style_main(hp, kRed+1,    kOpenCircle);

    TH1D *r_local = static_cast<TH1D *>(hl->Clone("r_local_over_corr"));
    TH1D *r_pol2  = static_cast<TH1D *>(hp->Clone("r_pol2_over_corr"));
    r_local->SetDirectory(nullptr); r_pol2->SetDirectory(nullptr);
    r_local->Divide(hc);
    r_pol2->Divide(hc);
    style_main(r_local, kAzure+1, kOpenSquare);
    style_main(r_pol2,  kRed+1,   kOpenCircle);

    TCanvas *c = new TCanvas("c_closure_test_bestscale", "", 600, 700);
    TPad *p1 = new TPad("p1c", "", 0., 0.30, 1., 1.);
    TPad *p2 = new TPad("p2c", "", 0., 0.,   1., 0.30);
    p1->SetBottomMargin(0.02); p1->SetTopMargin(0.06);
    p1->SetLeftMargin(0.13);   p1->SetRightMargin(0.05);
    p2->SetTopMargin(0.02);    p2->SetBottomMargin(0.30);
    p2->SetLeftMargin(0.13);   p2->SetRightMargin(0.05);
    p1->SetLogy(); p1->SetTicks(1, 1); p2->SetTicks(1, 1);
    p1->Draw(); p2->Draw();

    p1->cd();
    hc->GetXaxis()->SetLabelSize(0);
    hc->GetYaxis()->SetTitle("Normalized counts");
    hc->GetYaxis()->CenterTitle();
    const double ymax = std::max({hc->GetMaximum(), hl->GetMaximum(), hp->GetMaximum()});
    const double ymin = std::min({hc->GetMinimum(1e-9), hl->GetMinimum(1e-9), hp->GetMinimum(1e-9)});
    hc->GetYaxis()->SetRangeUser(ymin * 1e-2, ymax * 1e+02);
    hc->Draw("Hist E");
    hl->Draw("Hist E same");
    hp->Draw("Hist E same");

    TLegend *leg = new TLegend(0.45, 0.50, 0.92, 0.68);
    leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.034);
    leg->AddEntry(hc, "Corrections (hm_best_calo)", "pl");
    leg->AddEntry(hl, "This dir: best#timesreco calo E_{T}", "pl");
    leg->AddEntry(hp, "This dir: best#timespol2(truth #SigmaE_{T})", "pl");
    leg->Draw();

    drawText("#bf{#it{sPHENIX}} Internal", 0.55, 0.87, 1, 21);
    drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", 0.55, 0.80, 1, 21);
    drawText("MC MB, best calo scale", 0.55, 0.73, 1, 16);

    p2->cd();
    r_local->SetTitle("");
    r_local->GetXaxis()->SetTitle("Best-scaled total Calo E_{T} [GeV]");
    r_local->GetYaxis()->SetTitle("X / Corrections");
    r_local->GetXaxis()->CenterTitle(); r_local->GetYaxis()->CenterTitle();
    r_local->GetYaxis()->SetRangeUser(0., 2.);
    r_local->GetXaxis()->SetTitleSize(0.11); r_local->GetXaxis()->SetLabelSize(0.09);
    r_local->GetYaxis()->SetTitleSize(0.10); r_local->GetYaxis()->SetLabelSize(0.09);
    r_local->GetYaxis()->SetTitleOffset(0.55); r_local->GetYaxis()->SetNdivisions(504);
    r_local->Draw("Hist E");
    r_pol2->Draw("Hist E same");
    TLine *line = new TLine(r_local->GetXaxis()->GetXmin(), 1.,
                            r_local->GetXaxis()->GetXmax(), 1.);
    line->SetLineStyle(2); line->SetLineColor(kGray + 1); line->Draw();

    c->SaveAs(out_pdf);
    std::cout << "Saved " << out_pdf << std::endl;
    delete c;
}

struct RatioFit {
    double tcenter;
    double thalfwidth;
    double mean;         // value used in the graph (fit μ OR hist mean)
    double mean_err;
    double sigma;        // value used in the graph (fit σ OR hist RMS)
    double sigma_err;
    double chi2;
    int    ndf;
    bool   ok;
    // Always-recorded auxiliary values from the slice projection.
    double hist_mean;
    double hist_mean_err;
    double hist_rms;
    double hist_rms_err;
    bool   use_hist;     // if true, graph uses hist_mean/hist_rms instead of fit μ/σ
};

RatioFit fit_ratio_slice(TH2D *h2, double tlo, double thi, const char *out_pdf,
                         bool use_hist_mean_rms = false)
{
    RatioFit r{0., 0., 0., 0., 0., 0., 0., 0, false, 0., 0., 0., 0., use_hist_mean_rms};
    r.tcenter   = 0.5 * (tlo + thi);
    r.thalfwidth = 0.5 * (thi - tlo);

    const int ilo = h2->GetXaxis()->FindBin(tlo + 1e-6);
    const int ihi = h2->GetXaxis()->FindBin(thi - 1e-6);
    TH1D *p = h2->ProjectionY(Form("py_ratio_%03.0f_%03.0f", tlo, thi), ilo, ihi);
    p->SetDirectory(nullptr);
    const double integ = p->Integral();
    if (integ <= 0) {
        delete p;
        return r;
    }
    p->Scale(1. / integ);
    p->SetMarkerStyle(kFullCircle);
    p->SetMarkerColor(kBlack);
    p->SetLineColor(kBlack);
    p->SetLineWidth(2);
    p->SetTitle("");
    p->GetXaxis()->SetTitle("Reco / Truth");
    p->GetYaxis()->SetTitle("Normalized counts");
    p->GetXaxis()->CenterTitle();
    p->GetYaxis()->CenterTitle();

    // Initial guesses from histogram statistics.
    const double seed_mean  = p->GetMean();
    const double seed_sigma = std::max(p->GetRMS(), 1e-3);

    // Iterative Gaussian fit: start at ±2σ around seed, then ±2σ around fit.
    // Clamp only to the histogram axis (no artificial narrow window).
    const double yax_min = p->GetXaxis()->GetXmin();
    const double yax_max = p->GetXaxis()->GetXmax();
    TF1 *fg = new TF1(Form("fg_%03.0f_%03.0f", tlo, thi), "gaus",
                      std::max(yax_min, seed_mean - 2. * seed_sigma),
                      std::min(yax_max, seed_mean + 2. * seed_sigma));
    fg->SetParameters(p->GetMaximum(), seed_mean, seed_sigma);
    int status = p->Fit(fg, "RQ0");
    for (int iter = 0; iter < 2 && status == 0; ++iter) {
        const double m = fg->GetParameter(1);
        const double s = std::max(std::fabs(fg->GetParameter(2)), 1e-3);
        fg->SetRange(std::max(yax_min, m - 2. * s), std::min(yax_max, m + 2. * s));
        status = p->Fit(fg, "RQ0");
    }

    r.ok        = (status == 0);
    const double fit_mean      = fg->GetParameter(1);
    const double fit_mean_err  = fg->GetParError(1);
    const double fit_sigma     = std::fabs(fg->GetParameter(2));
    const double fit_sigma_err = fg->GetParError(2);
    r.chi2      = fg->GetChisquare();
    r.ndf       = fg->GetNDF();

    // Always record histogram mean/RMS of the projection (errors via N).
    const double N = p->GetEffectiveEntries();
    r.hist_mean     = p->GetMean();
    r.hist_mean_err = (N > 0) ? p->GetRMS() / std::sqrt(N) : 0.;
    r.hist_rms      = p->GetRMS();
    r.hist_rms_err  = (N > 0) ? p->GetRMS() / std::sqrt(2. * N) : 0.;

    if (r.use_hist) {
        r.mean      = r.hist_mean;
        r.mean_err  = r.hist_mean_err;
        r.sigma     = r.hist_rms;
        r.sigma_err = r.hist_rms_err;
    } else {
        r.mean      = fit_mean;
        r.mean_err  = fit_mean_err;
        r.sigma     = fit_sigma;
        r.sigma_err = fit_sigma_err;
    }

    const double xmin = std::max(yax_min, r.mean - 5. * r.sigma);
    const double xmax = std::min(yax_max, r.mean + 5. * r.sigma);
    p->GetXaxis()->SetRangeUser(xmin, xmax);
    const double ymax = std::max(p->GetMaximum(), 1e-6);
    const double ymin = std::max(p->GetMinimum(1e-9), 1e-9);
    p->GetYaxis()->SetRangeUser(ymin * 1e-2, ymax * 1e+02);

    TCanvas *c = new TCanvas(Form("c_ratio_%03.0f_%03.0f", tlo, thi), "", 600, 600);
    c->SetLeftMargin(0.13); c->SetRightMargin(0.05);
    c->SetTopMargin(0.06);  c->SetBottomMargin(0.13);
    c->SetLogy(); c->SetTicks(1, 1);
    p->Draw("Hist E");

    fg->SetRange(xmin, xmax);
    fg->SetNpx(500);
    fg->SetLineColor(kRed + 1);
    fg->SetLineWidth(2);
    fg->Draw("L same");

    drawText("#bf{#it{sPHENIX}} Internal", 0.18, 0.87, 1, 21);
    drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", 0.18, 0.80, 1, 21);
    drawText("MC MB events", 0.18, 0.73, 1, 16);
    drawText(Form("%.0f < truth #SigmaE_{T} < %.0f GeV", tlo, thi), 0.55, 0.87, 1, 21);
    // Fit values (always shown).
    drawText("Gaussian fit (#pm2#sigma)", 0.55, 0.80, kRed + 1, 16);
    drawText(Form("#mu_{fit} = %.4f #pm %.4f", fit_mean, fit_mean_err),
             0.55, 0.74, kRed + 1, 16);
    drawText(Form("#sigma_{fit} = %.4f #pm %.4f", fit_sigma, fit_sigma_err),
             0.55, 0.68, kRed + 1, 16);
    drawText(Form("#chi^{2}/ndf = %.1f / %d", r.chi2, r.ndf), 0.55, 0.62, kRed + 1, 16);

    // Histogram mean/RMS (always shown).
    const int hist_col = r.use_hist ? (kBlue + 1) : (kGray + 2);
    drawText(Form("#LT y #GT_{hist} = %.4f", r.hist_mean), 0.55, 0.55, hist_col, 16);
    drawText(Form("RMS_{hist} = %.4f", r.hist_rms),        0.55, 0.49, hist_col, 16);
    drawText(r.use_hist ? "(graph uses hist mean/RMS)" : "(graph uses fit #mu/#sigma)",
             0.55, 0.43, hist_col, 16);

    c->SaveAs(out_pdf);
    delete c;
    delete fg;
    delete p;
    return r;
}

void draw_ratio_response(TH2D *h2, const std::vector<std::pair<double,double>> &edges,
                         const char *out_dir_in,
                         const char *out_jes_pdf_in, const char *out_jer_pdf_in,
                         const char *out_root_in)
{
    // Snapshot all char* args immediately: callers pass Form(...) which shares
    // a static buffer that gets overwritten by later Form() calls in this scope.
    const std::string out_dir(out_dir_in);
    const std::string out_jes_pdf(out_jes_pdf_in);
    const std::string out_jer_pdf(out_jer_pdf_in);
    const std::string out_root(out_root_in);
    gSystem->mkdir(out_dir.c_str(), true);

    std::vector<RatioFit> fits;
    fits.reserve(edges.size());
    for (size_t i = 0; i < edges.size(); ++i) {
        const double lo = edges[i].first, hi = edges[i].second;
        const std::string fname = out_dir +
            Form("/c_ratio_in_truth_%03.0f_%03.0f.pdf", lo, hi);
        // All slices use Gaussian fit μ/σ. Hist mean/RMS shown on the slice
        // plot for reference only.
        RatioFit r = fit_ratio_slice(h2, lo, hi, fname.c_str(), false);
        fits.push_back(r);
        std::cout << "  slice [" << lo << "," << hi << "]: "
                  << "mean=" << r.mean << " +/- " << r.mean_err
                  << " sigma=" << r.sigma << " +/- " << r.sigma_err
                  << (r.ok ? "" : " [FIT FAILED]") << std::endl;
    }

    // Build TGraphErrors: response (mean) and resolution (sigma/mean) vs truth ΣE_T.
    std::vector<double> x, ex, ym, eym, yr, eyr;
    for (const RatioFit &r : fits) {
        if (!r.ok || r.mean == 0.) continue;
        x.push_back(r.tcenter);
        ex.push_back(r.thalfwidth);
        ym.push_back(r.mean);
        eym.push_back(r.mean_err);
        const double res = r.sigma / r.mean;
        // sigma/mean error via standard error propagation (independent errors approx.)
        const double rel = std::sqrt(std::pow(r.sigma_err / r.sigma, 2) +
                                     std::pow(r.mean_err  / r.mean,  2));
        yr.push_back(res);
        eyr.push_back(res * rel);
    }
    const int N = static_cast<int>(x.size());
    TGraphErrors *g_resp = new TGraphErrors(N, x.data(), ym.data(), ex.data(), eym.data());
    TGraphErrors *g_res  = new TGraphErrors(N, x.data(), yr.data(), ex.data(), eyr.data());
    g_resp->SetName("g_sumet_response_recoOverTruth");
    g_res->SetName("g_sumet_resolution_sigmaOverMean");
    g_resp->SetTitle(";Truth #SigmaE_{T} [GeV];#LT #mu_{Reco/Truth} #GT");
    g_res->SetTitle(";Truth #SigmaE_{T} [GeV];#sigma_{Reco/Truth} / #LT #mu_{Reco/Truth} #GT");

    auto draw_graph = [](TGraphErrors *g, double ymin, double ymax,
                         const char *ytitle, const char *out_pdf,
                         bool show_unity, TF1 *ffit,
                         const std::vector<std::string> &fit_lines)
    {
        g->SetMarkerStyle(kFullCircle);
        g->SetMarkerColor(kBlack);
        g->SetLineColor(kBlack);
        g->SetLineWidth(2);
        g->SetMarkerSize(1.1);

        TCanvas *c = new TCanvas(Form("c_%s", g->GetName()), "", 700, 600);
        c->SetLeftMargin(0.14); c->SetRightMargin(0.05);
        c->SetTopMargin(0.06);  c->SetBottomMargin(0.13);
        c->SetTicks(1, 1);

        TH1D *frame = new TH1D(Form("frame_%s", g->GetName()), "",
                               20, 0., 200.);
        frame->SetMinimum(ymin); frame->SetMaximum(ymax);
        frame->SetStats(0);
        frame->GetXaxis()->SetTitle("Truth #SigmaE_{T} [GeV]");
        frame->GetYaxis()->SetTitle(ytitle);
        frame->GetXaxis()->CenterTitle(); frame->GetYaxis()->CenterTitle();
        frame->Draw("AXIS");
        if (show_unity) {
            TLine *line = new TLine(0., 1., 200., 1.);
            line->SetLineStyle(2); line->SetLineColor(kGray + 1);
            line->Draw();
        }
        g->Draw("PE same");
        if (ffit) {
            ffit->SetLineColor(kRed + 1);
            ffit->SetLineWidth(2);
            ffit->SetNpx(500);
            ffit->Draw("L same");
        }

        drawText("#bf{#it{sPHENIX}} Internal", 0.65, 0.87, 1, 21);
        drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", 0.65, 0.80, 1, 21);
        drawText("Hijing MB", 0.65, 0.73, 1, 16);

        double y = 0.65;
        for (const auto &line : fit_lines) {
        //    drawText(line.c_str(), 0.18, y, kRed + 1, 16);
            y -= 0.06;
        }

        c->SaveAs(out_pdf);
        std::cout << "Saved " << out_pdf << std::endl;
        delete c;
        delete frame;
    };

    // Fit range covers all 16 points (lowest at E=5, highest at E=180). 0.01
    // avoids log(0) / 1/0 in the formulas. The drawn curve and the saved TF1
    // span the full plot frame [0.01, 200] via SetRange after fitting.
    const double xfit_lo  = 0.01;
    const double xfit_hi  = 200.;
    const double xdraw_lo = 0.01;
    const double xdraw_hi = 200.;

    // Response fit: a + b*ln(E) + c*ln^2(E) + d*E + e*E^2.
    // The log terms shape the low-E rise & plateau; the linear+quadratic terms
    // give the gentle decline + slight kick-up at high E. EX0 ignores x error
    // bars in the chi^2 (they otherwise destabilize Migrad).
    TF1 *f_resp = new TF1("f_sumet_response",
                          "[0] + [1]*log(x) + [2]*log(x)*log(x)"
                          " + [3]*x + [4]*x*x", xfit_lo, xfit_hi);
    f_resp->SetParameters(0.7, 0.1, 0.01, 0., 0.);
    f_resp->SetParNames("a", "b", "c", "d", "e");
    g_resp->Fit(f_resp, "REX0Q");

    std::vector<std::string> resp_lines = {
        "#LT R #GT = a + b lnE + c ln^{2}E + d E + e E^{2}",
        Form("a = %.4f #pm %.4f", f_resp->GetParameter(0), f_resp->GetParError(0)),
        Form("b = %.4f #pm %.4f", f_resp->GetParameter(1), f_resp->GetParError(1)),
        Form("c = %.4f #pm %.4f", f_resp->GetParameter(2), f_resp->GetParError(2)),
        Form("d = %.2e #pm %.1e", f_resp->GetParameter(3), f_resp->GetParError(3)),
        Form("e = %.2e #pm %.1e", f_resp->GetParameter(4), f_resp->GetParError(4)),
        Form("#chi^{2}/ndf = %.1f / %d", f_resp->GetChisquare(), f_resp->GetNDF()),
    };

    // Resolution fit: classic calo form sigma/E = sqrt(N^2/E^2 + S^2/E + C^2).
    TF1 *f_res = new TF1("f_sumet_resolution_calo",
                         "sqrt([0]*[0]/(x*x) + [1]*[1]/x + [2]*[2])",
                         xfit_lo, xfit_hi);
    f_res->SetParameters(6.0, 0.5, 0.04);  // N, S, C seeds
    f_res->SetParNames("N", "S", "C");
    g_res->Fit(f_res, "REX0Q");

    // Expand the TF1 ranges so the drawn curves cover the full plot frame.
    f_resp->SetRange(xdraw_lo, xdraw_hi);
    f_res ->SetRange(xdraw_lo, xdraw_hi);
    std::vector<std::string> res_lines = {
        "#sigma/E = #sqrt{N^{2}/E^{2} + S^{2}/E + C^{2}}",
        Form("N = %.3f #pm %.3f GeV", f_res->GetParameter(0), f_res->GetParError(0)),
        Form("S = %.3f #pm %.3f #sqrt{GeV}", f_res->GetParameter(1), f_res->GetParError(1)),
        Form("C = %.4f #pm %.4f", f_res->GetParameter(2), f_res->GetParError(2)),
        Form("#chi^{2}/ndf = %.1f / %d", f_res->GetChisquare(), f_res->GetNDF()),
    };

    // Auto y-range with headroom so the low-truth points (which can have large
    // sigma/mean) are not clipped.
    auto y_max_with_headroom = [](TGraphErrors *g, double floor) {
        double mx = floor;
        for (int i = 0; i < g->GetN(); ++i) {
            const double y = g->GetY()[i] + g->GetEY()[i];
            if (y > mx) mx = y;
        }
        return 1.15 * mx;
    };
    draw_graph(g_resp, 0., y_max_with_headroom(g_resp, 1.5),
               "#LT #mu_{Reco/Truth} #GT", out_jes_pdf.c_str(), true, f_resp, resp_lines);
    draw_graph(g_res,  0., y_max_with_headroom(g_res, 1.0),
               "#sigma_{Reco/Truth} / #LT #mu_{Reco/Truth} #GT", out_jer_pdf.c_str(), false, f_res, res_lines);

    // Widen the saved TF1 range so future Draw()/Integral() callers aren't
    // bounded to the fit window. Eval(x) was always range-agnostic, but Draw
    // and Integral honor SetRange. Use a small positive lower bound to avoid
    // log(0) and 1/0 in the formulas when drawn.
    f_resp->SetRange(0.01, 500.);
    f_res ->SetRange(0.01, 500.);

    TFile *fout = TFile::Open(out_root.c_str(), "UPDATE");
    if (fout && !fout->IsZombie()) {
        fout->cd();
        // Clean up older response TF1 names from prior iterations of this
        // analysis (e.g. f_sumet_response_logE_pol2E, _logE, _invE, _pol3norm,
        // _aBxCx2). The single current export is f_sumet_response.
        for (const char *old : {"f_sumet_response_logE_pol2E",
                                "f_sumet_response_logE",
                                "f_sumet_response_invE",
                                "f_sumet_response_pol3norm",
                                "f_sumet_response_pol3",
                                "f_sumet_response_aBxCx2"}) {
            fout->Delete(Form("%s;*", old));
        }
        g_resp->Write(g_resp->GetName(), TObject::kOverwrite);
        g_res->Write(g_res->GetName(),   TObject::kOverwrite);
        f_resp->Write(f_resp->GetName(), TObject::kOverwrite);
        f_res->Write(f_res->GetName(),   TObject::kOverwrite);
        fout->Close();
        std::cout << "Wrote graphs + fits to " << out_root << std::endl;
    } else {
        std::cerr << "Could not update " << out_root << std::endl;
    }

    std::cout << "Saved " << edges.size() << " ratio-slice PDFs in " << out_dir << "/" << std::endl;
}

void draw_three_truth_overlay(TH1D *h_mb, TH1D *h_jet5, TH1D *h_jet50, const char *out_pdf)
{
    TH1D *hmb = static_cast<TH1D *>(h_mb->Clone("h_truth_mb_clone"));
    TH1D *h5  = static_cast<TH1D *>(h_jet5->Clone("h_truth_jet5_clone"));
    TH1D *h50 = static_cast<TH1D *>(h_jet50->Clone("h_truth_jet50_clone"));
    hmb->SetDirectory(nullptr);
    h5->SetDirectory(nullptr);
    h50->SetDirectory(nullptr);

    if (hmb->Integral() > 0) hmb->Scale(1. / hmb->Integral());
    if (h5->Integral()  > 0) h5->Scale(1. / h5->Integral());
    if (h50->Integral() > 0) h50->Scale(1. / h50->Integral());

    style_main(hmb, kBlack,    kFullCircle);
    style_main(h5,  kBlue + 1, kOpenSquare);
    style_main(h50, kRed + 1,  kOpenTriangleUp);

    TCanvas *c = new TCanvas("c_truth_sumet_mc_compare", "", 700, 600);
    c->SetLeftMargin(0.13);
    c->SetRightMargin(0.05);
    c->SetTopMargin(0.06);
    c->SetBottomMargin(0.13);
    c->SetLogy();
    c->SetTicks(1, 1);

    hmb->GetXaxis()->SetTitle("Truth #SigmaE_{T} [GeV]");
    hmb->GetYaxis()->SetTitle("Normalized counts");
    hmb->GetXaxis()->CenterTitle();
    hmb->GetYaxis()->CenterTitle();
    hmb->GetXaxis()->SetRangeUser(0., 200.);
    const double ymax = std::max(hmb->GetMaximum(), std::max(h5->GetMaximum(), h50->GetMaximum()));
    const double ymin = std::min(hmb->GetMinimum(1e-9), std::min(h5->GetMinimum(1e-9), h50->GetMinimum(1e-9)));
    hmb->GetYaxis()->SetRangeUser(ymin * 1e-2, ymax * 1e+02);
    hmb->Draw("Hist E");
    h5->Draw("Hist E same");
    h50->Draw("Hist E same");

    TLegend *leg = new TLegend(0.26, 0.33, 0.52, 0.50);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.038);
    leg->AddEntry(hmb, "Hijing MB", "pl");
    leg->AddEntry(h5, "Pythia jet5 + Hijing", "pl");
    leg->AddEntry(h50, "Pythia jet50 + Hijing", "pl");
    leg->Draw();

    drawText("#bf{#it{sPHENIX}} Internal", 0.65, 0.87, 1, 21);
    drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", 0.65, 0.80, 1, 21);
    drawText("Hijing (+Pythia)", 0.65, 0.73, 1, 16);

    c->SaveAs(out_pdf);
    std::cout << "Saved " << out_pdf << std::endl;
    delete c;
}
}

void draw_truth_et_weight()
{
    gStyle->SetOptStat(0);

    const char *plot_dir = "plots";
    gSystem->mkdir(plot_dir, true);

    TFile *f = TFile::Open("histograms_truth_et_weight.root", "READ");
    if (!f || f->IsZombie()) {
        std::cerr << "Cannot open histograms_truth_et_weight.root" << std::endl;
        return;
    }

    TH1D *h_calo_et_data    = (TH1D *)f->Get("h_calo_et_data");
    TH1D *h_calo_et_mc      = (TH1D *)f->Get("h_calo_et_mc");
    TH1D *h_truth_et_mb     = (TH1D *)f->Get("h_truth_et_mb_compare");
    TH1D *h_truth_et_jet5   = (TH1D *)f->Get("h_truth_et_jet5_compare");
    TH1D *h_truth_et_jet50  = (TH1D *)f->Get("h_truth_et_jet50_compare");
    TH2D *h_calo_vs_truth   = (TH2D *)f->Get("h_calo_vs_truth_mc");
    TH2D *h_ratio_vs_truth  = (TH2D *)f->Get("h_ratio_vs_truth_mc");

    // (1) Reco calo sumET: data vs MC
    draw_ratio_overlay(h_calo_et_data, h_calo_et_mc,
                       "Data MB", "MC MB",
                       "Total calo E_{T} [GeV]",
                       "Normalized counts", "Data / MC",
                       Form("%s/c_calo_sumet_data_vs_mc.pdf", plot_dir), true);

    // (data vs truth-smeared+weighted is now in draw_truth_smearing.cc.)

    // (2) MC: reco calo sumET vs truth sumET (2D)
    h_calo_vs_truth->GetXaxis()->SetRangeUser(0., 210.);
    h_calo_vs_truth->GetYaxis()->SetRangeUser(0., 210.);

    draw_2d(h_calo_vs_truth, Form("%s/c_calo_sumet_mc_reco_vs_truth.pdf", plot_dir));

    // (2b) TProfile: <reco calo E_T> vs truth ΣE_T
    draw_profile(h_calo_vs_truth, 200.,
                 Form("%s/c_calo_sumet_mc_profile_vs_truth.pdf", plot_dir),
                 "truth_et_response_fit.root");

    draw_three_truth_overlay(h_truth_et_mb, h_truth_et_jet5, h_truth_et_jet50,
                             Form("%s/c_truth_sumet_mb_jet5_jet50.pdf", plot_dir));

    // Closure test: three MC paths to the best-scaled reco calo E_T distribution.
    TH1D *h_local_bestscale = (TH1D *)f->Get("h_calo_et_mc_bestscale");
    TH1D *h_pol2_bestscale  = (TH1D *)f->Get("h_truth_pol2_bestscale");
    TFile *fc = TFile::Open("../Corrections/mb_calo_scale_fit.root", "READ");
    TH1D *h_corr_bestscale = nullptr;
    if (fc && !fc->IsZombie()) {
        TH1D *tmp = (TH1D *)fc->Get("hm_best_calo");
        if (tmp) {
            h_corr_bestscale = (TH1D *)tmp->Clone("hm_best_calo_clone");
            h_corr_bestscale->SetDirectory(nullptr);
        } else {
            std::cerr << "Missing hm_best_calo in ../Corrections/mb_calo_scale_fit.root" << std::endl;
        }
    } else {
        std::cerr << "Cannot open ../Corrections/mb_calo_scale_fit.root" << std::endl;
    }
    if (h_corr_bestscale && h_local_bestscale && h_pol2_bestscale) {
        draw_closure_test(h_corr_bestscale, h_local_bestscale, h_pol2_bestscale,
                          Form("%s/c_closure_bestscale.pdf", plot_dir));
    }
    if (fc) fc->Close();

    // (3) Reco sumET in truth-sumET slices (10 GeV wide, one page per slice)
    std::vector<std::pair<double,double>> truth_slices;
    const double slice_step = 10.;
    const double slice_min  = 0.;
    const double slice_max  = 200.;
    for (double lo = slice_min; lo + slice_step <= slice_max + 1e-6; lo += slice_step)
        truth_slices.emplace_back(lo, lo + slice_step);
    draw_truth_slices(h_calo_vs_truth, truth_slices,
                      Form("%s/truth_slices", plot_dir));

    // (4) Reco/Truth ratio per truth slice: 10-GeV bins up to 140, then
    // 140-160 and 160-200. Gaussian fits → JES/JER-like TGraphs.
    if (h_ratio_vs_truth) {
        std::vector<std::pair<double,double>> ratio_edges;
        for (double lo = 0.; lo + 10. <= 140. + 1e-6; lo += 10.)
            ratio_edges.emplace_back(lo, lo + 10.);
        ratio_edges.emplace_back(140., 160.);
        ratio_edges.emplace_back(160., 200.);
        draw_ratio_response(h_ratio_vs_truth, ratio_edges,
                            Form("%s/ratio_slices", plot_dir),
                            Form("%s/c_sumet_response_recoOverTruth.pdf",        plot_dir),
                            Form("%s/c_sumet_resolution_sigmaOverMean.pdf", plot_dir),
                            "truth_et_response_fit.root");
    } else {
        std::cerr << "Missing h_ratio_vs_truth_mc — re-run processor to fill it." << std::endl;
    }

    f->Close();
}
