#include "TROOT.h"
#include "TFile.h"
#include "TStyle.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TTree.h"
#include "TGraphErrors.h"
#include "TLine.h"
#include <iostream>
#include <string>

#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "../Headers/basicplotutils.h"
#include "../Headers/analysiscuts.h"

void drawBkgPurity(bool isMB = false, bool applyEmcalFracCut = false, bool windowOnly = true)
{
    gStyle->SetOptStat(0);
    const std::string emfrac_tag = applyEmcalFracCut ? "_emfraccut" : "";
    const std::string plot_dir = applyEmcalFracCut ? "plots_bkgpurity_emfraccut" : "plots_bkgpurity";
    gSystem->mkdir(plot_dir.c_str(), true);

    TFile *fhist = TFile::Open(Form("bkgpurity_timing_isMB%d%s.root", isMB, emfrac_tag.c_str()), "READ");
    TFile *ffit  = TFile::Open(Form("bkgpurity_fit_isMB%d%s.root",    isMB, emfrac_tag.c_str()), "READ");
    if (!fhist || !ffit) { std::cerr << "Cannot open input files\n"; return; }
    TFile *fratio = TFile::Open(Form("../Corrections/comparison_dijet_eff_ratios%s.root", emfrac_tag.c_str()), "READ");
    if (!fratio || fratio->IsZombie()) { std::cerr << "Cannot open comparison_dijet_eff_ratios\n"; return; }

    // Window-method purity stat error: FitBkgPurity writes purity_err=0, so compute
    // here on the fly from timing-window integrals + eff-ratio uncertainty.
    //   purity = N_dijet_win / (eff_ratio * N_nodijet_win)
    //   (delta purity / purity)^2 = 1/N_dijet + 1/N_nodijet + (sigma_r / r)^2
    auto compute_window_pur_err = [&](int ipt, int ic, double purity_val) -> double {
        const std::string cent_lbl = (ic == nCentBins) ? std::string("all") : Form("cent%d", ic);
        const std::string ratio_name = (ic == nCentBins) ? std::string("h_efficiency_reco_ratio")
                                                          : Form("h_efficiency_reco_ratio_cent%d", ic);
        TH1D *hd = (TH1D*)fhist->Get(Form("h_nodijet_pt%d_%s", ipt, cent_lbl.c_str()));
        TH1D *hj = (TH1D*)fhist->Get(Form("h_dijet_pt%d_%s",   ipt, cent_lbl.c_str()));
        TH1D *hr = (TH1D*)fratio->Get(ratio_name.c_str());
        if (!hd || !hj || !hr || purity_val <= 0) return 0.0;
        const double twin_lo = -kSubJetMbdTimeCut;
        const double twin_hi =  kSubJetMbdTimeCut;
        const int b1 = hd->FindBin(twin_lo + 1e-6);
        const int b2 = hd->FindBin(twin_hi - 1e-6);
        double eNnod = 0.0, eNdj = 0.0;
        const double Nnod = hd->IntegralAndError(b1, b2, eNnod);
        const double Ndj  = hj->IntegralAndError(b1, b2, eNdj);
        const double pt_lo = ptbinjet_calib_jettrig[ipt];
        const double pt_hi = ptbinjet_calib_jettrig[ipt + 1];
        const double pt_ctr = 0.5 * (pt_lo + pt_hi);
        const int rb = hr->FindBin(pt_ctr);
        const double r  = hr->GetBinContent(rb);
        const double er = hr->GetBinError(rb);
        if (Nnod <= 0 || r <= 0 || Ndj <= 0) return 0.0;
        const double rel2 = 1.0/Ndj + 1.0/Nnod + (er/r)*(er/r);
        return purity_val * std::sqrt(rel2);
    };

    TTree *t_m1 = (TTree*)ffit->Get("t_method1");
    TTree *t_m2 = (TTree*)ffit->Get("t_method2");
    TTree *t_m2b = (TTree*)ffit->Get("t_method2b");
    TTree *t_mw = (TTree*)ffit->Get("t_method_window");

    const int nptbins     = n_ptbinjet_jettrig_calib;
    const int ncent_total = nCentBins + 1;

    auto cent_tag = [&](int ic) -> std::string {
        return (ic == nCentBins) ? "all" : Form("cent%d", ic);
    };
    std::string cent_label[nCentBins + 1] = {"0-20%","20-40%","40-60%","60-80%","0-100\%"};

    // Text positions
    double spx = 0.14, spy = 0.88, spdiff = 0.07;
    double xpos = 0.14, ypos = 0.74, ydiff = 0.06;

    // -----------------------------------------------------------------------
    // Helper: draw one template fit pad
    // -----------------------------------------------------------------------
    auto draw_fit_pad = [&](TVirtualPad* pad,
                            TH1D* h_data, TH1D* h_sig, TH1D* h_bkg,
                            double f_sig, double f_bkg, double purity,
                            const std::string& cent_lbl,
                            float pt_lo, float pt_hi,
                            bool draw_legend)
    {
        pad->cd();
        pad->SetLeftMargin(0.18); pad->SetBottomMargin(0.16);
        pad->SetRightMargin(0.04); pad->SetTopMargin(0.06);
        pad->SetLogy();

        double n_data = h_data->Integral();
        double n_sig_raw = h_sig->Integral();
        double n_bkg_raw = h_bkg->Integral();

        // Scale templates
        TH1D* hs = (TH1D*)h_sig->Clone("_hs_draw");
        TH1D* hb = (TH1D*)h_bkg->Clone("_hb_draw");
        TH1D* ht = (TH1D*)h_sig->Clone("_ht_draw");
        if (n_sig_raw > 0) hs->Scale(f_sig * n_data / n_sig_raw);
        if (n_bkg_raw > 0) hb->Scale(f_bkg * n_data / n_bkg_raw);
        ht->Reset();
        ht->Add(hs);
        ht->Add(hb);

        // Floor negative bins in bkg for display
        for (int ib = 1; ib <= hb->GetNbinsX(); ib++)
            if (hb->GetBinContent(ib) < 0) { hb->SetBinContent(ib, 0); hb->SetBinError(ib, 0); }

        // Style data
        h_data->SetMarkerStyle(20); h_data->SetMarkerSize(0.5);
        h_data->SetMarkerColor(kBlack); h_data->SetLineColor(kBlack);
        h_data->GetXaxis()->SetRangeUser(-60, 60);
        h_data->GetXaxis()->SetTitle("t^{sub jet, corr}_{MBD} (ns)");
        h_data->GetXaxis()->SetTitleSize(0.06); h_data->GetXaxis()->SetLabelSize(0.05);
        h_data->GetYaxis()->SetTitleSize(0.06); h_data->GetYaxis()->SetLabelSize(0.05);
        h_data->GetYaxis()->SetTitle("Counts");
        h_data->GetXaxis()->SetTitleOffset(1.1); h_data->GetYaxis()->SetTitleOffset(1.4);

        // Style templates
        hs->SetLineColor(kGreen+2); hs->SetLineWidth(2); hs->SetFillColorAlpha(kGreen+2, 0.25); hs->SetFillStyle(1001);
        hb->SetLineColor(kBlue);    hb->SetLineWidth(2); hb->SetFillColorAlpha(kBlue,    0.25); hb->SetFillStyle(1001);
        ht->SetLineColor(kRed);     ht->SetLineWidth(2);

        h_data->Draw("EP");
        hb->Draw("HIST same");
        hs->Draw("HIST same");
        ht->Draw("HIST same");
        h_data->Draw("EP same");

        // Timing window lines at ±kSubJetMbdTimeCut (corrected time)
        TLine *ll = new TLine(-kSubJetMbdTimeCut, 0, -kSubJetMbdTimeCut, h_data->GetMaximum()*0.6);
        TLine *lr = new TLine( kSubJetMbdTimeCut, 0,  kSubJetMbdTimeCut, h_data->GetMaximum()*0.6);
        ll->SetLineStyle(2); ll->SetLineColor(kGray+1); ll->Draw();
        lr->SetLineStyle(2); lr->SetLineColor(kGray+1); lr->Draw();

        // Labels
        drawText("#bf{#it{sPHENIX}} Internal", spx, spy,       1, 21);
        drawText("O+O #sqrt{s_{NN}} = 200 GeV", spx, spy-spdiff, 1, 21);
        drawText(Form("%.0f-%.0f GeV calib. jet p_{T}", pt_lo, pt_hi), xpos, ypos,        1, 14);
        drawText(cent_lbl.c_str(),                                       xpos, ypos-ydiff,   1, 14);
        drawText(Form("Signal frac = %.2f, Purity = %.2f", f_sig, purity), xpos, ypos-ydiff*2, 1, 14);

        if (draw_legend) {
            TLegend *leg = new TLegend(0.55, 0.62, 0.93, 0.88);
            leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.05);
            leg->AddEntry(h_data, "Data (no dijet cut)", "ep");
            leg->AddEntry(ht,     "Total fit",           "l");
            leg->AddEntry(hs,     "Signal (dijet)",      "f");
            leg->AddEntry(hb,     "Background",          "f");
            leg->Draw();
        }
    };

    // -----------------------------------------------------------------------
    // Helper: read fit result for one (ipt, ic) from TTree
    // -----------------------------------------------------------------------
    auto get_fit_result = [&](TTree* tr, int ipt, int ic,
                               float &f_sig, float &f_sig_err,
                               float &f_bkg, float &purity)
    {
        int   tree_ipt, tree_ic, tree_ok;
        float tree_fsig, tree_fsig_err, tree_fbkg, tree_fbkg_err, tree_pur, tree_pur_err;
        float tree_ptlo, tree_pthi;
        tr->SetBranchAddress("ipt",          &tree_ipt);
        tr->SetBranchAddress("icent",        &tree_ic);
        tr->SetBranchAddress("sig_frac",     &tree_fsig);
        tr->SetBranchAddress("sig_frac_err", &tree_fsig_err);
        tr->SetBranchAddress("bkg_frac",     &tree_fbkg);
        tr->SetBranchAddress("bkg_frac_err", &tree_fbkg_err);
        tr->SetBranchAddress("purity",       &tree_pur);
        tr->SetBranchAddress("purity_err",   &tree_pur_err);
        tr->SetBranchAddress("fit_ok",       &tree_ok);
        tr->SetBranchAddress("pt_lo",        &tree_ptlo);
        tr->SetBranchAddress("pt_hi",        &tree_pthi);
        for (Long64_t i = 0; i < tr->GetEntries(); i++) {
            tr->GetEntry(i);
            if (tree_ipt == ipt && tree_ic == ic) {
                f_sig = tree_fsig; f_sig_err = tree_fsig_err;
                f_bkg = tree_fbkg; purity = tree_pur;
                return;
            }
        }
    };

    // -----------------------------------------------------------------------
    // Canvas 1: Template fits — one canvas per pT bin, 5 pads (cent0-3 + inclusive)
    // -----------------------------------------------------------------------
    for (int ipt = 0; ipt < nptbins; ipt++) {
        TCanvas *c_fits = new TCanvas(Form("c_fits_pt%d", ipt), "", 1400, 500);
        c_fits->Divide(5, 1, 0.001, 0.001);

        float pt_lo = ptbinjet_calib_jettrig[ipt];
        float pt_hi = ptbinjet_calib_jettrig[ipt + 1];

        for (int ic = 0; ic < ncent_total; ic++) {
            std::string tag = Form("pt%d_%s", ipt, cent_tag(ic).c_str());

            TH1D* h_data = (TH1D*)fhist->Get(Form("h_nodijet_%s",   tag.c_str()));
            TH1D* h_sig  = (TH1D*)fhist->Get(Form("h_dijet_%s",     tag.c_str()));
            TH1D* h_bkg  = (TH1D*)fhist->Get(Form("h_diff_corr_%s", tag.c_str()));
            if (!h_data || !h_sig || !h_bkg) { std::cerr << "Missing " << tag << "\n"; continue; }

            float f_sig = 0, f_sig_err = 0, f_bkg = 0, purity = 0;
            get_fit_result(t_m1, ipt, ic, f_sig, f_sig_err, f_bkg, purity);

            draw_fit_pad(c_fits->cd(ic + 1), h_data, h_sig, h_bkg,
                         f_sig, f_bkg, purity, cent_label[ic], pt_lo, pt_hi, ic == 0);
        }
        c_fits->SaveAs(Form("%s/c_template_fit_pt%d.pdf", plot_dir.c_str(), ipt));
        delete c_fits;
    }

    // -----------------------------------------------------------------------
    // Canvas 2: Purity vs pT (inclusive centrality, method 1 + method 2 + method 2b)
    // -----------------------------------------------------------------------
    const int ic_incl = nCentBins;

    TGraphErrors *g_pur_m1 = new TGraphErrors();
    TGraphErrors *g_pur_m2 = new TGraphErrors();
    TGraphErrors *g_pur_m2b = new TGraphErrors();
    TGraphErrors *g_pur_mw = new TGraphErrors();
    g_pur_m1->SetName("g_purity_m1_all");
    g_pur_m2->SetName("g_purity_m2_all");
    g_pur_m2b->SetName("g_purity_m2b_all");
    g_pur_mw->SetName("g_purity_mw_all");

    int ipt_tree, ic_tree, ok_tree;
    float ptlo_tree, pthi_tree, fsig_tree, fsig_err_tree, fbkg_tree, fbkg_err_tree, pur_tree, pur_err_tree;

    auto set_branches = [&](TTree* tr) {
        tr->SetBranchAddress("ipt",          &ipt_tree);
        tr->SetBranchAddress("icent",        &ic_tree);
        tr->SetBranchAddress("pt_lo",        &ptlo_tree);
        tr->SetBranchAddress("pt_hi",        &pthi_tree);
        tr->SetBranchAddress("sig_frac",     &fsig_tree);
        tr->SetBranchAddress("sig_frac_err", &fsig_err_tree);
        tr->SetBranchAddress("bkg_frac",     &fbkg_tree);
        tr->SetBranchAddress("bkg_frac_err", &fbkg_err_tree);
        tr->SetBranchAddress("purity",       &pur_tree);
        tr->SetBranchAddress("purity_err",   &pur_err_tree);
        tr->SetBranchAddress("fit_ok",       &ok_tree);
    };

    set_branches(t_m1);
    for (Long64_t i = 0; i < t_m1->GetEntries(); i++) {
        t_m1->GetEntry(i);
        if (ic_tree != ic_incl || !ok_tree) continue;
        double pt_center = 0.5 * (ptlo_tree + pthi_tree);
        double pt_half   = 0.5 * (pthi_tree - ptlo_tree);
        int np = g_pur_m1->GetN();
        g_pur_m1->SetPoint(np, pt_center, pur_tree);
        g_pur_m1->SetPointError(np, pt_half, pur_err_tree);
    }

    set_branches(t_m2);
    for (Long64_t i = 0; i < t_m2->GetEntries(); i++) {
        t_m2->GetEntry(i);
        if (ic_tree != ic_incl || !ok_tree) continue;
        if (pur_tree <= 0 || pur_tree > 1.2) continue; // skip unphysical
        double pt_center = 0.5 * (ptlo_tree + pthi_tree);
        double pt_half   = 0.5 * (pthi_tree - ptlo_tree);
        int np = g_pur_m2->GetN();
        g_pur_m2->SetPoint(np, pt_center, pur_tree);
        g_pur_m2->SetPointError(np, pt_half, pur_err_tree);
    }

    if (t_m2b) {
        set_branches(t_m2b);
        for (Long64_t i = 0; i < t_m2b->GetEntries(); i++) {
            t_m2b->GetEntry(i);
            if (ic_tree != ic_incl || !ok_tree) continue;
                if (pur_tree <= 0 || pur_tree > 1.2) continue;
            double pt_center = 0.5 * (ptlo_tree + pthi_tree);
            double pt_half   = 0.5 * (pthi_tree - ptlo_tree);
            int np = g_pur_m2b->GetN();
            g_pur_m2b->SetPoint(np, pt_center, pur_tree);
            g_pur_m2b->SetPointError(np, pt_half, pur_err_tree);
        }
    }

    if (t_mw) {
        set_branches(t_mw);
        for (Long64_t i = 0; i < t_mw->GetEntries(); i++) {
            t_mw->GetEntry(i);
            if (ic_tree != ic_incl || !ok_tree) continue;
                if (pur_tree <= 0 || pur_tree > 1.2) continue;
            double pt_center = 0.5 * (ptlo_tree + pthi_tree);
            double pt_half   = 0.5 * (pthi_tree - ptlo_tree);
            double pur_err_stat = compute_window_pur_err(ipt_tree, ic_tree, pur_tree);
            int np = g_pur_mw->GetN();
            g_pur_mw->SetPoint(np, pt_center, pur_tree);
            g_pur_mw->SetPointError(np, pt_half, pur_err_stat);
        }
    }

    TCanvas *c_pur = new TCanvas("c_purity_vs_pt", "", 700, 600);
    c_pur->SetLeftMargin(0.14); c_pur->SetBottomMargin(0.14);
    c_pur->SetRightMargin(0.05); c_pur->SetTopMargin(0.06);
    c_pur->SetTicks(1,1);

    TH1D *hdummy = new TH1D("hdummy_pur","", 1, 15, 60);
    hdummy->GetYaxis()->SetRangeUser(0, 1.2);
    hdummy->GetXaxis()->SetTitle("p_{T}^{calib. reco} (GeV)");
    hdummy->GetYaxis()->SetTitle(Form("Purity (%s)", CorrTimingCutLabel().c_str()));
    hdummy->GetXaxis()->SetTitleSize(0.05); hdummy->GetXaxis()->SetLabelSize(0.04);
    hdummy->GetYaxis()->SetTitleSize(0.05); hdummy->GetYaxis()->SetLabelSize(0.04);
    hdummy->GetXaxis()->SetTitleOffset(1.1); hdummy->GetYaxis()->SetTitleOffset(1.3);
    hdummy->Draw();

    // Unity line
    TLine *lunit = new TLine(15, 1, 60, 1);
    lunit->SetLineStyle(2); lunit->SetLineColor(kGray+1); lunit->Draw();

    if (windowOnly) {
        g_pur_mw->SetMarkerStyle(kFullCircle); g_pur_mw->SetMarkerSize(1.2);
        g_pur_mw->SetMarkerColor(kRed+1); g_pur_mw->SetLineColor(kRed+1); g_pur_mw->SetLineWidth(2);
        if (g_pur_mw->GetN() > 0) g_pur_mw->Draw("PZ same");
    } else {
        g_pur_m1->SetMarkerStyle(20); g_pur_m1->SetMarkerSize(1.0);
        g_pur_m1->SetMarkerColor(kRed+1); g_pur_m1->SetLineColor(kRed+1); g_pur_m1->SetLineWidth(2);

        g_pur_m2->SetMarkerStyle(21); g_pur_m2->SetMarkerSize(1.0);
        g_pur_m2->SetMarkerColor(kBlue+1); g_pur_m2->SetLineColor(kBlue+1); g_pur_m2->SetLineWidth(2);

        g_pur_m2b->SetMarkerStyle(33); g_pur_m2b->SetMarkerSize(1.4);
        g_pur_m2b->SetMarkerColor(kGreen+2); g_pur_m2b->SetLineColor(kGreen+2); g_pur_m2b->SetLineWidth(2);

        g_pur_mw->SetMarkerStyle(34); g_pur_mw->SetMarkerSize(1.4);
        g_pur_mw->SetMarkerColor(kMagenta+2); g_pur_mw->SetLineColor(kMagenta+2); g_pur_mw->SetLineWidth(2);

        g_pur_m1->Draw("PZ same");
        g_pur_m2->Draw("PZ same");
        if (g_pur_m2b->GetN() > 0) g_pur_m2b->Draw("PZ same");
        if (g_pur_mw->GetN() > 0) g_pur_mw->Draw("PZ same");

        TLegend *leg_pur = new TLegend(0.18, 0.14, 0.67, 0.36);
        leg_pur->SetBorderSize(0); leg_pur->SetFillStyle(0); leg_pur->SetTextSize(0.04);
        leg_pur->AddEntry(g_pur_m1, "Method 1 (per p_{T}/cent template)", "pe");
        leg_pur->AddEntry(g_pur_m2, "Method 2 (global template, #chi^{2})", "pe");
        if (g_pur_m2b->GetN() > 0) leg_pur->AddEntry(g_pur_m2b, "Method 2b (coarse p_{T}+cent template)", "pe");
        if (g_pur_mw->GetN() > 0) leg_pur->AddEntry(g_pur_mw, "Window method (|t| < 2 ns)", "pe");
        leg_pur->Draw();
    }

    xpos = 0.65;
    ypos = 0.87;
    ydiff = 0.06;

    drawText("#bf{#it{sPHENIX}} Internal",       xpos, ypos, 1, 21);
    drawText("O+O #sqrt{s_{NN}} = 200 GeV",      xpos, ypos - ydiff, 1, 21);
    drawText("Jet 12 GeV + MBD N&S>=1", xpos, ypos - 2 * ydiff, 1, 14);
    drawText("0-100\%", xpos, ypos - 3 * ydiff, 1, 14);

    const std::string all_suffix = windowOnly ? "_subtrac" : "";
    c_pur->SaveAs(Form("%s/c_purity_vs_pt%s_all.pdf", plot_dir.c_str(), all_suffix.c_str()));

    // -----------------------------------------------------------------------
    // Canvas 3: Purity vs pT in centrality bins (method 1 + method 2)
    // -----------------------------------------------------------------------
    for (int ic = 0; ic < nCentBins; ic++) {
        TGraphErrors *g_pur_cent_m1 = new TGraphErrors();
        TGraphErrors *g_pur_cent_m2 = new TGraphErrors();
        TGraphErrors *g_pur_cent_m2b = new TGraphErrors();
        TGraphErrors *g_pur_cent_mw = new TGraphErrors();
        g_pur_cent_m1->SetName(Form("g_purity_m1_cent%d", ic));
        g_pur_cent_m2->SetName(Form("g_purity_m2_cent%d", ic));
        g_pur_cent_m2b->SetName(Form("g_purity_m2b_cent%d", ic));
        g_pur_cent_mw->SetName(Form("g_purity_mw_cent%d", ic));

        set_branches(t_m1);
        for (Long64_t i = 0; i < t_m1->GetEntries(); i++) {
            t_m1->GetEntry(i);
            if (ic_tree != ic || !ok_tree) continue;
                double pt_center = 0.5 * (ptlo_tree + pthi_tree);
            double pt_half   = 0.5 * (pthi_tree - ptlo_tree);
            int np = g_pur_cent_m1->GetN();
            g_pur_cent_m1->SetPoint(np, pt_center, pur_tree);
            g_pur_cent_m1->SetPointError(np, pt_half, pur_err_tree);
        }

        set_branches(t_m2);
        for (Long64_t i = 0; i < t_m2->GetEntries(); i++) {
            t_m2->GetEntry(i);
            if (ic_tree != ic || !ok_tree) continue;
                if (pur_tree <= 0 || pur_tree > 1.2) continue;
            double pt_center = 0.5 * (ptlo_tree + pthi_tree);
            double pt_half   = 0.5 * (pthi_tree - ptlo_tree);
            int np = g_pur_cent_m2->GetN();
            g_pur_cent_m2->SetPoint(np, pt_center, pur_tree);
            g_pur_cent_m2->SetPointError(np, pt_half, pur_err_tree);
        }

        if (t_m2b) {
            set_branches(t_m2b);
            for (Long64_t i = 0; i < t_m2b->GetEntries(); i++) {
                t_m2b->GetEntry(i);
                if (ic_tree != ic || !ok_tree) continue;
                        if (pur_tree <= 0 || pur_tree > 1.2) continue;
                double pt_center = 0.5 * (ptlo_tree + pthi_tree);
                double pt_half   = 0.5 * (pthi_tree - ptlo_tree);
                int np = g_pur_cent_m2b->GetN();
                g_pur_cent_m2b->SetPoint(np, pt_center, pur_tree);
                g_pur_cent_m2b->SetPointError(np, pt_half, pur_err_tree);
            }
        }

        if (t_mw) {
            set_branches(t_mw);
            for (Long64_t i = 0; i < t_mw->GetEntries(); i++) {
                t_mw->GetEntry(i);
                if (ic_tree != ic || !ok_tree) continue;
                        if (pur_tree <= 0 || pur_tree > 1.2) continue;
                double pt_center = 0.5 * (ptlo_tree + pthi_tree);
                double pt_half   = 0.5 * (pthi_tree - ptlo_tree);
                double pur_err_stat = compute_window_pur_err(ipt_tree, ic_tree, pur_tree);
                int np = g_pur_cent_mw->GetN();
                g_pur_cent_mw->SetPoint(np, pt_center, pur_tree);
                g_pur_cent_mw->SetPointError(np, pt_half, pur_err_stat);
            }
        }

        TCanvas *c_pur_cent = new TCanvas(Form("c_purity_vs_pt_cent%d", ic), "", 700, 600);
        c_pur_cent->SetLeftMargin(0.14); c_pur_cent->SetBottomMargin(0.14);
        c_pur_cent->SetRightMargin(0.05); c_pur_cent->SetTopMargin(0.06);
        c_pur_cent->SetTicks(1,1);

        TH1D *hdummy_cent = new TH1D(Form("hdummy_pur_cent%d", ic), "", 1, 15, 60);
        hdummy_cent->GetYaxis()->SetRangeUser(0, 1.2);
        hdummy_cent->GetXaxis()->SetTitle("Calib. jet p_{T} (GeV)");
        hdummy_cent->GetYaxis()->SetTitle(Form("Purity (%s)", CorrTimingCutLabel().c_str()));
        hdummy_cent->GetXaxis()->SetTitleSize(0.05); hdummy_cent->GetXaxis()->SetLabelSize(0.04);
        hdummy_cent->GetYaxis()->SetTitleSize(0.05); hdummy_cent->GetYaxis()->SetLabelSize(0.04);
        hdummy_cent->GetXaxis()->SetTitleOffset(1.1); hdummy_cent->GetYaxis()->SetTitleOffset(1.3);
        hdummy_cent->Draw();

        TLine *lunit_cent = new TLine(15, 1, 60, 1);
        lunit_cent->SetLineStyle(2); lunit_cent->SetLineColor(kGray+1); lunit_cent->Draw();

        if (windowOnly) {
            g_pur_cent_mw->SetMarkerStyle(kFullCircle); g_pur_cent_mw->SetMarkerSize(1.2);
            g_pur_cent_mw->SetMarkerColor(kRed+1); g_pur_cent_mw->SetLineColor(kRed+1); g_pur_cent_mw->SetLineWidth(2);
            if (g_pur_cent_mw->GetN() > 0) g_pur_cent_mw->Draw("PZ same");
        } else {
            g_pur_cent_m1->SetMarkerStyle(20); g_pur_cent_m1->SetMarkerSize(1.0);
            g_pur_cent_m1->SetMarkerColor(kRed+1); g_pur_cent_m1->SetLineColor(kRed+1); g_pur_cent_m1->SetLineWidth(2);

            g_pur_cent_m2->SetMarkerStyle(21); g_pur_cent_m2->SetMarkerSize(1.0);
            g_pur_cent_m2->SetMarkerColor(kBlue+1); g_pur_cent_m2->SetLineColor(kBlue+1); g_pur_cent_m2->SetLineWidth(2);

            g_pur_cent_m2b->SetMarkerStyle(33); g_pur_cent_m2b->SetMarkerSize(1.4);
            g_pur_cent_m2b->SetMarkerColor(kGreen+2); g_pur_cent_m2b->SetLineColor(kGreen+2); g_pur_cent_m2b->SetLineWidth(2);

            g_pur_cent_mw->SetMarkerStyle(34); g_pur_cent_mw->SetMarkerSize(1.4);
            g_pur_cent_mw->SetMarkerColor(kMagenta+2); g_pur_cent_mw->SetLineColor(kMagenta+2); g_pur_cent_mw->SetLineWidth(2);

            g_pur_cent_m1->Draw("PZ same");
            g_pur_cent_m2->Draw("PZ same");
            if (g_pur_cent_m2b->GetN() > 0) g_pur_cent_m2b->Draw("PZ same");
            if (g_pur_cent_mw->GetN() > 0) g_pur_cent_mw->Draw("PZ same");

            TLegend *leg_pur_cent = new TLegend(0.18, 0.14, 0.67, 0.36);
            leg_pur_cent->SetBorderSize(0); leg_pur_cent->SetFillStyle(0); leg_pur_cent->SetTextSize(0.04);
            leg_pur_cent->AddEntry(g_pur_cent_m1, "Method 1 (per p_{T}/cent template)", "pe");
            leg_pur_cent->AddEntry(g_pur_cent_m2, "Method 2 (global template, #chi^{2})", "pe");
            if (g_pur_cent_m2b->GetN() > 0) leg_pur_cent->AddEntry(g_pur_cent_m2b, "Method 2b (coarse p_{T}+cent template)", "pe");
            if (g_pur_cent_mw->GetN() > 0) leg_pur_cent->AddEntry(g_pur_cent_mw, "Window method (|t| < 2 ns)", "pe");
            leg_pur_cent->Draw();
        }

        drawText("#bf{#it{sPHENIX}} Internal", xpos, ypos, 1, 21);
        drawText("O+O #sqrt{s_{NN}} = 200 GeV", xpos, ypos - ydiff, 1, 21);
        drawText("Jet 12 GeV + MBD N&S>=1", xpos, ypos - 2 * ydiff, 1, 14);
        drawText(cent_label[ic].c_str(), xpos, ypos - 3 * ydiff, 1, 14);

        const std::string cent_suffix = windowOnly ? "_subtrac" : "";
        c_pur_cent->SaveAs(Form("%s/c_purity_vs_pt%s_cent%d.pdf", plot_dir.c_str(), cent_suffix.c_str(), ic));
    }

    fhist->Close();
    ffit->Close();
    std::cout << "Done. Plots saved to " << plot_dir << "/\n";
}
