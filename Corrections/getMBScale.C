// Draw and save the MB calo-scale and MBD-charge-scale scan / ratio-fit products.
// Run from HistMaker/:
//   root -l getMBScale.C

#include "TCanvas.h"
#include "TF1.h"
#include "TFile.h"
#include "TGraph.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TLine.h"
#include "TNamed.h"
#include "TPad.h"
#include "TParameter.h"
#include "TStyle.h"
#include "TSystem.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <string>
#include <vector>
#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"

namespace
{
    double last_nonzero_high_edge(const TH1D *hist)
    {
        if (!hist) return -std::numeric_limits<double>::infinity();
        for (int ib = hist->GetNbinsX(); ib >= 1; --ib) {
            if (hist->GetBinContent(ib) > 0.) return hist->GetBinLowEdge(ib + 1);
        }
        return -std::numeric_limits<double>::infinity();
    }

    int choose_best_with_tail_support(const std::vector<double> &chi2_vals,
                                      const std::vector<double> &tail_hi_vals,
                                      double required_tail_hi)
    {
        int best_idx = -1;
        double best_chi2 = std::numeric_limits<double>::infinity();
        for (int is = 0; is < (int)chi2_vals.size(); ++is) {
            if (tail_hi_vals[is] < required_tail_hi) continue;
            if (chi2_vals[is] < best_chi2) {
                best_chi2 = chi2_vals[is];
                best_idx = is;
            }
        }
        if (best_idx >= 0) return best_idx;

        double best_tail_hi = -std::numeric_limits<double>::infinity();
        for (int is = 0; is < (int)chi2_vals.size(); ++is) {
            if (tail_hi_vals[is] > best_tail_hi ||
                (tail_hi_vals[is] == best_tail_hi && chi2_vals[is] < best_chi2)) {
                best_tail_hi = tail_hi_vals[is];
                best_chi2 = chi2_vals[is];
                best_idx = is;
            }
        }
        return best_idx < 0 ? 0 : best_idx;
    }

    bool fit_is_positive(TF1 *fit, double lo, double hi)
    {
        for (double x = lo; x <= hi + 1.e-6; x += 5.) {
            if (fit->Eval(x) <= 0.) return false;
        }
        return true;
    }

    TF1 *choose_best_ratio_fit(TH1D *ratio, double fit_lo, double fit_hi, double use_lo,
                               const char *name, std::string &best_label)
    {
        std::vector<std::pair<std::string, TF1 *>> candidates = {
            {"expo", new TF1(Form("%s_expo", name), "expo(0)", fit_lo, fit_hi)},
            {"pol3", new TF1(Form("%s_pol3", name), "pol3", fit_lo, fit_hi)},
            {"pol4", new TF1(Form("%s_pol4", name), "pol4", fit_lo, fit_hi)},
            {"pol5", new TF1(Form("%s_pol5", name), "pol5", fit_lo, fit_hi)}
        };

        TF1 *best = nullptr;
        double best_chi2_ndf = std::numeric_limits<double>::infinity();
        best_label = "none";

        for (auto &candidate : candidates) {
            TF1 *fit = candidate.second;
            ratio->Fit(fit, "RQ0");
            const int ndf = fit->GetNDF();
            const double chi2 = fit->GetChisquare();
            const double chi2_ndf = (ndf > 0) ? chi2 / ndf : std::numeric_limits<double>::infinity();
            const bool positive = fit_is_positive(fit, use_lo, fit_hi);
            std::cout << "  calo ratio fit " << candidate.first
                      << ": chi2=" << chi2 << " ndf=" << ndf
                      << " chi2/ndf=" << chi2_ndf
                      << " positive(" << use_lo << "-" << fit_hi << ")=" << positive << std::endl;

            if (positive && std::isfinite(chi2_ndf) && chi2_ndf < best_chi2_ndf) {
                best_chi2_ndf = chi2_ndf;
                best = fit;
                best_label = candidate.first;
            }
        }

        if (!best) {
            best = candidates.front().second;
            best_label = candidates.front().first;
        }
        TF1 *best_clone = (TF1 *)best->Clone(name);
        best_clone->SetRange(fit_lo, fit_hi);

        for (auto &candidate : candidates) {
            if (candidate.second != best) delete candidate.second;
        }
        return best_clone;
    }
}


void getMBScale()
{
    gStyle->SetOptStat(0);
    const char *out_dir = "../Corrections";
    const char *plot_dir = "../Corrections/plots_mb_scale";
    gSystem->mkdir(plot_dir, true);

    TFile *fd = TFile::Open("../HistMaker/histmb_isMC0.root");
    TFile *fm = TFile::Open("../HistMaker/histmb_isMC1.root");
    if (!fd || fd->IsZombie()) { std::cerr << "Error: cannot open histmb_isMC0.root" << std::endl; return; }
    if (!fm || fm->IsZombie()) { std::cerr << "Error: cannot open histmb_isMC1.root" << std::endl; return; }

    const std::vector<double> scales = {
        1.00, 1.02, 1.04, 1.06, 1.08, 1.10, 1.12, 1.14, 1.16, 1.18,
        1.20, 1.22, 1.24, 1.26, 1.28, 1.30, 1.35, 1.40, 1.45, 1.50,
        1.55, 1.60, 1.65, 1.70, 1.80, 1.90, 2.00
    };
    const int nscales = (int)scales.size();
    const int idx_13 = 15;  // x1.30

    const double sphenixposx = 0.61, sphenixposy = 0.87, sphenix_ydiff = 0.07;
    const double xpos = 0.61, ypos = 0.73, ydiff = 0.06;

    // ════════════════════════════════════════════════════════════════════════
    //  1.  TOTAL CALO ET SCALE
    // ════════════════════════════════════════════════════════════════════════
    {
        const double scan_lo      = 50.;
        const double scan_hi      = 220.;
        const double ratio_fit_lo = 150.;
        const double ratio_fit_hi = 280.;
        const double ratio_fit_switch = 180.;
        const double ratio_draw_hi = 300.;

        TH1D *hd_totalcalo_et = (TH1D *)fd->Get("h_totalcalo_et_mbd_charge_sum_lt200");
        if (!hd_totalcalo_et) {
            std::cerr << "Error: missing h_totalcalo_et_mbd_charge_sum_lt200 in data file. "
                      << "Rerun MakeBasicHistsMB.cpp to build the ET-scan inputs with MBD charge sum < 200."
                      << std::endl;
            return;
        }

        std::vector<TH1D *> hm_scaled(nscales, nullptr);
        for (int is = 0; is < nscales; ++is) {
            hm_scaled[is] = (TH1D *)fm->Get(Form("h_totalcalo_et_scale_%d_mbd_charge_sum_lt200", is));
            if (!hm_scaled[is]) {
                std::cerr << "Error: missing " << Form("h_totalcalo_et_scale_%d_mbd_charge_sum_lt200", is)
                          << " in MC file. Rerun MakeBasicHistsMB.cpp to build the ET-scan inputs with MBD charge sum < 200." << std::endl;
                return;
            }
        }

        TH1D *hd_ref = (TH1D *)hd_totalcalo_et->Clone("hd_ref_calo");
        hd_ref->SetDirectory(nullptr);
        hd_ref->GetXaxis()->SetTitle("Total Calo E_{T} [GeV]");
        if (hd_ref->Integral() > 0) hd_ref->Scale(1. / hd_ref->Integral());

        std::vector<double> chi2_vals(nscales, 0.);
        std::vector<double> tail_hi_vals(nscales, 0.);
        int bin_lo = hd_ref->FindBin(scan_lo);
        int bin_hi = hd_ref->FindBin(scan_hi);
        for (int is = 0; is < nscales; ++is) {
            TH1D *hm_tmp = (TH1D *)hm_scaled[is]->Clone(Form("hm_tmp_%d", is));
            hm_tmp->SetDirectory(nullptr);
            if (hm_tmp->Integral() > 0) hm_tmp->Scale(1. / hm_tmp->Integral());
            double chi2 = 0.;
            for (int ib = bin_lo; ib <= bin_hi; ++ib) {
                double d = hd_ref->GetBinContent(ib);
                double m = hm_tmp->GetBinContent(ib);
                double derr = hd_ref->GetBinError(ib);
                if (derr > 0 && (m > 0 || d > 0)) chi2 += (d - m) * (d - m) / (derr * derr);
            }
            chi2_vals[is] = chi2;
            tail_hi_vals[is] = last_nonzero_high_edge(hm_tmp);
            delete hm_tmp;
        }

        int best_idx = 0;
        double best_chi2 = chi2_vals[0];
        for (int is = 1; is < nscales; ++is) {
            if (chi2_vals[is] < best_chi2) {
                best_chi2 = chi2_vals[is];
                best_idx = is;
            }
        }
        std::cout << "Best calo ET scale factor: x" << scales[best_idx]
                  << "  chi2=" << best_chi2
                  << "  MC tail high edge=" << tail_hi_vals[best_idx] << " GeV" << std::endl;

        TGraph *g_chi2 = new TGraph(nscales);
        g_chi2->SetName("g_chi2_calo_scale");
        g_chi2->SetTitle("");
        for (int is = 0; is < nscales; ++is) g_chi2->SetPoint(is, scales[is], chi2_vals[is]);

        TCanvas *c_chi2 = new TCanvas("c_chi2_calo_scale", "", 600, 500);
        c_chi2->SetTicks(1, 1);
        c_chi2->SetLeftMargin(0.13); c_chi2->SetRightMargin(0.05);
        c_chi2->SetTopMargin(0.05);  c_chi2->SetBottomMargin(0.10);
        g_chi2->SetMarkerStyle(kFullCircle); g_chi2->SetMarkerColor(kBlack);
        g_chi2->SetLineColor(kBlack); g_chi2->SetLineWidth(2);
        g_chi2->Draw("APL");
        g_chi2->GetXaxis()->SetTitle("Calo E_{T} scale factor x");
        g_chi2->GetYaxis()->SetTitle(Form("#chi^{2} (%.0f-%.0f GeV)", scan_lo, scan_hi));
        g_chi2->GetXaxis()->CenterTitle(); g_chi2->GetYaxis()->CenterTitle();
        drawText("#bf{#it{sPHENIX}} Internal", sphenixposx, sphenixposy, 1, 21);
        drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx, sphenixposy - sphenix_ydiff, 1, 21);
        drawText(Form("Best: x = %.2f", scales[best_idx]), xpos, ypos, 1, 16);
        drawText(Form("MC tail: %.0f GeV", tail_hi_vals[best_idx]), xpos, ypos - ydiff, 1, 16);
        c_chi2->SaveAs(Form("%s/c_chi2_calo_scale.pdf", plot_dir));

        const int idx_above_best = std::min(best_idx + 1, nscales - 1);
        TH1D *hm_raw   = (TH1D *)hm_scaled[0]->Clone("hm_raw_calo");
        TH1D *hm_13    = (TH1D *)hm_scaled[idx_13]->Clone("hm_13_calo");
        TH1D *hm_above = (TH1D *)hm_scaled[idx_above_best]->Clone("hm_above_best_calo");
        TH1D *hm_best  = (TH1D *)hm_scaled[best_idx]->Clone("hm_best_calo");
        hm_raw->SetDirectory(nullptr);   hm_13->SetDirectory(nullptr);
        hm_above->SetDirectory(nullptr); hm_best->SetDirectory(nullptr);

        if (hm_raw->Integral()   > 0) hm_raw->Scale(1. / hm_raw->Integral());
        if (hm_13->Integral()    > 0) hm_13->Scale(1. / hm_13->Integral());
        if (hm_above->Integral() > 0) hm_above->Scale(1. / hm_above->Integral());
        if (hm_best->Integral()  > 0) hm_best->Scale(1. / hm_best->Integral());

        hd_ref->SetTitle(""); hm_raw->SetTitle(""); hm_13->SetTitle(""); hm_above->SetTitle(""); hm_best->SetTitle("");
        hd_ref->SetMarkerStyle(kFullCircle); hd_ref->SetMarkerColor(kBlack);       hd_ref->SetLineColor(kBlack);       hd_ref->SetLineWidth(2);
        hm_raw->SetMarkerStyle(kOpenCircle); hm_raw->SetMarkerColor(kAzure+1);     hm_raw->SetLineColor(kAzure+1);     hm_raw->SetLineWidth(2);
        hm_13->SetMarkerStyle(kOpenCircle);  hm_13->SetMarkerColor(kOrange+1);     hm_13->SetLineColor(kOrange+1);     hm_13->SetLineWidth(2); hm_13->SetLineStyle(2);
        hm_above->SetMarkerStyle(kOpenCircle); hm_above->SetMarkerColor(kGreen+2); hm_above->SetLineColor(kGreen+2);   hm_above->SetLineWidth(2); hm_above->SetLineStyle(2);
        hm_best->SetMarkerStyle(kOpenSquare); hm_best->SetMarkerColor(kRed+1);     hm_best->SetLineColor(kRed+1);      hm_best->SetLineWidth(2);

        TH1D *r_raw   = (TH1D *)hd_ref->Clone("r_raw_calo");
        TH1D *r_13    = (TH1D *)hd_ref->Clone("r_13_calo");
        TH1D *r_above = (TH1D *)hd_ref->Clone("r_above_best_calo");
        TH1D *r_best  = (TH1D *)hd_ref->Clone("r_best_calo");
        r_raw->SetDirectory(nullptr);   r_13->SetDirectory(nullptr);
        r_above->SetDirectory(nullptr); r_best->SetDirectory(nullptr);
        r_raw->Divide(hm_raw);
        r_13->Divide(hm_13);
        r_above->Divide(hm_above);
        r_best->Divide(hm_best);

        std::string best_fit_label;
        TF1 *f_ratio_best = choose_best_ratio_fit(r_best, ratio_fit_lo, ratio_fit_hi, ratio_fit_switch,
                                                  "f_ratio_best", best_fit_label);
        f_ratio_best->SetLineColor(kMagenta + 2);
        f_ratio_best->SetLineWidth(3);
        std::cout << "Best calo ratio fit model: " << best_fit_label << std::endl;

        TCanvas *c_comp = new TCanvas("c_calo_scale_comp", "", 600, 700);
        TPad *pad1 = new TPad("pad1", "", 0., 0.30, 1., 1.);
        TPad *pad2 = new TPad("pad2", "", 0., 0.,   1., 0.30);
        pad1->SetBottomMargin(0.02); pad1->SetTopMargin(0.06);
        pad1->SetLeftMargin(0.13);   pad1->SetRightMargin(0.05);
        pad2->SetTopMargin(0.02);    pad2->SetBottomMargin(0.30);
        pad2->SetLeftMargin(0.13);   pad2->SetRightMargin(0.05);
        pad1->SetLogy(); pad1->SetTicks(1, 1); pad2->SetTicks(1, 1);
        pad1->Draw(); pad2->Draw();

        pad1->cd();
        hd_ref->GetXaxis()->SetLabelSize(0);
        hd_ref->GetYaxis()->SetTitle("Normalized counts");
        hd_ref->GetYaxis()->CenterTitle();
        hd_ref->Draw("Hist");
        hm_raw->Draw("Hist same");
        //hm_13->Draw("Hist same");
        hm_above->Draw("Hist same");
        hm_best->Draw("Hist same");
        TLegend *leg = new TLegend(0.55, 0.28, 0.93, 0.55);
        leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.038);
        leg->AddEntry(hd_ref,  "Data", "l");
        leg->AddEntry(hm_raw,  "MC (x1.00)", "l");
        //leg->AddEntry(hm_13,   "MC (x1.30)", "l");
        leg->AddEntry(hm_above, Form("MC (x%.2f)", scales[idx_above_best]), "l");
        leg->AddEntry(hm_best, Form("MC (x%.2f, best)", scales[best_idx]), "l");
        leg->Draw();
        drawText("#bf{#it{sPHENIX}} Internal", sphenixposx, sphenixposy, 1, 21);
        drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx, sphenixposy - sphenix_ydiff, 1, 21);
        drawText("|v_{z}| < 60 cm", xpos, ypos, 1, 16);
        drawText("MBD N_{hit}^{N&S} #geq 1", xpos, ypos - ydiff, 1, 16);
        drawText("MBD charge sum < 200", xpos, ypos - 2. * ydiff, 1, 16);

        pad2->cd();
        r_raw->SetTitle("");
        r_raw->GetXaxis()->SetTitle("Total Calo E_{T} [GeV]");
        r_raw->GetYaxis()->SetTitle("Data/MC");
        r_raw->GetXaxis()->CenterTitle(); r_raw->GetYaxis()->CenterTitle();
        r_raw->GetYaxis()->SetRangeUser(0., 2.);
        r_raw->GetXaxis()->SetTitleSize(0.11); r_raw->GetXaxis()->SetLabelSize(0.09);
        r_raw->GetYaxis()->SetTitleSize(0.10); r_raw->GetYaxis()->SetLabelSize(0.09);
        r_raw->GetYaxis()->SetTitleOffset(0.55); r_raw->GetYaxis()->SetNdivisions(504);
        r_raw->SetMarkerStyle(kOpenCircle);  r_raw->SetMarkerColor(kAzure+1);  r_raw->SetLineColor(kAzure+1);  r_raw->SetLineWidth(2);
        r_13->SetMarkerStyle(kOpenCircle);   r_13->SetMarkerColor(kOrange+1);  r_13->SetLineColor(kOrange+1);  r_13->SetLineWidth(2); r_13->SetLineStyle(2);
        r_above->SetMarkerStyle(kOpenCircle); r_above->SetMarkerColor(kGreen+2); r_above->SetLineColor(kGreen+2); r_above->SetLineWidth(2); r_above->SetLineStyle(2);
        r_best->SetMarkerStyle(kOpenSquare); r_best->SetMarkerColor(kRed+1);   r_best->SetLineColor(kRed+1);   r_best->SetLineWidth(2);
        r_raw->Draw("Hist");
        r_13->Draw("Hist same");
        r_above->Draw("Hist same");
        r_best->Draw("Hist same");
        f_ratio_best->SetRange(ratio_fit_lo, ratio_draw_hi);
        //f_ratio_best->Draw("same");
        TLine *line = new TLine(r_raw->GetXaxis()->GetXmin(), 1., r_raw->GetXaxis()->GetXmax(), 1.);
        line->SetLineStyle(2); line->SetLineColor(kGray+1); line->Draw();
        c_comp->SaveAs(Form("%s/c_calo_scale_comp.pdf", plot_dir));

        TFile *fout = new TFile(Form("%s/mb_calo_scale_fit.root", out_dir), "RECREATE");
        hd_ref->Write(); hm_raw->Write(); hm_13->Write(); hm_above->Write(); hm_best->Write();
        r_raw->Write(); r_13->Write(); r_above->Write(); r_best->Write();
        g_chi2->Write(); f_ratio_best->Write(); c_chi2->Write(); c_comp->Write();
        TNamed("ratio_fit_best_model", best_fit_label.c_str()).Write();
        TParameter<int>   ("best_scale_index", best_idx).Write();
        TParameter<int>   ("above_best_scale_index", idx_above_best).Write();
        TParameter<double>("best_scale_value", scales[best_idx]).Write();
        TParameter<double>("above_best_scale_value", scales[idx_above_best]).Write();
        TParameter<double>("best_scale_chi2",  best_chi2).Write();
        TParameter<double>("best_scale_tail_hi", tail_hi_vals[best_idx]).Write();
        TParameter<double>("scan_lo",          scan_lo).Write();
        TParameter<double>("scan_hi",          scan_hi).Write();
        TParameter<double>("ratio_fit_lo",     ratio_fit_lo).Write();
        TParameter<double>("ratio_fit_hi",     ratio_fit_hi).Write();
        TParameter<double>("ratio_fit_switch", ratio_fit_switch).Write();
        TParameter<double>("ratio_draw_hi",    ratio_draw_hi).Write();
        fout->Close();
        std::cout << "Saved calo ET scale fit products to " << out_dir << "/mb_calo_scale_fit.root" << std::endl;
    }

    // ════════════════════════════════════════════════════════════════════════
    //  2.  MBD CHARGE SUM SCALE
    // ════════════════════════════════════════════════════════════════════════
    {
        const double scan_lo = 20.;
        const double scan_hi = 250.;

        TH1D *hd_mbd_charge_sum = (TH1D *)fd->Get("h_mbd_charge_sum");
        if (!hd_mbd_charge_sum) { std::cerr << "Error: missing h_mbd_charge_sum in data file" << std::endl; return; }

        std::vector<TH1D *> hm_scaled(nscales, nullptr);
        for (int is = 0; is < nscales; ++is) {
            hm_scaled[is] = (TH1D *)fm->Get(Form("h_mbd_charge_sum_scale_%d", is));
            if (!hm_scaled[is]) {
                std::cerr << "Error: missing " << Form("h_mbd_charge_sum_scale_%d", is)
                          << " in MC file. Rerun MakeBasicHistsMB.cpp after changing the scale list." << std::endl;
                return;
            }
        }

        TH1D *hd_ref = (TH1D *)hd_mbd_charge_sum->Clone("hd_ref_mbd");
        hd_ref->SetDirectory(nullptr);
        hd_ref->GetXaxis()->SetTitle("MBD charge sum");
        if (hd_ref->Integral() > 0) hd_ref->Scale(1. / hd_ref->Integral());

        std::vector<double> chi2_vals(nscales, 0.);
        int bin_lo = hd_ref->FindBin(scan_lo);
        int bin_hi = hd_ref->FindBin(scan_hi);
        for (int is = 0; is < nscales; ++is) {
            TH1D *hm_tmp = (TH1D *)hm_scaled[is]->Clone(Form("hm_mbd_tmp_%d", is));
            hm_tmp->SetDirectory(nullptr);
            if (hm_tmp->Integral() > 0) hm_tmp->Scale(1. / hm_tmp->Integral());
            double chi2 = 0.;
            for (int ib = bin_lo; ib <= bin_hi; ++ib) {
                double d    = hd_ref->GetBinContent(ib);
                double m    = hm_tmp->GetBinContent(ib);
                double derr = hd_ref->GetBinError(ib);
                if (m > 0 && derr > 0) chi2 += (d - m) * (d - m) / (derr * derr);
            }
            chi2_vals[is] = chi2;
            delete hm_tmp;
        }

        int best_idx = 0;
        double best_chi2 = chi2_vals[0];
        for (int is = 1; is < nscales; ++is) {
            if (chi2_vals[is] < best_chi2) { best_chi2 = chi2_vals[is]; best_idx = is; }
        }
        std::cout << "Best MBD charge sum scale factor: x" << scales[best_idx] << "  chi2=" << best_chi2 << std::endl;

        TGraph *g_chi2 = new TGraph(nscales);
        g_chi2->SetName("g_chi2_mbd_scale");
        g_chi2->SetTitle("");
        for (int is = 0; is < nscales; ++is) g_chi2->SetPoint(is, scales[is], chi2_vals[is]);

        TCanvas *c_chi2 = new TCanvas("c_chi2_mbd_scale", "", 600, 500);
        c_chi2->SetTicks(1, 1);
        c_chi2->SetLeftMargin(0.13); c_chi2->SetRightMargin(0.05);
        c_chi2->SetTopMargin(0.05);  c_chi2->SetBottomMargin(0.10);
        g_chi2->SetMarkerStyle(kFullCircle); g_chi2->SetMarkerColor(kBlack);
        g_chi2->SetLineColor(kBlack); g_chi2->SetLineWidth(2);
        g_chi2->Draw("APL");
        g_chi2->GetXaxis()->SetTitle("MBD charge sum scale factor x");
        g_chi2->GetYaxis()->SetTitle(Form("#chi^{2} (%.0f-%.0f)", scan_lo, scan_hi));
        g_chi2->GetXaxis()->CenterTitle(); g_chi2->GetYaxis()->CenterTitle();
        drawText("#bf{#it{sPHENIX}} Internal", sphenixposx, sphenixposy, 1, 21);
        drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx, sphenixposy - sphenix_ydiff, 1, 21);
        drawText(Form("Best: x = %.2f", scales[best_idx]), xpos, ypos, 1, 16);
        c_chi2->SaveAs(Form("%s/c_chi2_mbd_scale.pdf", plot_dir));

        const int idx_12 = 10, idx_15 = 19;  // x1.20, x1.50
        TH1D *hm_raw  = (TH1D *)hm_scaled[0]->Clone("hm_raw_mbd");
        TH1D *hm_12   = (TH1D *)hm_scaled[idx_12]->Clone("hm_12_mbd");
        TH1D *hm_15   = (TH1D *)hm_scaled[idx_15]->Clone("hm_15_mbd");
        TH1D *hm_best = (TH1D *)hm_scaled[best_idx]->Clone("hm_best_mbd");
        hm_raw->SetDirectory(nullptr); hm_12->SetDirectory(nullptr);
        hm_15->SetDirectory(nullptr);  hm_best->SetDirectory(nullptr);

        if (hm_raw->Integral()  > 0) hm_raw->Scale(1. / hm_raw->Integral());
        if (hm_12->Integral()   > 0) hm_12->Scale(1. / hm_12->Integral());
        if (hm_15->Integral()   > 0) hm_15->Scale(1. / hm_15->Integral());
        if (hm_best->Integral() > 0) hm_best->Scale(1. / hm_best->Integral());

        hd_ref->SetTitle(""); hm_raw->SetTitle(""); hm_12->SetTitle(""); hm_15->SetTitle(""); hm_best->SetTitle("");
        hd_ref->SetMarkerStyle(kFullCircle);  hd_ref->SetMarkerColor(kBlack);    hd_ref->SetLineColor(kBlack);    hd_ref->SetLineWidth(2);
        hm_raw->SetMarkerStyle(kOpenCircle);  hm_raw->SetMarkerColor(kAzure+1);  hm_raw->SetLineColor(kAzure+1);  hm_raw->SetLineWidth(2);
        hm_12->SetMarkerStyle(kOpenCircle);   hm_12->SetMarkerColor(kGreen+2);   hm_12->SetLineColor(kGreen+2);   hm_12->SetLineWidth(2); hm_12->SetLineStyle(2);
        hm_15->SetMarkerStyle(kOpenCircle);   hm_15->SetMarkerColor(kOrange+1);  hm_15->SetLineColor(kOrange+1);  hm_15->SetLineWidth(2); hm_15->SetLineStyle(2);
        hm_best->SetMarkerStyle(kOpenSquare); hm_best->SetMarkerColor(kRed+1);   hm_best->SetLineColor(kRed+1);   hm_best->SetLineWidth(2);

        TH1D *r_raw  = (TH1D *)hd_ref->Clone("r_mbd_raw");
        TH1D *r_12   = (TH1D *)hd_ref->Clone("r_mbd_12");
        TH1D *r_15   = (TH1D *)hd_ref->Clone("r_mbd_15");
        TH1D *r_best = (TH1D *)hd_ref->Clone("r_mbd_best");
        r_raw->SetDirectory(nullptr); r_12->SetDirectory(nullptr);
        r_15->SetDirectory(nullptr);  r_best->SetDirectory(nullptr);
        r_raw->Divide(hm_raw); r_12->Divide(hm_12);
        r_15->Divide(hm_15);   r_best->Divide(hm_best);

        TCanvas *c_comp = new TCanvas("c_mbd_scale_comp", "", 600, 700);
        TPad *pad1 = new TPad("pad1_mbd", "", 0., 0.30, 1., 1.);
        TPad *pad2 = new TPad("pad2_mbd", "", 0., 0.,   1., 0.30);
        pad1->SetBottomMargin(0.02); pad1->SetTopMargin(0.06);
        pad1->SetLeftMargin(0.13);   pad1->SetRightMargin(0.05);
        pad2->SetTopMargin(0.02);    pad2->SetBottomMargin(0.30);
        pad2->SetLeftMargin(0.13);   pad2->SetRightMargin(0.05);
        pad1->SetLogy(); pad1->SetTicks(1, 1); pad2->SetTicks(1, 1);
        pad1->Draw(); pad2->Draw();

        pad1->cd();
        hd_ref->GetXaxis()->SetLabelSize(0);
        hd_ref->GetYaxis()->SetTitle("Normalized counts");
        hd_ref->GetYaxis()->CenterTitle();
        hd_ref->Draw("Hist");
        hm_raw->Draw("Hist same"); hm_12->Draw("Hist same");
        hm_15->Draw("Hist same"); hm_best->Draw("Hist same");
        TLegend *leg = new TLegend(0.55, 0.28, 0.93, 0.55);
        leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.038);
        leg->AddEntry(hd_ref,  "Data", "l");
        leg->AddEntry(hm_raw,  "MC (x1.00)", "l");
        leg->AddEntry(hm_12,   "MC (x1.20)", "l");
        leg->AddEntry(hm_15,   "MC (x1.50)", "l");
        leg->AddEntry(hm_best, Form("MC (x%.2f, best)", scales[best_idx]), "l");
        leg->Draw();
        drawText("#bf{#it{sPHENIX}} Internal", sphenixposx, sphenixposy, 1, 21);
        drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx, sphenixposy - sphenix_ydiff, 1, 21);
        drawText("|v_{z}| < 60 cm", xpos, ypos, 1, 16);
        drawText("MBD N_{hit}^{N&S} #geq 1", xpos, ypos - ydiff, 1, 16);

        pad2->cd();
        r_raw->SetTitle("");
        r_raw->GetXaxis()->SetTitle("MBD charge sum");
        r_raw->GetYaxis()->SetTitle("Data/MC");
        r_raw->GetXaxis()->CenterTitle(); r_raw->GetYaxis()->CenterTitle();
        r_raw->GetYaxis()->SetRangeUser(0., 2.);
        r_raw->GetXaxis()->SetTitleSize(0.11); r_raw->GetXaxis()->SetLabelSize(0.09);
        r_raw->GetYaxis()->SetTitleSize(0.10); r_raw->GetYaxis()->SetLabelSize(0.09);
        r_raw->GetYaxis()->SetTitleOffset(0.55); r_raw->GetYaxis()->SetNdivisions(504);
        r_raw->SetMarkerStyle(kOpenCircle);   r_raw->SetMarkerColor(kAzure+1);  r_raw->SetLineColor(kAzure+1);  r_raw->SetLineWidth(2);
        r_12->SetMarkerStyle(kOpenCircle);    r_12->SetMarkerColor(kGreen+2);   r_12->SetLineColor(kGreen+2);   r_12->SetLineWidth(2); r_12->SetLineStyle(2);
        r_15->SetMarkerStyle(kOpenCircle);    r_15->SetMarkerColor(kOrange+1);  r_15->SetLineColor(kOrange+1);  r_15->SetLineWidth(2); r_15->SetLineStyle(2);
        r_best->SetMarkerStyle(kOpenSquare);  r_best->SetMarkerColor(kRed+1);   r_best->SetLineColor(kRed+1);   r_best->SetLineWidth(2);
        r_raw->Draw("Hist"); r_12->Draw("Hist same");
        r_15->Draw("Hist same"); r_best->Draw("Hist same");
        TLine *line = new TLine(r_raw->GetXaxis()->GetXmin(), 1., r_raw->GetXaxis()->GetXmax(), 1.);
        line->SetLineStyle(2); line->SetLineColor(kGray+1); line->Draw();
        c_comp->SaveAs(Form("%s/c_mbd_scale_comp.pdf", plot_dir));

        TFile *fout = new TFile(Form("%s/mb_mbd_scale_fit.root", out_dir), "RECREATE");
        hd_ref->Write(); hm_raw->Write(); hm_12->Write(); hm_15->Write(); hm_best->Write();
        r_raw->Write(); r_12->Write(); r_15->Write(); r_best->Write();
        g_chi2->Write(); c_chi2->Write(); c_comp->Write();
        TParameter<int>   ("best_scale_index", best_idx).Write();
        TParameter<double>("best_scale_value", scales[best_idx]).Write();
        TParameter<double>("best_scale_chi2",  best_chi2).Write();
        TParameter<double>("scan_lo",          scan_lo).Write();
        TParameter<double>("scan_hi",          scan_hi).Write();
        fout->Close();
        std::cout << "Saved MBD charge sum scale fit products to " << out_dir << "/mb_mbd_scale_fit.root" << std::endl;
    }

    fd->Close();
    fm->Close();
    std::cout << "Saved scale plots to " << plot_dir << "/" << std::endl;
}
