#include <cmath>
#include <iostream>

#include "RooUnfoldBayes.h"
#include "RooUnfoldResponse.h"
#include "TCanvas.h"
#include "TFile.h"
#include "TGraphAsymmErrors.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TPad.h"
#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "../Headers/basicplotutils.h"

namespace
{
    constexpr double kLumiPP = 69.18246;
    constexpr double kEtaRange = 1.4;
    constexpr double kTimingEfficiency = 0.95;

    TH1D* build_default_cross_section(TFile* funfold, TH1D* hdata, const int iter)
    {
        TH1D* hpurity = (TH1D*) funfold->Get("h_purity");
        TH1D* hefficiency = (TH1D*) funfold->Get("h_efficiency");
        RooUnfoldResponse* response = (RooUnfoldResponse*) funfold->Get("response");
        if (!hpurity || !hefficiency || !response) return nullptr;

        TH1D* hinput = (TH1D*) hdata->Clone(Form("hinput_default_iter%d", iter));
        hinput->Multiply(hpurity);
        hinput->Scale(1.0 / kTimingEfficiency);
        hinput->SetDirectory(nullptr);

        RooUnfoldBayes unfold(response, hinput, iter);
        TH1D* hunfold = (TH1D*) unfold.Hunfold();
        hunfold->SetName(Form("h_unfold_default_iter%d", iter));
        hunfold->Divide(hefficiency);
        TH1ScaleByWidth(hunfold);
        hunfold->Scale(1.0 / (kLumiPP * kEtaRange));
        hunfold->SetDirectory(nullptr);

        delete hinput;
        return hunfold;
    }

    TH1D* build_fullresponse_cross_section(TFile* funfold, TH1D* hdata, const int iter)
    {
        RooUnfoldResponse* response = (RooUnfoldResponse*) funfold->Get("response");
        if (!response) return nullptr;

        // Full-response mode is defined to unfold the raw reco spectrum directly.
        TH1D* hinput = (TH1D*) hdata->Clone(Form("hinput_fullresponse_iter%d", iter));
        hinput->Scale(1.0 / kTimingEfficiency);
        hinput->SetDirectory(nullptr);

        RooUnfoldBayes unfold(response, hinput, iter);
        TH1D* hunfold = (TH1D*) unfold.Hunfold();
        hunfold->SetName(Form("h_unfold_fullresponse_iter%d", iter));
        // No external purity or efficiency correction should be applied here.
        TH1ScaleByWidth(hunfold);
        hunfold->Scale(1.0 / (kLumiPP * kEtaRange));
        hunfold->SetDirectory(nullptr);

        delete hinput;
        return hunfold;
    }

    TGraphErrors* make_ratio_to_reference(const TH1D* hnum, const TGraphAsymmErrors* gref, const char* name)
    {
        TGraphErrors* gratio = new TGraphErrors();
        gratio->SetName(name);

        int ip = 0;
        for (int i = 0; i < gref->GetN(); ++i) {
            double x = 0.0, yref = 0.0;
            gref->GetPoint(i, x, yref);
            if (yref <= 0.0) continue;

            const int ib = hnum->GetXaxis()->FindBin(x);
            if (ib < 1 || ib > hnum->GetNbinsX()) continue;

            const double ynum = hnum->GetBinContent(ib);
            const double enum_ = hnum->GetBinError(ib);
            const double ratio = ynum / yref;
            const double eratio = enum_ / yref;

            gratio->SetPoint(ip, x, ratio);
            gratio->SetPointError(ip, 0.0, eratio);
            ++ip;
        }

        return gratio;
    }

    void style_graph(TGraphErrors* g, const int color, const int marker)
    {
        g->SetMarkerColor(color);
        g->SetLineColor(color);
        g->SetLineWidth(2);
        g->SetMarkerStyle(marker);
        g->SetMarkerSize(1.2);
    }
}

void compare_final_spectra_pp(const int default_iter = 1, const int fullresponse_iter = 1)
{
    gStyle->SetOptStat(0);
    gStyle->SetEndErrorSize(0);

    TFile* fdefault = TFile::Open("../Unfolding/unfolding_output_pp.root", "READ");
    TFile* ffull = TFile::Open("../Unfolding/unfolding_output_pp_fullresponse.root", "READ");
    TFile* fdata = TFile::Open("../HistMaker/outhist_pp_jetpthist_r04.root", "READ");
    TFile* fref = TFile::Open("PPG09_output_final_spectrum_2026March.root", "READ");
    if (!fdefault || fdefault->IsZombie() || !ffull || ffull->IsZombie() || !fdata || fdata->IsZombie() || !fref || fref->IsZombie()) {
        std::cerr << "Failed to open one or more input files for pp final-spectrum comparison" << std::endl;
        return;
    }

    TH1D* hdata = (TH1D*) fdata->Get("h_jet04_pt_calib");
    TGraphAsymmErrors* gref = (TGraphAsymmErrors*) fref->Get("g_r04_sphenix_result");
    if (!hdata || !gref) {
        std::cerr << "Missing h_jet04_pt_calib or g_r04_sphenix_result" << std::endl;
        fref->Close();
        fdata->Close();
        ffull->Close();
        fdefault->Close();
        return;
    }

    TH1D* hdefault = build_default_cross_section(fdefault, hdata, default_iter);
    TH1D* hfull = build_fullresponse_cross_section(ffull, hdata, fullresponse_iter);
    if (!hdefault || !hfull) {
        std::cerr << "Failed to build default/fullresponse spectra" << std::endl;
        fref->Close();
        fdata->Close();
        ffull->Close();
        fdefault->Close();
        return;
    }

    TGraphErrors* gdefault = new TGraphErrors(hdefault);
    gdefault->SetName(Form("g_cross_section_default_iter%d", default_iter));
    style_graph(gdefault, kRed + 1, kFullCircle);

    TGraphErrors* gfull = new TGraphErrors(hfull);
    gfull->SetName(Form("g_cross_section_fullresponse_iter%d", fullresponse_iter));
    style_graph(gfull, kGreen + 2, kFullSquare);

    gref->SetMarkerColor(kBlue + 1);
    gref->SetLineColor(kBlue + 1);
    gref->SetLineWidth(2);
    gref->SetMarkerStyle(kOpenDiamond);
    gref->SetMarkerSize(1.2);

    double ref_xmin = 0.0;
    double ref_xmax = 0.0;
    if (gref->GetN() > 0) {
        double x_first = 0.0;
        double y_dummy = 0.0;
        double x_last = 0.0;
        gref->GetPoint(0, x_first, y_dummy);
        gref->GetPoint(gref->GetN() - 1, x_last, y_dummy);
        ref_xmin = x_first - gref->GetErrorXlow(0);
        ref_xmax = x_last + gref->GetErrorXhigh(gref->GetN() - 1);
    } else {
        ref_xmin = hdefault->GetXaxis()->GetXmin();
        ref_xmax = hdefault->GetXaxis()->GetXmax();
    }

    TGraphErrors* gratio_default = make_ratio_to_reference(hdefault, gref, Form("g_ratio_default_iter%d_over_ref", default_iter));
    TGraphErrors* gratio_full = make_ratio_to_reference(hfull, gref, Form("g_ratio_fullresponse_iter%d_over_ref", fullresponse_iter));
    style_graph(gratio_default, kRed + 1, kFullCircle);
    style_graph(gratio_full, kGreen + 2, kFullSquare);

    TFile* fout = TFile::Open(Form("compare_final_spectra_pp_defaultiter%d_fullresponseiter%d.root", default_iter, fullresponse_iter), "RECREATE");
    hdefault->Write(Form("h_cross_section_default_iter%d", default_iter));
    hfull->Write(Form("h_cross_section_fullresponse_iter%d", fullresponse_iter));
    gdefault->Write();
    gfull->Write();
    gref->Write("g_reference");
    gratio_default->Write();
    gratio_full->Write();

    TCanvas* c = new TCanvas(Form("c_compare_final_spectra_pp_defaultiter%d_fullresponseiter%d", default_iter, fullresponse_iter), "", 800, 820);
    TPad* pad1 = new TPad("pad1", "", 0.0, 0.33, 1.0, 1.0);
    TPad* pad2 = new TPad("pad2", "", 0.0, 0.0, 1.0, 0.33);
    pad1->SetTopMargin(0.08);
    pad1->SetBottomMargin(0.0);
    pad1->SetLeftMargin(0.14);
    pad1->SetRightMargin(0.04);
    pad1->SetTicks(1, 1);
    pad1->SetLogy();
    pad2->SetTopMargin(0.0);
    pad2->SetBottomMargin(0.30);
    pad2->SetLeftMargin(0.14);
    pad2->SetRightMargin(0.04);
    pad2->SetTicks(1, 1);
    pad2->SetGridy();
    c->cd();
    pad1->Draw();
    pad2->Draw();

    pad1->cd();
    gdefault->GetXaxis()->SetTitle("p_{T}^{jet} [GeV]");
    gdefault->GetYaxis()->SetTitle("d^{2}#sigma/dp_{T}d#eta [pb/GeV]");
    gdefault->GetXaxis()->CenterTitle();
    gdefault->GetYaxis()->CenterTitle();
    gdefault->GetXaxis()->SetLabelSize(0.0);
    gdefault->GetXaxis()->SetTitleSize(0.0);
    gdefault->GetYaxis()->SetTitleSize(0.05);
    gdefault->GetYaxis()->SetLabelSize(0.045);
    gdefault->GetYaxis()->SetTitleOffset(1.3);
    gdefault->GetXaxis()->SetLimits(ref_xmin, ref_xmax);
    gdefault->GetYaxis()->SetRangeUser(1e-8, 1e8);
    gdefault->Draw("APE");
    gfull->Draw("PE SAME");
    gref->Draw("PE SAME");

    TLegend* leg = new TLegend(0.18, 0.10, 0.52, 0.28);
    SetLegendStyle(leg);
    leg->SetTextSize(0.032);
    leg->AddEntry(gdefault, Form("Default iter %d", default_iter), "PE");
    leg->AddEntry(gfull, Form("Full response iter %d", fullresponse_iter), "PE");
    leg->AddEntry(gref, "Reference", "PE");
    leg->Draw();

    drawText("#bf{#it{sPHENIX}} Internal", 0.60, 0.88, 1, 22);
    drawText("p+p #kern[-0.34]{#sqrt{s}} = 200 GeV", 0.60, 0.82, 1, 20);
    drawText("|#eta^{jet}| < 0.7", 0.60, 0.76, 1, 18);

    pad2->cd();
    TH1D* hframe = new TH1D("hframe_ratio", "", hdefault->GetNbinsX(), hdefault->GetXaxis()->GetXbins()->GetArray());
    hframe->GetXaxis()->SetTitle("p_{T}^{jet} [GeV]");
    hframe->GetYaxis()->SetTitle("Result / Ref.");
    hframe->GetXaxis()->CenterTitle();
    hframe->GetYaxis()->CenterTitle();
    hframe->GetXaxis()->SetRangeUser(ref_xmin, ref_xmax);
    hframe->GetYaxis()->SetRangeUser(0.5, 3.15);
    hframe->GetYaxis()->SetNdivisions(505);
    hframe->GetXaxis()->SetTitleSize(0.10);
    hframe->GetYaxis()->SetTitleSize(0.10);
    hframe->GetXaxis()->SetLabelSize(0.09);
    hframe->GetYaxis()->SetLabelSize(0.08);
    hframe->GetXaxis()->SetTitleOffset(1.15);
    hframe->GetYaxis()->SetTitleOffset(0.60);
    hframe->Draw();
    dashedLine(ref_xmin, 1.0, ref_xmax, 1.0, 1, 1);
    gratio_default->Draw("PE SAME");
    gratio_full->Draw("PE SAME");

    c->Write();
    c->SaveAs(Form("c_compare_final_spectra_pp_defaultiter%d_fullresponseiter%d.pdf", default_iter, fullresponse_iter));

    fout->Close();
    fref->Close();
    fdata->Close();
    ffull->Close();
    fdefault->Close();
}
