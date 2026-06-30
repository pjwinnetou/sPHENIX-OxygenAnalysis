#include <iostream>
#include <string>
#include <vector>

#include "RooUnfoldBayes.h"
#include "RooUnfoldResponse.h"
#include "TGraphAsymmErrors.h"
#include "TGraphErrors.h"
#include "TPad.h"
#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "../Headers/basicplotutils.h"

namespace
{
    TGraphAsymmErrors* make_ratio_to_reference(const TH1D* hnum, const TGraphAsymmErrors* gref, const char* name)
    {
        TGraphAsymmErrors* gratio = new TGraphAsymmErrors();
        gratio->SetName(name);

        int ip = 0;
        for (int i = 0; i < gref->GetN(); ++i) {
            double x = 0.0;
            double yref = 0.0;
            gref->GetPoint(i, x, yref);
            if (yref <= 0.0) continue;

            const int ib = hnum->GetXaxis()->FindBin(x);
            if (ib < 1 || ib > hnum->GetNbinsX()) continue;

            const double ynum = hnum->GetBinContent(ib);
            const double enum_ = hnum->GetBinError(ib);
            if (ynum <= 0.0) continue;

            gratio->SetPoint(ip, x, ynum / yref);
            gratio->SetPointError(ip,
                                  gref->GetErrorXlow(i),
                                  gref->GetErrorXhigh(i),
                                  enum_ / yref,
                                  enum_ / yref);
            ++ip;
        }

        return gratio;
    }
}

void get_final_spectra_pp()
{
    gStyle->SetOptStat(0);
    gStyle->SetEndErrorSize(0);

    double Lumi_pp = 69.18246;
    double detarange = 1.4;
    double timing_efficiency = 0.95;

    TFile* funfold = TFile::Open("../../Unfolding/unfolding_output_pp.root", "READ");
    TFile* fdata = TFile::Open("../../HistMaker/outhist_pp_jetpthist_r04.root","READ");
    TH1D* hpt_data_input = (TH1D*) fdata->Get("h_jet04_pt_calib");
    TH1D* hpurity = (TH1D*) funfold->Get("h_purity");
    TH1D* hefficiency = (TH1D*) funfold->Get("h_efficiency");

    //Purity & timing inefficiency correction (trigger efficiency already applied)
    TH1D* hpt_calib_purity_corrected = (TH1D*) hpt_data_input->Clone("hpt_calib_purity_corrected");
    hpt_calib_purity_corrected->Multiply(hpurity);
    hpt_calib_purity_corrected->Scale(1./timing_efficiency);
    hpt_calib_purity_corrected->SetDirectory(0);

    //Unfolding
    RooUnfoldResponse *response = (RooUnfoldResponse*) funfold->Get("response");
    RooUnfoldBayes unfold(response, hpt_calib_purity_corrected, 1);

    //Efficiency correction
    TH1D* hpt_calib_unfolded = (TH1D*) unfold.Hunfold();
    hpt_calib_unfolded->Divide(hefficiency);

    //Cross section normalization
    TH1D* hpt_cross_section = (TH1D*) hpt_calib_unfolded->Clone("hpt_cross_section");
    TH1ScaleByWidth(hpt_cross_section);
    hpt_cross_section->Scale(1./(Lumi_pp * detarange));

    TGraphErrors *g_cross_section = new TGraphErrors(hpt_cross_section);
    g_cross_section->SetMarkerColor(kRed);
    g_cross_section->SetLineColor(kRed);
    g_cross_section->SetLineWidth(2);
    g_cross_section->SetMarkerSize(1.2);
    g_cross_section->SetMarkerStyle(kFullCircle);

    TFile *fcomp = TFile::Open("PPG09_output_final_spectrum_2026March.root", "READ");
    TGraphAsymmErrors *g_cross_section_comp = (TGraphAsymmErrors*) fcomp->Get("g_r04_sphenix_result");
    g_cross_section_comp->SetMarkerColor(kBlue);
    g_cross_section_comp->SetLineColor(kBlue);
    g_cross_section_comp->SetLineWidth(2);
    g_cross_section_comp->SetMarkerStyle(kFullSquare);
    g_cross_section_comp->SetMarkerSize(1.2);

    TGraphAsymmErrors *g_ratio = make_ratio_to_reference(hpt_cross_section, g_cross_section_comp, "g_ratio_result_over_comp");
    g_ratio->SetMarkerColor(kRed);
    g_ratio->SetLineColor(kRed);
    g_ratio->SetLineWidth(2);
    g_ratio->SetMarkerSize(1.2);
    g_ratio->SetMarkerStyle(kFullCircle);

    double ref_xmin = hpt_cross_section->GetXaxis()->GetXmin();
    double ref_xmax = hpt_cross_section->GetXaxis()->GetXmax();
    if (g_cross_section_comp->GetN() > 0) {
        double x_first = 0.0;
        double y_dummy = 0.0;
        double x_last = 0.0;
        g_cross_section_comp->GetPoint(0, x_first, y_dummy);
        g_cross_section_comp->GetPoint(g_cross_section_comp->GetN() - 1, x_last, y_dummy);
        ref_xmin = x_first - g_cross_section_comp->GetErrorXlow(0);
        ref_xmax = x_last + g_cross_section_comp->GetErrorXhigh(g_cross_section_comp->GetN() - 1);
    }
    TCanvas *c_cross_section = new TCanvas("c_cross_section", "", 800, 820);
    c_cross_section->cd();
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
    pad1->Draw();
    pad2->Draw();
    
    double leg_x1 = 0.63;
    double leg_y1 = 0.54;
    double leg_x2 = 0.90;
    double leg_y2 = 0.66;
    double sphenixposx = 0.65;
    double sphenixposy = 0.85;

    double sphenix_ydiff = 0.06;
    double xpos2d = 0.65;
    double ypos2d = 0.81;
    double ydiff2d =0.06;

    pad1->cd();
    TH1D* hframe_spec = new TH1D("hframe_spec", "", 100, ref_xmin, ref_xmax);
    hframe_spec->GetXaxis()->SetTitle("p_{T}^{jet} [GeV]");
    hframe_spec->GetYaxis()->SetTitle("d^{2}#sigma/dp_{T}d#eta [pb/GeV]");
    hframe_spec->GetXaxis()->CenterTitle();
    hframe_spec->GetYaxis()->CenterTitle();
    hframe_spec->GetXaxis()->SetLabelSize(0.0);
    hframe_spec->GetXaxis()->SetTitleSize(0.0);
    hframe_spec->GetYaxis()->SetTitleSize(0.05);
    hframe_spec->GetYaxis()->SetLabelSize(0.045);
    hframe_spec->GetYaxis()->SetTitleOffset(1.3);
    hframe_spec->SetMinimum(1e-8);
    hframe_spec->SetMaximum(1e8);
    hframe_spec->Draw();
    g_cross_section->Draw("PE same");
    g_cross_section_comp->Draw("PE same");
    TLegend *leg = new TLegend(leg_x1, leg_y1, leg_x2, leg_y2);
    SetLegendStyle(leg);
    leg->SetTextSize(0.028);
    leg->AddEntry(g_cross_section, "Jaebeom", "PE");
    leg->AddEntry(g_cross_section_comp, "Hanpu", "PE");
    leg->Draw("same");
 

    drawText("#bf{#it{sPHENIX}} Internal",sphenixposx, sphenixposy,1,21);
    drawText("p+p #kern[-0.34]{#sqrt{s}} = 200 GeV", sphenixposx, sphenixposy-sphenix_ydiff,1,21);
    drawText("|#eta^{jet}| < 0.7",xpos2d,ypos2d-ydiff2d*2,1,18);

    pad2->cd();
    TH1D* hframe_ratio = new TH1D("hframe_ratio", "", 100, ref_xmin, ref_xmax);
    hframe_ratio->GetXaxis()->SetTitle("p_{T}^{jet} [GeV]");
    hframe_ratio->GetYaxis()->SetTitle("JB/HP");
    hframe_ratio->GetXaxis()->CenterTitle();
    hframe_ratio->GetYaxis()->CenterTitle();
    hframe_ratio->GetYaxis()->SetRangeUser(0.5, 1.5);
    hframe_ratio->GetYaxis()->SetNdivisions(505);
    hframe_ratio->GetXaxis()->SetTitleSize(0.10);
    hframe_ratio->GetYaxis()->SetTitleSize(0.10);
    hframe_ratio->GetXaxis()->SetLabelSize(0.09);
    hframe_ratio->GetYaxis()->SetLabelSize(0.08);
    hframe_ratio->GetXaxis()->SetTitleOffset(1.15);
    hframe_ratio->GetYaxis()->SetTitleOffset(0.60);
    hframe_ratio->Draw();
    dashedLine(ref_xmin, 1.0, ref_xmax, 1.0, 1, 1);
    g_ratio->Draw("PE same");

    c_cross_section->SaveAs("c_cross_section_pp_comp.pdf");

}
