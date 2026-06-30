#include <iostream>
#include <string>
#include <vector>

#include "RooUnfoldBayes.h"
#include "RooUnfoldResponse.h"
#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "../Headers/basicplotutils.h"

void get_final_spectra_pp_fullresponse()
{
    gStyle->SetOptStat(0);
    gStyle->SetEndErrorSize(0);

    double Lumi_pp = 69.18246;
    double detarange = 1.4;
    double timing_efficiency = 0.95;

    TFile* funfold = TFile::Open("../Unfolding/unfolding_output_pp_fullresponse.root", "READ");
    TFile* fdata = TFile::Open("../HistMaker/outhist_pp_jetpthist_r04.root","READ");
    if (!funfold || funfold->IsZombie()) {
        std::cerr << "Failed to open ../Unfolding/unfolding_output_pp_fullresponse.root" << std::endl;
        return;
    }
    if (!fdata || fdata->IsZombie()) {
        std::cerr << "Failed to open ../HistMaker/outhist_pp_jetpthist_r04.root" << std::endl;
        funfold->Close();
        return;
    }
    TH1D* hpt_data_input = (TH1D*) fdata->Get("h_jet04_pt_calib");
    RooUnfoldResponse *response = (RooUnfoldResponse*) funfold->Get("response");
    if (!hpt_data_input || !response) {
        std::cerr << "Missing h_jet04_pt_calib or response input for full-response final spectra" << std::endl;
        fdata->Close();
        funfold->Close();
        return;
    }

    // Keep the timing correction external; fakes/misses are absorbed by the response.
    TH1D* hpt_calib_input_fullresponse = (TH1D*) hpt_data_input->Clone("hpt_calib_input_fullresponse");
    hpt_calib_input_fullresponse->Scale(1./timing_efficiency);
    hpt_calib_input_fullresponse->SetDirectory(0);

    RooUnfoldBayes unfold(response, hpt_calib_input_fullresponse, 1);
    TH1D* hpt_calib_unfolded = (TH1D*) unfold.Hunfold();
    hpt_calib_unfolded->SetName("hpt_calib_unfolded_fullresponse");
    hpt_calib_unfolded->SetDirectory(0);

    TH1D* hpt_cross_section = (TH1D*) hpt_calib_unfolded->Clone("hpt_cross_section_fullresponse");
    TH1ScaleByWidth(hpt_cross_section);
    hpt_cross_section->Scale(1./(Lumi_pp * detarange));
    hpt_cross_section->SetDirectory(0);

    TGraphErrors *g_cross_section = new TGraphErrors(hpt_cross_section);
    g_cross_section->SetMarkerColor(kRed);
    g_cross_section->SetLineColor(kRed);
    g_cross_section->SetLineWidth(2);
    g_cross_section->SetMarkerSize(1.2);
    g_cross_section->SetMarkerStyle(kFullCircle);

    TFile *fcomp = TFile::Open("PPG09_output_final_spectrum_2026March.root", "READ");
    if (!fcomp || fcomp->IsZombie()) {
        std::cerr << "Failed to load comparison graph from PPG09_output_final_spectrum_2026March.root" << std::endl;
        fdata->Close();
        funfold->Close();
        return;
    }
    TGraphAsymmErrors *g_cross_section_comp = (TGraphAsymmErrors*) fcomp->Get("g_r04_sphenix_result");
    if (!g_cross_section_comp) {
        std::cerr << "Missing g_r04_sphenix_result in PPG09_output_final_spectrum_2026March.root" << std::endl;
        fcomp->Close();
        fdata->Close();
        funfold->Close();
        return;
    }
    g_cross_section_comp->SetMarkerColor(kBlue);
    g_cross_section_comp->SetLineColor(kBlue);
    g_cross_section_comp->SetLineWidth(2);
    g_cross_section_comp->SetMarkerStyle(kFullSquare);


    g_cross_section->GetXaxis()->SetTitle("p_{T}^{jet} [GeV]");
    g_cross_section->GetYaxis()->SetTitle("d^{2}#sigma/dp_{T}d#eta [pb/GeV]");
    g_cross_section->GetXaxis()->CenterTitle();
    g_cross_section->GetYaxis()->CenterTitle();
    float ymax = g_cross_section->GetYaxis()->GetXmax();
    float ymin = g_cross_section->GetYaxis()->GetXmin();
    g_cross_section->GetYaxis()->SetRangeUser(ymin*1e-02, ymax*1e+02);

    TCanvas *c_cross_section = new TCanvas("c_cross_section_fullresponse", "", 700, 600);
    c_cross_section->cd();
    c_cross_section->SetLogy();
    c_cross_section->SetTicks(1,1);
    c_cross_section->SetLeftMargin(0.13);
    c_cross_section->SetRightMargin(0.05);
    c_cross_section->SetTopMargin(0.05);
    c_cross_section->SetBottomMargin(0.10);
    
    double leg_x1 = 0.62;
    double leg_y1 = 0.59;
    double leg_x2 = 0.90;
    double leg_y2 = 0.67;
    double sphenixposx = 0.63;
    double sphenixposy = 0.87;
    double sphenixposx2d = 0.14;
    double sphenixposy2d = 0.93;

    double sphenix_xdiff = 0.3;
    double sphenix_ydiff = 0.07;
    double xpos = 0.66;
    double xposbkgrm = 0.61;
    double ypos = 0.71;
    double ydiff =0.06;
    double xpos2d = 0.63;
    double ypos2d = 0.85;
    double ydiff2d =0.06;

    g_cross_section->Draw("APE");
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
    TFile* fout = TFile::Open("final_spectra_pp_fullresponse.root", "RECREATE");
    if (fout && !fout->IsZombie()) {
        hpt_calib_input_fullresponse->Write();
        hpt_calib_unfolded->Write();
        hpt_cross_section->Write();
        g_cross_section->Write("g_cross_section_fullresponse");
        c_cross_section->Write();
        fout->Close();
    }

    c_cross_section->SaveAs("c_cross_section_pp_comp_fullresponse.pdf");
    fcomp->Close();
    fdata->Close();
    funfold->Close();

}
