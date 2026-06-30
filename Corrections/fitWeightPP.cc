#include "TFile.h"
#include "TH1D.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TStyle.h"
#include <iostream>

#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"

void fitWeightPP()
{
    gStyle->SetOptStat(0);
    gStyle->SetEndErrorSize(0);
    const char* fname   = "out_weights_pp_jetpt.root";
    const char* fitname = "fweight_pp_jetpt";

    TFile* f = TFile::Open(fname, "UPDATE");
    if (!f || f->IsZombie()) {
        std::cerr << "Cannot open " << fname << std::endl;
        return;
    }

    TH1D* h = static_cast<TH1D*>(f->Get("h_jet_pt_weight_pp"));
    if (!h) {
        std::cerr << "Cannot find h_jet_pt_weight_pp" << std::endl;
        f->Close();
        return;
    }
    h->SetDirectory(0);

    double ptmin = 15.;
    double ptmax = 90.;

    TF1* fit = new TF1(fitname, "[0]*exp([1]*x) + [2]", ptmin, ptmax);
    fit->SetParameters(1., -0.01, 0.4);
    h->Fit(fit, "REMQ");

    std::cout << "Fit result: p0=" << fit->GetParameter(0) << " p1=" << fit->GetParameter(1) << " p2=" << fit->GetParameter(2) << "chi2/ndf=" << fit->GetChisquare()/fit->GetNDF() << std::endl;

    f->Delete(Form("%s;*", fitname));
    fit->Write(fitname);
    f->Close();

    gStyle->SetOptStat(0);

    TCanvas* c = new TCanvas("c_weight_pp_jetpt", "", 600, 500);
    c->SetTicks(1, 1);
    c->SetLeftMargin(0.13);
    c->SetRightMargin(0.05);
    c->SetTopMargin(0.05);
    c->SetBottomMargin(0.10);

    h->SetMarkerStyle(kFullCircle);
    h->SetMarkerColor(kBlack);
    h->SetLineColor(kBlack);
    h->SetMarkerSize(1.2);
    h->SetLineWidth(2);
    h->GetXaxis()->SetTitle("p_{T}^{calib} [GeV]");
    h->GetYaxis()->SetTitle("Data / MC");
    h->GetXaxis()->CenterTitle();
    h->GetYaxis()->CenterTitle();
    h->GetYaxis()->SetRangeUser(0.0, 1.6);
    h->GetXaxis()->SetRangeUser(ptmin, 80);
    h->Draw("E1");

    fit->SetRange(ptmin, h->GetXaxis()->GetXmax());
    fit->SetLineColor(kRed+1);
    fit->SetLineWidth(2);
    fit->Draw("same");

    TLegend* leg = new TLegend(0.37, 0.59, 0.60, 0.72);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.030);
    leg->AddEntry(h,   "Data/MC","lep");
    leg->AddEntry(fit, "Fit", "l");
    leg->Draw();

    drawText("#bf{#it{sPHENIX}} Internal", 0.63, 0.87, 1, 21);
    drawText("p+p #sqrt{s} = 200 GeV",     0.63, 0.80, 1, 21);
    drawText("Anti-k_{T} R=0.4",           0.63, 0.73, 1, 14);
    drawText("Jet 10 GeV",                 0.63, 0.67, 1, 14);
    drawText("|#eta^{jet}| < 0.7",         0.63, 0.61, 1, 14);

    c->SaveAs("c_weight_pp_jetpt.pdf");
}
