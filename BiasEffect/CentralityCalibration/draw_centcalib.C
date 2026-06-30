#include "TFile.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TPad.h"
#include "TStyle.h"
#include "TLine.h"

#include "/sphenix/user/jpark4/Analysis/Oxygen/sPHENIX-OxygenAnalysis/Centrality/centrality_oo/macros/drawing/dlUtility.h"

void draw_centcalib(const char *inroot   = "centcalib_output.root",
                    const char *outpdf   = "centcalib_flatness.pdf",
                    const char *pmtpdf   = "centcalib_pmt_nparcharged.pdf",
                    const char *smearpdf = "centcalib_smeared_ncharged.pdf")
{
    gStyle->SetOptStat(0);

    TFile *f = TFile::Open(inroot, "READ");
    if(!f || f->IsZombie()){
        printf("cannot open %s\n", inroot);
        return;
    }
    TH1D *hincl  = (TH1D*) f->Get("hcent_inclusive");
    TH1D *hsel   = (TH1D*) f->Get("hcent_eventsel");
    TH1D *hratio = (TH1D*) f->Get("hcent_ratio");
    TH1D *hsmear_incl = (TH1D*) f->Get("h_nparcharged_incl");
    TH1D *hsmear_sel  = (TH1D*) f->Get("h_nparcharged_sel");
    if(!hincl || !hsel || !hratio || !hsmear_incl || !hsmear_sel){
        printf("missing histograms in %s\n", inroot);
        f->Close();
        return;
    }

    TCanvas *c = new TCanvas("c_cent", "centrality flatness", 900, 700);
    c->Divide(1, 2, 0, 0);

    // top pad: counts vs centrality
    c->cd(1);
    gPad->SetTopMargin(0.08);
    gPad->SetBottomMargin(0.02);
    gPad->SetLeftMargin(0.12);
    gPad->SetRightMargin(0.04);
    gPad->SetTickx(1); gPad->SetTicky(1);

    hincl->SetLineColor(kBlack);
    hincl->SetLineWidth(2);
    hincl->SetMarkerStyle(20);
    hincl->SetMarkerColor(kBlack);
    hincl->SetMarkerSize(0.6);
    hsel ->SetLineColor(kRed+1);
    hsel ->SetLineWidth(2);
    hsel ->SetMarkerStyle(24);
    hsel ->SetMarkerColor(kRed+1);
    hsel ->SetMarkerSize(0.6);

    double ymax = std::max(hincl->GetMaximum(), hsel->GetMaximum()) * 1.45;
    hincl->SetMinimum(0);
    hincl->SetMaximum(ymax);
    hincl->GetXaxis()->SetLabelSize(0);
    hincl->GetXaxis()->SetTitleSize(0);
    hincl->GetYaxis()->SetTitle("Events");
    hincl->GetYaxis()->SetTitleSize(0.06);
    hincl->GetYaxis()->SetTitleOffset(0.95);
    hincl->GetYaxis()->SetLabelSize(0.05);

    hincl->Draw("hist");
    hsel ->Draw("hist same");

    TLegend *leg = new TLegend(0.16, 0.74, 0.55, 0.91);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.045);
    leg->AddEntry(hincl, "Inclusive MB", "l");
    leg->AddEntry(hsel,  "N_{ch} > 0.5 (smeared), 3.51 < |#eta| < 4.61", "l");
    leg->Draw();

    // sPHENIX Internal / collision label, top right
    drawText("#bf{#it{sPHENIX}} Internal",      0.93, 0.86, 1, kBlack, 0.05);
    drawText("O+O #sqrt{s_{NN}} = 200 GeV", 0.93, 0.80, 1, kBlack, 0.045);
    drawText("Angantyr", 0.93, 0.74, 1, kBlack, 0.045);

    // bottom pad: ratio
    c->cd(2);
    gPad->SetTopMargin(0.02);
    gPad->SetBottomMargin(0.20);
    gPad->SetLeftMargin(0.12);
    gPad->SetRightMargin(0.04);
    gPad->SetTickx(1); gPad->SetTicky(1);

    hratio->SetLineColor(kBlue+1);
    hratio->SetLineWidth(2);
    hratio->SetMarkerStyle(20);
    hratio->SetMarkerColor(kBlue+1);
    hratio->SetMarkerSize(0.6);
    hratio->SetMinimum(0.0);
    hratio->SetMaximum(1.20);
    hratio->GetXaxis()->SetTitle("Centrality (%)");
    hratio->GetXaxis()->SetTitleSize(0.085);
    hratio->GetXaxis()->SetTitleOffset(1.0);
    hratio->GetXaxis()->SetLabelSize(0.07);
    hratio->GetYaxis()->SetTitle("Ratio");
    hratio->GetYaxis()->SetTitleSize(0.085);
    hratio->GetYaxis()->SetTitleOffset(0.6);
    hratio->GetYaxis()->SetLabelSize(0.07);
    hratio->GetYaxis()->SetNdivisions(505);
    hratio->Draw("hist");

    TLine *l1 = new TLine(0, 1.0, 100, 1.0);
    l1->SetLineColor(kGray+2);
    l1->SetLineStyle(2);
    l1->Draw();

    const double total_eff = (hincl->Integral() > 0) ? hsel->Integral() / hincl->Integral() : 0.0;
    drawText(Form("Total Efficiency = %.2f%%", 100.0 * total_eff),
             0.16, 0.40, 0, kBlue+1, 0.08);

    c->SaveAs(outpdf);
    printf("Saved %s\n", outpdf);

    TCanvas *cs = new TCanvas("c_smear", "smeared ncharged", 900, 700);
    cs->Divide(1, 2, 0, 0);

    TH1D *hsmear_ratio = (TH1D*) hsmear_sel->Clone("hsmear_ratio");
    hsmear_ratio->Divide(hsmear_sel, hsmear_incl, 1.0, 1.0, "B");

    cs->cd(1);
    gPad->SetTopMargin(0.08);
    gPad->SetBottomMargin(0.02);
    gPad->SetLeftMargin(0.12);
    gPad->SetRightMargin(0.04);
    gPad->SetTickx(1); gPad->SetTicky(1);
    gPad->SetLogy();

    hsmear_incl->SetLineColor(kBlack);
    hsmear_incl->SetLineWidth(2);
    hsmear_incl->SetMarkerStyle(20);
    hsmear_incl->SetMarkerColor(kBlack);
    hsmear_incl->SetMarkerSize(0.6);
    hsmear_sel ->SetLineColor(kRed+1);
    hsmear_sel ->SetLineWidth(2);
    hsmear_sel ->SetMarkerStyle(24);
    hsmear_sel ->SetMarkerColor(kRed+1);
    hsmear_sel ->SetMarkerSize(0.6);

    hsmear_incl->GetXaxis()->SetRangeUser(0.0, 100.0);
    hsmear_sel ->GetXaxis()->SetRangeUser(0.0, 100.0);
    hsmear_incl->SetMinimum(0.5);
    hsmear_incl->SetMaximum(std::max(hsmear_incl->GetMaximum(), hsmear_sel->GetMaximum()) * 20.0);
    hsmear_incl->GetXaxis()->SetLabelSize(0);
    hsmear_incl->GetXaxis()->SetTitleSize(0);
    hsmear_incl->GetYaxis()->SetTitle("Events");
    hsmear_incl->GetYaxis()->SetTitleSize(0.06);
    hsmear_incl->GetYaxis()->SetTitleOffset(0.95);
    hsmear_incl->GetYaxis()->SetLabelSize(0.05);

    hsmear_incl->Draw("hist");
    hsmear_sel->Draw("hist same");

    TLegend *legsm = new TLegend(0.16, 0.74, 0.55, 0.91);
    legsm->SetBorderSize(0);
    legsm->SetFillStyle(0);
    legsm->SetTextSize(0.045);
    legsm->AddEntry(hsmear_incl, "Inclusive MB", "l");
    legsm->AddEntry(hsmear_sel,  "N_{ch} > 0.5 (smeared), 3.51 < |#eta| < 4.61", "l");
    legsm->Draw();

    drawText("#bf{#it{sPHENIX}} Internal", 0.93, 0.86, 1, kBlack, 0.05);
    drawText("O+O #sqrt{s_{NN}} = 200 GeV", 0.93, 0.80, 1, kBlack, 0.045);
    drawText("Angantyr", 0.93, 0.74, 1, kBlack, 0.045);

    cs->cd(2);
    gPad->SetTopMargin(0.02);
    gPad->SetBottomMargin(0.20);
    gPad->SetLeftMargin(0.12);
    gPad->SetRightMargin(0.04);
    gPad->SetTickx(1); gPad->SetTicky(1);

    hsmear_ratio->GetXaxis()->SetRangeUser(0.0, 100.0);
    hsmear_ratio->SetLineColor(kBlue+1);
    hsmear_ratio->SetLineWidth(2);
    hsmear_ratio->SetMarkerStyle(20);
    hsmear_ratio->SetMarkerColor(kBlue+1);
    hsmear_ratio->SetMarkerSize(0.6);
    hsmear_ratio->SetMinimum(0.0);
    hsmear_ratio->SetMaximum(1.20);
    hsmear_ratio->GetXaxis()->SetTitle("Smeared N_{ch}");
    hsmear_ratio->GetXaxis()->SetTitleSize(0.085);
    hsmear_ratio->GetXaxis()->SetTitleOffset(1.0);
    hsmear_ratio->GetXaxis()->SetLabelSize(0.07);
    hsmear_ratio->GetYaxis()->SetTitle("Ratio");
    hsmear_ratio->GetYaxis()->SetTitleSize(0.085);
    hsmear_ratio->GetYaxis()->SetTitleOffset(0.6);
    hsmear_ratio->GetYaxis()->SetLabelSize(0.07);
    hsmear_ratio->GetYaxis()->SetNdivisions(505);
    hsmear_ratio->Draw("hist");

    TLine *l1sm = new TLine(0, 1.0, 100, 1.0);
    l1sm->SetLineColor(kGray+2);
    l1sm->SetLineStyle(2);
    l1sm->Draw();

    drawText(Form("Total Efficiency = %.2f%%", 100.0 * total_eff),
             0.16, 0.40, 0, kBlue+1, 0.08);

    cs->SaveAs(smearpdf);
    printf("Saved %s\n", smearpdf);

    // ---- single-PMT nparcharged distribution ----
    TH1D *hpmt = (TH1D*) f->Get("h_pmt_nparcharged_one");
    if(!hpmt){
        printf("h_pmt_nparcharged_one missing — skipping PMT pdf\n");
        return;
    }
    TCanvas *cp = new TCanvas("c_pmt", "single PMT nparcharged", 700, 600);
    cp->SetLeftMargin(0.14);
    cp->SetBottomMargin(0.12);
    cp->SetTickx(1); cp->SetTicky(1);
    cp->SetLogy();

    hpmt->SetLineColor(kBlue+1);
    hpmt->SetLineWidth(2);
    hpmt->GetXaxis()->SetTitle("N_{ch}^{PMT}");
    hpmt->GetYaxis()->SetTitle("Events");
    hpmt->GetXaxis()->SetTitleSize(0.05);
    hpmt->GetYaxis()->SetTitleSize(0.05);
    hpmt->GetXaxis()->SetRangeUser(0.0, 5.0);
    hpmt->Draw("hist");

    double xpos = 0.89;
    double ypos = 0.84;
    double ydiff = 0.06;
    drawText("#bf{#it{sPHENIX}} Internal",      xpos, ypos, 1, kBlack, 0.05);
    drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", xpos, ypos - ydiff, 1, kBlack, 0.045);
    drawText("Angantyr",        xpos, ypos - 2 * ydiff, 1, kBlack, 0.045);

    cp->SaveAs(pmtpdf);
    printf("Saved %s\n", pmtpdf);
}
