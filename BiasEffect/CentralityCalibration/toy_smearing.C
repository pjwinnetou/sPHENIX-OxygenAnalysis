#include "TH1D.h"
#include "THStack.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TRandom3.h"
#include "TLine.h"
#include "TLatex.h"
#include "TStyle.h"
#include <cmath>

#include "/sphenix/user/jpark4/Analysis/Oxygen/sPHENIX-OxygenAnalysis/Centrality/centrality_oo/macros/drawing/dlUtility.h"

void toy_smearing(const char *outpdf = "toy_smearing.pdf",
                  int Ntoys        = 2000000,
                  double res       = 0.1,
                  double cut       = 0.7,
                  double sig_noise = 0.15) // electronics noise floor (applied to N=0)
{
    gStyle->SetOptStat(0);

    // assign decreasing geometric probabilities to N = 0..Nmax
    // P(N) ∝ 2^(-N), then normalize
    const int Nmax = 5;
    double prob[Nmax+1];
    double norm = 0;
    for(int n=0; n<=Nmax; ++n){ prob[n] = std::pow(2.0, -n); norm += prob[n]; }
    for(int n=0; n<=Nmax; ++n) prob[n] /= norm;
    double cdf[Nmax+2];
    cdf[0] = 0;
    for(int n=0; n<=Nmax; ++n) cdf[n+1] = cdf[n] + prob[n];

    printf("Assigned probabilities P(N):\n");
    for(int n=0; n<=Nmax; ++n) printf("  P(N=%d) = %.4f\n", n, prob[n]);

    // per-N histograms of smeared value
    const int nbins = 320;
    const double xlo = -1.0, xhi = 7.0;
    TH1D *hN[Nmax+1];
    TH1D *htot = new TH1D("htot", ";Smeared N;Number of toys", nbins, xlo, xhi);
    htot->SetLineColor(kBlack);
    htot->SetLineWidth(2);

    const int colors[Nmax+1] = {kGray+1, kBlue+1, kGreen+2, kOrange+7, kRed+1, kMagenta+2};
    for(int n=0; n<=Nmax; ++n){
        hN[n] = new TH1D(Form("hN%d", n), Form("N=%d;Smeared N;Number of toys", n),
                         nbins, xlo, xhi);
        hN[n]->SetFillColorAlpha(colors[n], 0.55);
        hN[n]->SetLineColor(colors[n]);
        hN[n]->SetLineWidth(1);
    }

    TRandom3 rng(42);
    for(int i=0; i<Ntoys; ++i){
        // sample N from cdf
        const double u = rng.Uniform();
        int N = Nmax;
        for(int n=0; n<=Nmax; ++n){
            if(u < cdf[n+1]){ N = n; break; }
        }
        // N=0:  width = sig_noise (visualization)
        // N>=1: sigma(N) = sqrt(N) * 0.16
        const double sigma   = (N == 0) ? sig_noise : 0.16 * std::sqrt((double)N);
        const double smeared = rng.Gaus((double)N, sigma);
        hN[N]->Fill(smeared);
        htot ->Fill(smeared);
    }

    // stacked view
    THStack *stk = new THStack("stk", ";Smeared N;Number of toys");
    for(int n=0; n<=Nmax; ++n) stk->Add(hN[n]);

    TCanvas *c = new TCanvas("c_toy", "toy smearing", 900, 700);
    c->cd();
    gPad->SetTopMargin(0.08);
    gPad->SetBottomMargin(0.13);
    gPad->SetLeftMargin(0.12);
    gPad->SetRightMargin(0.04);
    gPad->SetTickx(1); gPad->SetTicky(1);

    stk->Draw("hist");
    stk->GetXaxis()->SetTitle("Smeared N");
    stk->GetYaxis()->SetTitle("Number of toys");
    stk->GetXaxis()->SetTitleSize(0.05);
    stk->GetYaxis()->SetTitleSize(0.05);
    stk->GetXaxis()->SetLabelSize(0.045);
    stk->GetYaxis()->SetLabelSize(0.045);
    stk->GetYaxis()->SetTitleOffset(1.1);

    htot->Draw("hist same");

    // cut threshold line
    const double ymax = stk->GetMaximum() * 1.05;
    stk->SetMaximum(ymax * 1.30);
    TLine *lcut = new TLine(cut, 0, cut, ymax);
    lcut->SetLineColor(kRed+2);
    lcut->SetLineStyle(2);
    lcut->SetLineWidth(2);
    lcut->Draw();

    // legend
    TLegend *leg = new TLegend(0.55, 0.55, 0.94, 0.90);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.035);
    for(int n=0; n<=Nmax; ++n){
        leg->AddEntry(hN[n], Form("N = %d  (P = %.4f)", n, prob[n]), "f");
    }
    leg->AddEntry(htot, "Total", "l");
    leg->AddEntry(lcut, Form("cut at %.2f", cut), "l");
    leg->Draw();

    drawText("#bf{Toy MC}: smearing per N", 0.14, 0.90, 0, kBlack, 0.04);
    drawText(Form("#sigma = #sqrt{N} #times 0.16 (N#geq1), %.2f (N=0)", sig_noise),
             0.14, 0.85, 0, kBlack, 0.04);

    // overall efficiency of the cut
    double tot=0, pass=0;
    for(int n=0; n<=Nmax; ++n){
        tot  += hN[n]->Integral();
        pass += hN[n]->Integral(hN[n]->FindBin(cut + 1e-9), hN[n]->GetNbinsX()+1);
    }
    drawText(Form("Total: %.2f%% pass cut", 100.0*pass/tot), 0.14, 0.80, 0, kRed+2, 0.04);

    c->SaveAs(outpdf);
    printf("Saved %s\n", outpdf);
}
