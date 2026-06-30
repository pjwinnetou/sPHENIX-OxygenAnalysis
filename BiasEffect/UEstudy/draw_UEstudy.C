// Control plots for run_macro_UEstudy outputs.
// Input  : ../hadded/output_jet_UE_merged.root
// Output : a set of PDFs in UEstudy/.

#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TLine.h>
#include <TStyle.h>
#include <TProfile.h>
#include <TGraphErrors.h>
#include <vector>
#include <string>
#include <iostream>

#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"

static const int         nCent5      = 5;
static const std::string cent_str5[nCent5] = {"0-20%", "20-40%", "40-60%", "60-80%", "80-100%"};
static const int         color5   [nCent5] = {kRed+1, kBlue-3, kGreen+2, kViolet-2, kOrange+1};
static const int         marker5  [nCent5] = {kFullCircle, kFullSquare, kFullCircle, kFullSquare, kFullCircle};

static const double labelX = 0.18, labelY = 0.88, labelDY = 0.055;

// ============================================================
// Helper: make a profile from a 2D using mean(Y) per X-bin
// ============================================================
static TGraphErrors* ProfileMean(TH2D* h2, const std::string& gname)
{
    const int nx = h2->GetNbinsX();
    std::vector<double> x, ex, y, ey;
    for (int i = 1; i <= nx; ++i) {
        TH1D* sl = h2->ProjectionY(Form("__sl_%s_%d", gname.c_str(), i), i, i);
        if (sl->GetEntries() < 5) { delete sl; continue; }
        x .push_back(h2->GetXaxis()->GetBinCenter(i));
        ex.push_back(0.5 * h2->GetXaxis()->GetBinWidth(i));
        y .push_back(sl->GetMean());
        ey.push_back(sl->GetMeanError());
        delete sl;
    }
    TGraphErrors* g = new TGraphErrors((int)x.size(), x.data(), y.data(), ex.data(), ey.data());
    g->SetName(gname.c_str());
    return g;
}

// ============================================================
// 1) rho distribution per centrality (overlaid)
// ============================================================
static void draw_rho_dist(TFile* f)
{
    TCanvas* c = new TCanvas("c_rho", "rho distribution", 700, 600);
    c->SetTicks(1,1);
    c->SetLeftMargin(0.14); c->SetRightMargin(0.05);
    c->SetTopMargin(0.05);  c->SetBottomMargin(0.13);
    c->SetLogy();

    TH1D* hdummy = new TH1D("hdummy_rho", "", 100, 0, 12);
    hdummy->GetXaxis()->SetTitle("#rho [GeV / area]");
    hdummy->GetYaxis()->SetTitle("Probability");
    hdummy->GetXaxis()->CenterTitle(); hdummy->GetYaxis()->CenterTitle();
    hdummy->GetXaxis()->SetTitleOffset(1.2);
    hdummy->SetMinimum(1e-5); hdummy->SetMaximum(2.0);
    hdummy->Draw();

    TLegend* leg = new TLegend(0.58, 0.62, 0.92, 0.90);
    for (int ic = 0; ic < nCent5; ++ic) {
        TH1D* h = (TH1D*)f->Get(Form("hrho_%d", ic));
        if (!h) continue;
        const double n = h->Integral();
        if (n > 0) h->Scale(1.0 / n);
        h->SetLineColor(color5[ic]); h->SetMarkerColor(color5[ic]);
        h->SetMarkerStyle(marker5[ic]); h->SetMarkerSize(0.9);
        h->SetLineWidth(2);
        h->Draw("PE same");
        leg->AddEntry(h, cent_str5[ic].c_str(), "lp");
    }
    SetLegendStyle(leg); leg->SetTextSize(0.033);
    leg->Draw("same");

    drawText("#bf{Angantyr} MC", labelX, labelY, 1, 23);
    drawText("O+O #sqrt{s_{NN}} = 200 GeV", labelX, labelY - labelDY, 1, 21);
    drawText("kT R=0.4, |#eta^{jet}|<0.7, exclude 2 hardest", labelX, labelY - 2*labelDY, 1, 20);

    c->SaveAs("rho_dist.pdf");
    std::cout << "Saved rho_dist.pdf\n";
}

// ============================================================
// 2) Mean rho vs centrality (summary)
// ============================================================
static void draw_rho_vs_cent(TFile* f)
{
    TCanvas* c = new TCanvas("c_rhomean", "mean rho vs cent", 700, 600);
    c->SetTicks(1,1);
    c->SetLeftMargin(0.14); c->SetRightMargin(0.05);
    c->SetTopMargin(0.05);  c->SetBottomMargin(0.13);

    double x[nCent5] = {10, 30, 50, 70, 90};
    double ex[nCent5] = {10, 10, 10, 10, 10};
    double y_rho[nCent5], ey_rho[nCent5];
    double y_sig[nCent5], ey_sig[nCent5];
    for (int ic = 0; ic < nCent5; ++ic) {
        TH1D* hr = (TH1D*)f->Get(Form("hrho_%d", ic));
        TH1D* hs = (TH1D*)f->Get(Form("hrhoSig_%d", ic));
        y_rho[ic] = hr->GetMean(); ey_rho[ic] = hr->GetMeanError();
        y_sig[ic] = hs->GetMean(); ey_sig[ic] = hs->GetMeanError();
    }
    TGraphErrors* g_rho = new TGraphErrors(nCent5, x, y_rho, ex, ey_rho);
    TGraphErrors* g_sig = new TGraphErrors(nCent5, x, y_sig, ex, ey_sig);

    TH1D* hdummy = new TH1D("hdummy_rhomean", "", 10, 0, 100);
    hdummy->GetXaxis()->SetTitle("Centrality [%]");
    hdummy->GetYaxis()->SetTitle("#LT#rho#GT, #LT#sigma_{#rho}#GT [GeV / area]");
    hdummy->GetXaxis()->CenterTitle(); hdummy->GetYaxis()->CenterTitle();
    hdummy->GetXaxis()->SetTitleOffset(1.2);
    hdummy->SetMinimum(0); hdummy->SetMaximum(6);
    hdummy->Draw();

    g_rho->SetMarkerStyle(kFullCircle); g_rho->SetMarkerColor(kRed+1); g_rho->SetLineColor(kRed+1);
    g_rho->SetMarkerSize(1.2); g_rho->SetLineWidth(2);
    g_sig->SetMarkerStyle(kFullSquare); g_sig->SetMarkerColor(kBlue-3); g_sig->SetLineColor(kBlue-3);
    g_sig->SetMarkerSize(1.2); g_sig->SetLineWidth(2);
    g_rho->Draw("P same");
    g_sig->Draw("P same");

    TLegend* leg = new TLegend(0.60, 0.72, 0.92, 0.88);
    leg->AddEntry(g_rho, "#LT#rho#GT",            "lp");
    leg->AddEntry(g_sig, "#LT#sigma_{#rho}#GT",   "lp");
    SetLegendStyle(leg); leg->SetTextSize(0.035);
    leg->Draw("same");

    drawText("#bf{Angantyr} MC", labelX, labelY, 1, 23);
    drawText("O+O #sqrt{s_{NN}} = 200 GeV", labelX, labelY - labelDY, 1, 21);
    drawText("kT R=0.4, JetMedianBkgEstimator", labelX, labelY - 2*labelDY, 1, 20);

    c->SaveAs("rho_vs_cent.pdf");
    std::cout << "Saved rho_vs_cent.pdf\n";
}

// ============================================================
// 3) Random cone <pT> per centrality + distribution
// ============================================================
static void draw_randCone(TFile* f)
{
    // (a) overlaid distributions
    TCanvas* c1 = new TCanvas("c_rc_dist", "rand cone dist", 700, 600);
    c1->SetTicks(1,1); c1->SetLogy();
    c1->SetLeftMargin(0.14); c1->SetRightMargin(0.05);
    c1->SetTopMargin(0.05);  c1->SetBottomMargin(0.13);

    TH1D* hdummy = new TH1D("hdummy_rc", "", 100, 0, 20);
    hdummy->GetXaxis()->SetTitle("#Sigma p_{T} in random cone (R=0.4) [GeV]");
    hdummy->GetYaxis()->SetTitle("Probability");
    hdummy->GetXaxis()->CenterTitle(); hdummy->GetYaxis()->CenterTitle();
    hdummy->GetXaxis()->SetTitleOffset(1.2);
    hdummy->SetMinimum(1e-5); hdummy->SetMaximum(2.0);
    hdummy->Draw();

    TLegend* leg = new TLegend(0.58, 0.62, 0.92, 0.90);
    for (int ic = 0; ic < nCent5; ++ic) {
        TH1D* h = (TH1D*)f->Get(Form("hrandCone_%d", ic));
        if (!h) continue;
        const double n = h->Integral();
        if (n > 0) h->Scale(1.0 / n);
        h->SetLineColor(color5[ic]); h->SetMarkerColor(color5[ic]);
        h->SetMarkerStyle(marker5[ic]); h->SetMarkerSize(0.9);
        h->SetLineWidth(2);
        h->Draw("PE same");
        leg->AddEntry(h, cent_str5[ic].c_str(), "lp");
    }
    SetLegendStyle(leg); leg->SetTextSize(0.033);
    leg->Draw("same");

    drawText("#bf{Angantyr} MC", labelX, labelY, 1, 23);
    drawText("O+O #sqrt{s_{NN}} = 200 GeV", labelX, labelY - labelDY, 1, 21);
    drawText("Random cone R=0.4, |#eta|<0.7", labelX, labelY - 2*labelDY, 1, 20);
    drawText("vetoed if #DeltaR<0.8 of jet p_{T}>10 GeV", labelX, labelY - 3*labelDY, 1, 20);

    c1->SaveAs("randCone_dist.pdf");
    std::cout << "Saved randCone_dist.pdf\n";
}

// ============================================================
// 4) UE estimate vs raw jet pT — compare three methods, per centrality
// ============================================================
static void draw_ue_vs_jetpt_method_compare(TFile* f)
{
    for (int ic = 0; ic < nCent5; ++ic) {
        TH2D* h2_rhoA = (TH2D*)f->Get(Form("h2ueRhoA_vs_jetpt_%d", ic));
        TH2D* h2_perp = (TH2D*)f->Get(Form("h2uePerp_vs_jetpt_%d", ic));
        TH2D* h2_ics  = (TH2D*)f->Get(Form("h2ueICS_vs_jetpt_%d",  ic));
        if (!h2_rhoA || !h2_perp || !h2_ics) continue;

        TGraphErrors* g_rhoA = ProfileMean(h2_rhoA, Form("g_rhoA_%d", ic));
        TGraphErrors* g_perp = ProfileMean(h2_perp, Form("g_perp_%d", ic));
        TGraphErrors* g_ics  = ProfileMean(h2_ics,  Form("g_ics_%d",  ic));

        TCanvas* c = new TCanvas(Form("c_uecmp_%d", ic),
                                 Form("UE vs jet pT, cent %d", ic), 700, 600);
        c->SetTicks(1,1);
        c->SetLeftMargin(0.14); c->SetRightMargin(0.05);
        c->SetTopMargin(0.05);  c->SetBottomMargin(0.13);

        const double yMax = (ic == 0) ? 6 : (ic == 1 ? 4 : (ic == 2 ? 2.5 : 1.5));
        TH1D* hdummy = new TH1D(Form("hdummy_ue_%d", ic), "", 70, 0, 70);
        hdummy->GetXaxis()->SetTitle("p_{T}^{jet,raw} [GeV]");
        hdummy->GetYaxis()->SetTitle("#LTUE estimate#GT [GeV]");
        hdummy->GetXaxis()->CenterTitle(); hdummy->GetYaxis()->CenterTitle();
        hdummy->GetXaxis()->SetTitleOffset(1.2);
        hdummy->SetMinimum(-0.2); hdummy->SetMaximum(yMax);
        hdummy->Draw();

        TLine* l0 = new TLine(0, 0, 70, 0);
        l0->SetLineStyle(2); l0->SetLineColor(kGray+2); l0->SetLineWidth(2);
        l0->Draw("same");

        g_rhoA->SetMarkerStyle(kFullCircle); g_rhoA->SetMarkerColor(kRed+1);    g_rhoA->SetLineColor(kRed+1);
        g_perp->SetMarkerStyle(kFullSquare); g_perp->SetMarkerColor(kBlue-3);   g_perp->SetLineColor(kBlue-3);
        g_ics ->SetMarkerStyle(kFullCircle); g_ics ->SetMarkerColor(kGreen+2);  g_ics ->SetLineColor(kGreen+2);
        for (auto* g : {g_rhoA, g_perp, g_ics}) { g->SetMarkerSize(1.0); g->SetLineWidth(2); g->Draw("P same"); }

        TLegend* leg = new TLegend(0.55, 0.70, 0.92, 0.90);
        leg->AddEntry(g_rhoA, "#rho #upoint A_{jet}",        "lp");
        leg->AddEntry(g_perp, "Perpendicular cone (R=0.4)",  "lp");
        leg->AddEntry(g_ics,  "ICS (p_{T}^{raw} - p_{T}^{ICS})", "lp");
        SetLegendStyle(leg); leg->SetTextSize(0.032);
        leg->Draw("same");

        drawText("#bf{Angantyr} MC", labelX, labelY, 1, 23);
        drawText("O+O #sqrt{s_{NN}} = 200 GeV", labelX, labelY - labelDY, 1, 21);
        drawText(Form("Cent. %s", cent_str5[ic].c_str()), labelX, labelY - 2*labelDY, 1, 20);
        drawText("anti-k_{t} R=0.4, |#eta^{jet}|<0.7", labelX, labelY - 3*labelDY, 1, 20);

        c->SaveAs(Form("ue_vs_jetpt_cent%d.pdf", ic));
        std::cout << "Saved ue_vs_jetpt_cent" << ic << ".pdf\n";
    }
}

// ============================================================
// 5) Per-method UE summary: <UE> vs centrality, integrated over jet pT > 10 GeV
// ============================================================
static void draw_meanUE_vs_cent(TFile* f)
{
    double x[nCent5] = {10, 30, 50, 70, 90};
    double ex[nCent5] = {10, 10, 10, 10, 10};
    double y_rhoA[nCent5], ey_rhoA[nCent5];
    double y_perp[nCent5], ey_perp[nCent5];
    double y_ics [nCent5], ey_ics [nCent5];
    double y_rc  [nCent5], ey_rc  [nCent5];

    auto mean_over_jetpt = [&](TH2D* h2, double& y, double& ey){
        const int x_lo = h2->GetXaxis()->FindFixBin(10.0001);
        const int x_hi = h2->GetXaxis()->FindFixBin(70.0);
        TH1D* py = h2->ProjectionY("__py_tmp", x_lo, x_hi);
        y  = py->GetMean();
        ey = py->GetMeanError();
        delete py;
    };

    for (int ic = 0; ic < nCent5; ++ic) {
        mean_over_jetpt((TH2D*)f->Get(Form("h2ueRhoA_vs_jetpt_%d", ic)), y_rhoA[ic], ey_rhoA[ic]);
        mean_over_jetpt((TH2D*)f->Get(Form("h2uePerp_vs_jetpt_%d", ic)), y_perp[ic], ey_perp[ic]);
        mean_over_jetpt((TH2D*)f->Get(Form("h2ueICS_vs_jetpt_%d",  ic)), y_ics [ic], ey_ics [ic]);
        TH1D* hrc = (TH1D*)f->Get(Form("hrandCone_%d", ic));
        y_rc[ic]  = hrc->GetMean();
        ey_rc[ic] = hrc->GetMeanError();
    }

    TGraphErrors* g_rhoA = new TGraphErrors(nCent5, x, y_rhoA, ex, ey_rhoA);
    TGraphErrors* g_perp = new TGraphErrors(nCent5, x, y_perp, ex, ey_perp);
    TGraphErrors* g_ics  = new TGraphErrors(nCent5, x, y_ics,  ex, ey_ics);
    TGraphErrors* g_rc   = new TGraphErrors(nCent5, x, y_rc,   ex, ey_rc);

    TCanvas* c = new TCanvas("c_ueMean", "mean UE vs cent", 700, 600);
    c->SetTicks(1,1);
    c->SetLeftMargin(0.14); c->SetRightMargin(0.05);
    c->SetTopMargin(0.05);  c->SetBottomMargin(0.13);

    TH1D* hdummy = new TH1D("hdummy_ueMean", "", 10, 0, 100);
    hdummy->GetXaxis()->SetTitle("Centrality [%]");
    hdummy->GetYaxis()->SetTitle("#LTUE under jet#GT  [GeV]");
    hdummy->GetXaxis()->CenterTitle(); hdummy->GetYaxis()->CenterTitle();
    hdummy->GetXaxis()->SetTitleOffset(1.2);
    hdummy->SetMinimum(0); hdummy->SetMaximum(4.5);
    hdummy->Draw();

    g_rhoA->SetMarkerStyle(kFullCircle); g_rhoA->SetMarkerColor(kRed+1);    g_rhoA->SetLineColor(kRed+1);
    g_perp->SetMarkerStyle(kFullSquare); g_perp->SetMarkerColor(kBlue-3);   g_perp->SetLineColor(kBlue-3);
    g_ics ->SetMarkerStyle(kFullCircle); g_ics ->SetMarkerColor(kGreen+2);  g_ics ->SetLineColor(kGreen+2);
    g_rc  ->SetMarkerStyle(kFullSquare); g_rc  ->SetMarkerColor(kViolet-2); g_rc  ->SetLineColor(kViolet-2);
    for (auto* g : {g_rhoA, g_perp, g_ics, g_rc}) { g->SetMarkerSize(1.2); g->SetLineWidth(2); g->Draw("P same"); }

    TLegend* leg = new TLegend(0.55, 0.62, 0.92, 0.90);
    leg->AddEntry(g_rhoA, "#rho #upoint A_{jet}",                 "lp");
    leg->AddEntry(g_perp, "Perpendicular cone",                   "lp");
    leg->AddEntry(g_ics,  "ICS",                                  "lp");
    leg->AddEntry(g_rc,   "Random cone (no jet)",                 "lp");
    SetLegendStyle(leg); leg->SetTextSize(0.032);
    leg->Draw("same");

    drawText("#bf{Angantyr} MC", labelX, labelY, 1, 23);
    drawText("O+O #sqrt{s_{NN}} = 200 GeV", labelX, labelY - labelDY, 1, 21);
    drawText("Mean over p_{T}^{jet,raw}#in[10,70] GeV", labelX, labelY - 2*labelDY, 1, 20);

    c->SaveAs("meanUE_vs_cent.pdf");
    std::cout << "Saved meanUE_vs_cent.pdf\n";
}

// ============================================================
// 6) Jet area distribution per centrality (QA)
// ============================================================
static void draw_jetArea_QA(TFile* f)
{
    TCanvas* c = new TCanvas("c_area", "jet area QA", 700, 600);
    c->SetTicks(1,1);
    c->SetLeftMargin(0.14); c->SetRightMargin(0.05);
    c->SetTopMargin(0.05);  c->SetBottomMargin(0.13);

    TH1D* hdummy = new TH1D("hdummy_area", "", 100, 0, 1.2);
    hdummy->GetXaxis()->SetTitle("A_{jet}");
    hdummy->GetYaxis()->SetTitle("Probability");
    hdummy->GetXaxis()->CenterTitle(); hdummy->GetYaxis()->CenterTitle();
    hdummy->GetXaxis()->SetTitleOffset(1.2);
    hdummy->SetMinimum(0); hdummy->SetMaximum(0.2);
    hdummy->Draw();

    TLegend* leg = new TLegend(0.18, 0.62, 0.55, 0.90);
    for (int ic = 0; ic < nCent5; ++ic) {
        TH2D* h2 = (TH2D*)f->Get(Form("h2jetArea_vs_jetpt_%d", ic));
        if (!h2) continue;
        // project on jet area (Y axis) for jets with pT > 10 GeV
        const int x_lo = h2->GetXaxis()->FindFixBin(10.0001);
        const int x_hi = h2->GetXaxis()->FindFixBin(70.0);
        TH1D* h = h2->ProjectionY(Form("hArea_%d", ic), x_lo, x_hi);
        const double n = h->Integral();
        if (n > 0) h->Scale(1.0 / n);
        h->SetLineColor(color5[ic]); h->SetMarkerColor(color5[ic]);
        h->SetMarkerStyle(marker5[ic]); h->SetMarkerSize(0.8);
        h->SetLineWidth(2);
        h->Draw("HIST same");
        leg->AddEntry(h, cent_str5[ic].c_str(), "l");
    }
    SetLegendStyle(leg); leg->SetTextSize(0.033);
    leg->Draw("same");
    drawText(Form("Expected #pi R^{2} = %.3f", TMath::Pi() * 0.4 * 0.4),
             0.55, 0.55, 1, 22);

    drawText("#bf{Angantyr} MC", labelX, labelY, 1, 23);
    drawText("O+O #sqrt{s_{NN}} = 200 GeV", labelX, labelY - labelDY, 1, 21);
    drawText("anti-k_{t} R=0.4, p_{T}^{jet,raw} #in [10,70] GeV", labelX, labelY - 2*labelDY, 1, 20);

    c->SaveAs("jetArea_QA.pdf");
    std::cout << "Saved jetArea_QA.pdf\n";
}

// ============================================================
// driver
// ============================================================
void draw_UEstudy()
{
    gStyle->SetOptStat(0);
    gStyle->SetEndErrorSize(0);

    TFile* f = TFile::Open("../hadded/output_jet_UE_merged.root", "READ");
    if (!f || f->IsZombie()) {
        std::cerr << "Cannot open ../hadded/output_jet_UE_merged.root\n";
        return;
    }

    draw_rho_dist(f);
    draw_rho_vs_cent(f);
    draw_randCone(f);
    draw_ue_vs_jetpt_method_compare(f);
    draw_meanUE_vs_cent(f);
    draw_jetArea_QA(f);

    f->Close();
    std::cout << "All plots saved in UEstudy/.\n";
}
