// Bias factor + biased-vs-truth RCP for O+O Angantyr.
//
// Reads:  ../hadded/output_jet_merged.root  (output of run_macro.cc, hadded)
// Writes (in current directory = FinalBias/):
//     biasfactor_inc.pdf       — bias factor, inclusive MB (pure auto-correlation)
//     biasfactor_sel.pdf       — bias factor, trigger-selected (smeared_f & b > 0.5)
//     rcp_{inc,sel}_<num>_vs_<ref>.pdf  — biased + truth RCP per (num, ref) pair
//
// Bias factor pipeline:
//     J(N_coll, p_T)       = h2jetncollref(N_coll, p_T) / hncollall(N_coll)
//     htruth_cent(p_T)     = Σ_Ncoll P(N_coll | cent) · J(N_coll, p_T)
//     b_cent(p_T)          = ( hjetpt[ic](p_T) / Nevt_cent ) / htruth_cent(p_T)
//
// Biased R_CP:
//     R_CP(p_T) = ( hjetpt[c] / Nevt[c] ) / ( hjetpt[p] / Nevt[p] )  ×  <N_coll>_p / <N_coll>_c
// Unbiased R_CP for the same smeared-Nch classes:
//     R_CP^unbiased(p_T) = htruth[c](p_T) / htruth[p](p_T) × <N_coll>_p / <N_coll>_c

#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TLine.h>
#include <TStyle.h>
#include <vector>
#include <string>
#include <iostream>
#include <cmath>

#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"

// 5-bin centrality (basicplotutils.h ships 4 bins; BiasEffect uses 5)
static const int         nCent5      = 5;
static const std::string cent_str5[nCent5] = {"0-20%", "20-40%", "40-60%", "60-80%", "80-100%"};
static const int         color5   [nCent5] = {kRed+1, kBlue-3, kGreen+2, kViolet-2, kOrange+1};

// =====================================================================
// Variable rebin helpers: 1 GeV bins below splitPt, wCoarse-GeV above.
// =====================================================================
static std::vector<double> MakeVarBins(double pTmin, double splitPt, double pTmax,
                                       double wFine = 1.0, double wCoarse = 5.0)
{
    std::vector<double> edges;
    for(double e = pTmin; e <= splitPt + 1e-6; e += wFine)   edges.push_back(e);
    for(double e = splitPt + wCoarse; e <= pTmax + 1e-6; e += wCoarse) edges.push_back(e);
    return edges;
}

// Rebin TH2D Y axis with variable bin edges; X axis preserved as-is.
// Old Y bins are assumed each fully contained in one new Y bin.
static TH2D* RebinY2D_var(const TH2D* h, const std::vector<double>& yedges,
                          const char* newname)
{
    const TAxis* xax = h->GetXaxis();
    const int nx = xax->GetNbins();
    TH2D* h2 = new TH2D(newname, h->GetTitle(),
                        nx, xax->GetXmin(), xax->GetXmax(),
                        (int)yedges.size() - 1, yedges.data());
    h2->Sumw2();
    const int nyOld = h->GetNbinsY();
    for(int ix = 1; ix <= nx; ++ix){
        for(int iy = 1; iy <= nyOld; ++iy){
            const double yc = h->GetYaxis()->GetBinCenter(iy);
            const int    jy = h2->GetYaxis()->FindFixBin(yc);
            if(jy < 1 || jy > h2->GetNbinsY()) continue;
            const double c  = h->GetBinContent(ix, iy);
            const double e  = h->GetBinError  (ix, iy);
            const double ce = h2->GetBinError (ix, jy);
            h2->SetBinContent(ix, jy, h2->GetBinContent(ix, jy) + c);
            h2->SetBinError  (ix, jy, std::sqrt(ce*ce + e*e));
        }
    }
    return h2;
}

// =====================================================================
// Bias-factor utilities (from referencecodes/drawPlot.C)
// =====================================================================
static void NormBias2D(TH2D* h2d, TH1D* hncoll)
{
    const int nbinsx = h2d->GetNbinsX();
    const int nbinsy = h2d->GetNbinsY();
    for(int i=1; i<=nbinsx; ++i){
        const double xval = h2d->GetXaxis()->GetBinCenter(i);
        const int    nb   = hncoll->FindFixBin(xval);
        const double nev  = hncoll->GetBinContent(nb);
        if(nev <= 0) continue;
        for(int j=1; j<=nbinsy; ++j){
            h2d->SetBinContent(i, j, h2d->GetBinContent(i, j) / nev);
            h2d->SetBinError  (i, j, h2d->GetBinError  (i, j) / nev);
        }
    }
}

static void MakeTruthHist(TH1D* hist, TH2D* h2d, TH1D* hncoll_cent)
{
    const int nbinsx = h2d->GetNbinsX();
    const int nbinsy = h2d->GetNbinsY();
    hist->Reset();
    hist->Sumw2();

    TH1D* hp = (TH1D*) hncoll_cent->Clone(Form("%s_pncoll", hist->GetName()));
    const double integ = hp->Integral();
    if(integ > 0) hp->Scale(1.0 / integ);

    for(int i=1; i<=nbinsx; ++i){
        const double p = hp->GetBinContent(i);
        if(p == 0) continue;
        for(int j=1; j<=nbinsy; ++j){
            const double yc = h2d->GetYaxis()->GetBinCenter(j);
            const int    yb = hist->FindFixBin(yc);
            const double con = h2d->GetBinContent(i, j) * p;
            const double err = h2d->GetBinError  (i, j) * p;
            hist->SetBinContent(yb, hist->GetBinContent(yb) + con);
            hist->SetBinError  (yb, std::sqrt(std::pow(hist->GetBinError(yb), 2) + err*err));
        }
    }
    delete hp;
}

static void MakeBiasHist(TH1D* hreco, double nevent, TH1D* htruth)
{
    hreco->Divide(htruth);
    if(nevent > 0) hreco->Scale(1.0 / nevent);
}

// =====================================================================
// Per-version processor (suffix = "" or "_sel"; tag = "inc" or "sel")
// =====================================================================
static void process(TFile* fin, TFile* fout,
                    const std::string& suffix,
                    const std::string& tag)
{
    const double pTmin    = 10.0;
    const double pTmax    = 70.0;
    const double splitPt  = 30.0;    // 1 GeV bins below, 5 GeV bins above
    const std::vector<double> varBins = MakeVarBins(pTmin, splitPt, pTmax);
    const int    nVarBins = (int)varBins.size() - 1;

    // -------- read inputs --------
    TH2D* h2_raw       = (TH2D*) fin->Get(("h2jetncollref" + suffix).c_str());
    TH1D* hncollall_r  = (TH1D*) fin->Get(("hncollall"     + suffix).c_str());
    TH1D* hcountmb     = (TH1D*) fin->Get(("hcountmb"      + suffix).c_str());
    if(!h2_raw || !hncollall_r || !hcountmb){
        std::cerr << "[" << tag << "] missing required inputs\n";
        return;
    }

    TH2D* h2     = RebinY2D_var(h2_raw, varBins, ("h2_"    + tag).c_str());
    TH2D* h2raw  = RebinY2D_var(h2_raw, varBins, ("h2raw_" + tag).c_str());
    TH1D* hncollall = (TH1D*) hncollall_r->Clone(("hncollall_" + tag).c_str());

    NormBias2D(h2, hncollall);

    // ----- per-centrality biased yields, unbiased predictions, and bias factors -----
    std::vector<TH1D*>  hjetpt(nCent5), hncoll_c(nCent5), htruth_samebin(nCent5), hbias(nCent5);
    std::vector<double> nev   (nCent5), meanNcoll(nCent5);

    for(int ic = 0; ic < nCent5; ++ic){
        TH1D* hjet_raw = (TH1D*) fin->Get(Form("hjetpt%s_%d", suffix.c_str(), ic));
        TH1D* hncc_raw = (TH1D*) fin->Get(Form("hncoll%s_%d", suffix.c_str(), ic));
        if(!hjet_raw || !hncc_raw){
            std::cerr << "[" << tag << "] missing hjetpt/hncoll for cent " << ic << "\n";
            return;
        }
        hjetpt[ic]   = (TH1D*) hjet_raw->Rebin(nVarBins,
                          Form("hjetpt_%s_%d", tag.c_str(), ic), varBins.data());
        hncoll_c[ic] = (TH1D*) hncc_raw->Clone(           Form("hncoll_%s_%d", tag.c_str(), ic));
        nev[ic]      = hcountmb->GetBinContent(ic + 1);
        meanNcoll[ic]= hncoll_c[ic]->GetMean();

        TH1D* htruth = (TH1D*) hjetpt[ic]->Clone(Form("htruth_%s_%d", tag.c_str(), ic));
        MakeTruthHist(htruth, h2, hncoll_c[ic]);
        htruth_samebin[ic] = htruth;

        TH1D* hreco  = (TH1D*) hjetpt[ic]->Clone(Form("hbias_%s_%d", tag.c_str(), ic));
        MakeBiasHist(hreco, nev[ic], htruth);
        hbias[ic] = hreco;

        hbias[ic]->SetMarkerColor(color5[ic]);
        hbias[ic]->SetLineColor  (color5[ic]);
        hbias[ic]->SetMarkerStyle(kFullCircle);
        hbias[ic]->SetMarkerSize (1.0);
        hbias[ic]->SetLineWidth  (2);
    }

    // -------- Write bias factors + bias-factor ratios to ROOT file --------
    const std::vector<std::string> centTagW = {"0020", "2040", "4060", "6080", "80100"};
    if(fout){
        for(int ic = 0; ic < nCent5; ++ic){
            fout->WriteObject(hbias[ic],
                Form("biasfactor_%s_%s", tag.c_str(), centTagW[ic].c_str()));
        }
        auto writeRatio = [&](int ic, int iref){
            TH1D* hr = (TH1D*) hbias[ic]->Clone(
                Form("bfratio_%s_%s_vs_%s",
                     tag.c_str(), centTagW[ic].c_str(), centTagW[iref].c_str()));
            hr->Divide(hbias[iref]);
            fout->WriteObject(hr, hr->GetName());
            delete hr;
        };
        for(int ic = 0; ic < 3; ++ic) writeRatio(ic, 3); // vs 60-80%
        for(int ic = 0; ic < 2; ++ic) writeRatio(ic, 2); // vs 40-60%
    }

    // -------- label positions (drawRcpCombined convention) --------
    const double sphenixposx = 0.63, sphenixposy = 0.87, sphenix_ydiff = 0.07;
    const double xinfo       = 0.23, yinfo       = 0.36, ydiff_info    = 0.06;

    // -------- Plot 1: bias factor --------
    {
        TCanvas* cb = new TCanvas(("cb_" + tag).c_str(), "bias factor", 700, 600);
        cb->SetTicks(1,1);
        cb->SetLeftMargin(0.13); cb->SetRightMargin(0.05);
        cb->SetTopMargin (0.05); cb->SetBottomMargin(0.11);

        TH1D* hdummy = new TH1D(("hdummy_b_" + tag).c_str(), "", 100, pTmin, pTmax);
        hdummy->GetXaxis()->SetTitle("p_{T}^{jet} [GeV]");
        hdummy->GetYaxis()->SetTitle("Bias factor");
        hdummy->GetXaxis()->CenterTitle();
        hdummy->GetYaxis()->CenterTitle();
        hdummy->GetXaxis()->SetTitleOffset(1.2);
        hdummy->GetYaxis()->SetRangeUser(0.5, 2.0);
        hdummy->Draw();

        TLine* l1 = new TLine(pTmin, 1.0, pTmax, 1.0);
        l1->SetLineStyle(2); l1->SetLineColor(kGray+2); l1->SetLineWidth(2);
        l1->Draw("same");

        for(int ic = 0; ic < nCent5; ++ic) hbias[ic]->Draw("PE same");

        TLegend* leg = new TLegend(0.18, 0.60, 0.42, 0.88);
        for(int ic = 0; ic < nCent5; ++ic)
            leg->AddEntry(hbias[ic], cent_str5[ic].c_str(), "pe");
        SetLegendStyle(leg);
        leg->SetTextSize(0.035);
        leg->Draw("same");

        drawText("#bf{#it{sPHENIX}} Internal",                 sphenixposx, sphenixposy,                 1, 21);
        drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV",  sphenixposx, sphenixposy - sphenix_ydiff, 1, 18);
        drawText("Angantyr, anti-k_{t} R=0.4 full jets",       sphenixposx, sphenixposy - 2 * sphenix_ydiff, 1, 16);
        drawText(tag == "inc" ? "Inclusive MB" : "smeared N_{ch}^{N&S} > 0.5", sphenixposx, sphenixposy - sphenix_ydiff*3, 1, 16);

        cb->SaveAs(Form("biasfactor_%s.pdf", tag.c_str()));
        std::cout << "Saved biasfactor_" << tag << ".pdf\n";
    }

    // -------- Plot 2: one PDF per (numerator, reference) pair --------
    const std::vector<std::string> centTag = {"0020", "2040", "4060", "6080", "80100"};

    auto draw_one_pair = [&](int ic, int iref)
    {
        const std::string pairName = Form("rcp_%s_%s_vs_%s",
                                          tag.c_str(),
                                          centTag[ic].c_str(),
                                          centTag[iref].c_str());

        TCanvas* cr = new TCanvas(("c_" + pairName).c_str(), pairName.c_str(), 700, 600);
        cr->SetTicks(1,1);
        cr->SetLeftMargin(0.13); cr->SetRightMargin(0.05);
        cr->SetTopMargin (0.05); cr->SetBottomMargin(0.11);

        TH1D* hdummy = new TH1D(("hdummy_rcp_" + pairName).c_str(), "", 100, pTmin, pTmax);
        hdummy->GetXaxis()->SetTitle("p_{T}^{jet} [GeV]");
        hdummy->GetYaxis()->SetTitle("R_{CP}");
        hdummy->GetXaxis()->CenterTitle();
        hdummy->GetYaxis()->CenterTitle();
        hdummy->GetXaxis()->SetTitleOffset(1.2);
        hdummy->GetYaxis()->SetRangeUser(0.3, 3.0);
        hdummy->Draw();

        TLine* l1 = new TLine(pTmin, 1.0, pTmax, 1.0);
        l1->SetLineStyle(2); l1->SetLineColor(kGray+2); l1->SetLineWidth(2);
        l1->Draw("same");

        // ---- Biased R_CP (full circles) ----
        TH1D* h_b_num = (TH1D*) hjetpt[ic  ]->Clone(("b_num_" + pairName).c_str());
        TH1D* h_b_den = (TH1D*) hjetpt[iref]->Clone(("b_den_" + pairName).c_str());
        if(nev[ic]   > 0) h_b_num->Scale(1.0 / nev[ic]);
        if(nev[iref] > 0) h_b_den->Scale(1.0 / nev[iref]);
        h_b_num->Divide(h_b_den);
        if(meanNcoll[ic] > 0) h_b_num->Scale(meanNcoll[iref] / meanNcoll[ic]);
        h_b_num->SetMarkerColor(color5[ic]);
        h_b_num->SetLineColor  (color5[ic]);
        h_b_num->SetMarkerStyle(kFullCircle);
        h_b_num->SetMarkerSize (1.2);
        h_b_num->SetLineWidth  (2);
        h_b_num->Draw("PE same");

        // ---- Unbiased R_CP (open circles), same smeared-Nch classes ----
        TH1D* h_t_num = (TH1D*) htruth_samebin[ic  ]->Clone(("t_num_" + pairName).c_str());
        TH1D* h_t_den = (TH1D*) htruth_samebin[iref]->Clone(("t_den_" + pairName).c_str());
        h_t_num->Divide(h_t_den);
        if(meanNcoll[ic] > 0) h_t_num->Scale(meanNcoll[iref] / meanNcoll[ic]);
        h_t_num->SetMarkerColor(color5[ic]);
        h_t_num->SetLineColor  (color5[ic]);
        h_t_num->SetMarkerStyle(kOpenCircle);
        h_t_num->SetMarkerSize (1.2);
        h_t_num->SetLineWidth  (2);
        h_t_num->Draw("PE same");

        // ---- Legend with marker keys ----
        TLegend* leg = new TLegend(0.18, 0.72, 0.45, 0.88);
        leg->SetHeader(Form("%s / %s", cent_str5[ic].c_str(), cent_str5[iref].c_str()));
        leg->AddEntry(h_b_num, "Biased",                  "pe");
        leg->AddEntry(h_t_num, "Unbiased", "pe");
        SetLegendStyle(leg);
        leg->SetTextSize(0.035);
        leg->Draw("same");

        drawText("#bf{#it{sPHENIX}} Internal",                 sphenixposx, sphenixposy,                 1, 21);
        drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV",  sphenixposx, sphenixposy - sphenix_ydiff, 1, 18);
        drawText("Angantyr",       sphenixposx,       sphenixposy- sphenix_ydiff*2,                       1, 16);
        drawText("anti-k_{t} R=0.4 full jets",       sphenixposx,       sphenixposy- sphenix_ydiff*3,                       1, 16);
        drawText(tag == "inc" ? "Inclusive MB"
                              : "smeared N_{ch}^{N&S} > 0.5",
                 sphenixposx, sphenixposy - sphenix_ydiff*4, 1, 16);
        cr->SaveAs((pairName + ".pdf").c_str());
        std::cout << "Saved " << pairName << ".pdf\n";

        delete h_b_den;
        delete h_t_den;
    };

    // ic = 0,1,2 vs iref = 3 (60-80%)
    for(int ic = 0; ic < 3; ++ic) draw_one_pair(ic, 3);
    // ic = 0,1 vs iref = 2 (40-60%)
    for(int ic = 0; ic < 2; ++ic) draw_one_pair(ic, 2);
}

// =====================================================================
// Driver
// =====================================================================
void draw_biasfactor()
{
    gStyle->SetOptStat(0);
    gStyle->SetEndErrorSize(0);

    TFile* fin = TFile::Open("../hadded/output_jet_merged.root", "READ");
    if(!fin || fin->IsZombie()){
        std::cerr << "Cannot open ../hadded/output_jet_merged.root\n";
        return;
    }

    TFile* fout = TFile::Open("biasfactor.root", "RECREATE");
    if(!fout || fout->IsZombie()){
        std::cerr << "Cannot create biasfactor.root\n"; return;
    }

    process(fin, fout, "",     "inc");
    process(fin, fout, "_sel", "sel");

    fout->Close();
    std::cout << "Saved biasfactor.root\n";

    fin->Close();
}
