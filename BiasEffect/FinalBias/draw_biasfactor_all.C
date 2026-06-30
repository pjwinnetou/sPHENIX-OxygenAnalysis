// Combined bias factor + R_CP: uses frozen MB lookup for pT < highPtCut and
// the high-pT-enriched sample (run_macro_highpt.cc output) for pT >= highPtCut.
//
// Inputs:
//   ../hadded/output_jet_merged.root           — MB (run_macro.cc hadd)
//   ../hadded/output_jet_highpt_merged.root    — high-pT-only (run_macro_highpt.cc hadd)
//
// The high-pT cut is read from the TNamed "highPtCut" inside the high-pT file.
//
// Math: at pT >= cut, h2_HI and hjetpt_HI[c] are MB-equivalent up to a global
// factor (N_HI_attempt / N_MB), which appears identically in the bias-factor
// numerator (hjetpt_HI[c] / hcountmb_MB[c]) and denominator (htruth built from
// h2_HI / hncollall_MB then convolved with hncoll_c_MB[c]/Σ). The factor
// cancels, so no rescaling is needed — we just feed HI numerators into the
// existing MB-style pipeline.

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

static const int         nCent5      = 5;
static const std::string cent_str5[nCent5] = {"0-20%", "20-40%", "40-60%", "60-80%", "80-100%"};
static const int         color5   [nCent5] = {kRed+1, kBlue-3, kGreen+2, kViolet-2, kOrange+1};

// =====================================================================
// Variable rebin helpers: 2 GeV bins below splitPt, wCoarse-GeV above.
// =====================================================================
static std::vector<double> MakeVarBins(double pTmin, double splitPt, double pTmax,
                                       double wFine = 2.0, double wCoarse = 5.0)
{
    std::vector<double> edges;
    for(double e = pTmin; e <= splitPt + 1e-6; e += wFine)   edges.push_back(e);
    for(double e = splitPt + wCoarse; e <= pTmax + 1e-6; e += wCoarse) edges.push_back(e);
    return edges;
}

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
// (copy of helpers from draw_biasfactor.C — kept local so this macro is
// self-contained)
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

// Combine MB and HI above cutPt in MB-equivalent units:
//   below cutPt : keep MB
//   above cutPt : (h_MB + h_HI) * scale, where scale = 1 / (1 + r_global)
//                 and r_global = sumW_HI / sumW_MB (per the option-2 approximation
//                 — see header). MB-side denominator is unchanged downstream.
static TH1D* combine1D(const std::string& name, TH1D* hMB, TH1D* hHI,
                       double cutPt, double scale)
{
    TH1D* hc = (TH1D*) hMB->Clone(name.c_str());
    for(int i=1; i<=hc->GetNbinsX(); ++i){
        if(hc->GetBinCenter(i) >= cutPt){
            const double cMB = hMB->GetBinContent(i);
            const double eMB = hMB->GetBinError  (i);
            const double cHI = hHI->GetBinContent(i);
            const double eHI = hHI->GetBinError  (i);
            hc->SetBinContent(i, (cMB + cHI) * scale);
            hc->SetBinError  (i, std::sqrt(eMB*eMB + eHI*eHI) * scale);
        }
    }
    return hc;
}

// =====================================================================
// Per-version processor
// =====================================================================
static void process(TFile* fMB, TFile* fHI, TFile* fout,
                    double cutPt, double rGlobal,
                    const std::string& suffix,
                    const std::string& tag)
{
    const double pTmin    = 10.0;
    const double pTmax    = 70.0;
    const double splitPt  = 30.0;    // 1 GeV bins below, 5 GeV bins above
    const std::vector<double> varBins = MakeVarBins(pTmin, splitPt, pTmax);
    const int    nVarBins = (int)varBins.size() - 1;

    // -------- MB lookups (denominators) --------
    TH2D* h2_MB_raw      = (TH2D*) fMB->Get(("h2jetncollref" + suffix).c_str());
    TH1D* hncollall_MB_r = (TH1D*) fMB->Get(("hncollall"     + suffix).c_str());
    TH1D* hcountmb_MB    = (TH1D*) fMB->Get(("hcountmb"      + suffix).c_str());
    if(!h2_MB_raw || !hncollall_MB_r || !hcountmb_MB){
        std::cerr << "[" << tag << "] missing MB inputs\n"; return;
    }

    // -------- HI inputs (high-pT-enriched) --------
    TH2D* h2_HI_raw      = (TH2D*) fHI->Get(("h2jetncollref" + suffix).c_str());
    if(!h2_HI_raw){
        std::cerr << "[" << tag << "] missing HI h2\n"; return;
    }

    // Build the *combined* h2 once: identical to h2_MB below cutPt; above
    // cutPt set to (h2_MB + h2_HI) / (1 + rGlobal) — i.e. the proper weighted
    // average in MB-equivalent units (option 2 from the design discussion).
    const double scale = 1.0 / (1.0 + rGlobal);
    TH2D* h2_comb = (TH2D*) h2_MB_raw->Clone(("h2_comb_" + tag).c_str());
    for(int ix=1; ix<=h2_comb->GetNbinsX(); ++ix){
        for(int iy=1; iy<=h2_comb->GetNbinsY(); ++iy){
            if(h2_comb->GetYaxis()->GetBinCenter(iy) >= cutPt){
                const double cMB = h2_MB_raw->GetBinContent(ix, iy);
                const double eMB = h2_MB_raw->GetBinError  (ix, iy);
                const double cHI = h2_HI_raw->GetBinContent(ix, iy);
                const double eHI = h2_HI_raw->GetBinError  (ix, iy);
                h2_comb->SetBinContent(ix, iy, (cMB + cHI) * scale);
                h2_comb->SetBinError  (ix, iy, std::sqrt(eMB*eMB + eHI*eHI) * scale);
            }
        }
    }
    TH2D* h2_comb_var = RebinY2D_var(h2_comb, varBins,
                                     ("h2_comb_var_" + tag).c_str());
    delete h2_comb;
    h2_comb = h2_comb_var;

    TH1D* hncollall_MB = (TH1D*) hncollall_MB_r->Clone(("hncollall_" + tag).c_str());
    NormBias2D(h2_comb, hncollall_MB);

    // -------- per-centrality biased yield + truth + bias factor --------
    std::vector<TH1D*>  hjetpt_comb(nCent5), hncoll_c(nCent5),
                        htruth_samebin(nCent5), hbias(nCent5);
    std::vector<double> nev(nCent5), meanNcoll(nCent5);

    for(int ic = 0; ic < nCent5; ++ic){
        TH1D* hjet_MB = (TH1D*) fMB->Get(Form("hjetpt%s_%d", suffix.c_str(), ic));
        TH1D* hjet_HI = (TH1D*) fHI->Get(Form("hjetpt%s_%d", suffix.c_str(), ic));
        TH1D* hncc    = (TH1D*) fMB->Get(Form("hncoll%s_%d", suffix.c_str(), ic));
        if(!hjet_MB || !hjet_HI || !hncc){
            std::cerr << "[" << tag << "] missing per-cent histos for ic=" << ic << "\n";
            return;
        }

        TH1D* hjet_st = combine1D(Form("hjet_st_%s_%d", tag.c_str(), ic),
                                  hjet_MB, hjet_HI, cutPt, scale);
        hjetpt_comb[ic] = (TH1D*) hjet_st->Rebin(nVarBins,
                            Form("hjetpt_%s_%d", tag.c_str(), ic), varBins.data());

        hncoll_c[ic]   = (TH1D*) hncc->Clone(Form("hncoll_%s_%d", tag.c_str(), ic));
        nev[ic]        = hcountmb_MB->GetBinContent(ic + 1);
        meanNcoll[ic]  = hncoll_c[ic]->GetMean();

        TH1D* htruth = (TH1D*) hjetpt_comb[ic]->Clone(Form("htruth_%s_%d", tag.c_str(), ic));
        MakeTruthHist(htruth, h2_comb, hncoll_c[ic]);
        htruth_samebin[ic] = htruth;

        TH1D* hreco = (TH1D*) hjetpt_comb[ic]->Clone(Form("hbias_%s_%d", tag.c_str(), ic));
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

    // -------- labels --------
    const double sphenixposx = 0.17, sphenixposy = 0.87, sphenix_ydiff = 0.06;

    // -------- Plot: bias factor --------
    {
        TCanvas* cb = new TCanvas(("cb_all_" + tag).c_str(), "bias factor (combined)", 700, 600);
        cb->SetTicks(1,1);
        cb->SetLeftMargin(0.13); cb->SetRightMargin(0.05);
        cb->SetTopMargin (0.05); cb->SetBottomMargin(0.13);

        TH1D* hdummy = new TH1D(("hdummy_b_all_" + tag).c_str(), "", 50, 10, 60);
        hdummy->GetXaxis()->SetTitle("p_{T}^{jet} [GeV]");
        hdummy->GetYaxis()->SetTitle("Bias factor on Yield");
        hdummy->GetXaxis()->CenterTitle();
        hdummy->GetYaxis()->CenterTitle();
        hdummy->GetXaxis()->SetTitleOffset(1.2);
        hdummy->GetXaxis()->SetTitleSize(0.044);
        hdummy->GetYaxis()->SetTitleSize(0.045);
        hdummy->GetXaxis()->SetLabelSize(0.044);
        hdummy->GetYaxis()->SetLabelSize(0.042);
        hdummy->SetMinimum(0.62);
        hdummy->SetMaximum(1.44);
        hdummy->Draw();

        TLine* l1 = new TLine(pTmin, 1.0, 60, 1.0);
        l1->SetLineStyle(2); l1->SetLineColor(kGray+2); l1->SetLineWidth(2);
        l1->Draw("same");

        for(int ic = 0; ic < nCent5-1; ++ic) hbias[ic]->Draw("PE same");

        TLegend* leg = new TLegend(0.60, 0.65, 0.93, 0.90);
        for(int ic = 0; ic < nCent5-1; ++ic)
            leg->AddEntry(hbias[ic], cent_str5[ic].c_str(), "pe");
        SetLegendStyle(leg);
        leg->SetTextSize(0.033);
        leg->Draw("same");

        //drawText("#bf{#it{sPHENIX}} Internal",                 sphenixposx, sphenixposy,                 1, 21);
        drawText("#bf{Angantyr} MC Simulation",       sphenixposx, sphenixposy , 1, 23);
        drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV",  sphenixposx, sphenixposy - sphenix_ydiff, 1, 21);
        //drawText("Angantyr, anti-k_{t} R=0.4 full jets",       sphenixposx, sphenixposy - 2 * sphenix_ydiff, 1, 16);
        //drawText("Angantyr",       sphenixposx, sphenixposy - 2 * sphenix_ydiff, 1, 16);
        //drawText(tag == "inc" ? "Inclusive MB" : "smeared N_{ch}^{N&S} > 0.5",
        drawText(tag == "inc" ? "Inclusive MB" : "anti-k_{t} #kern[-0.8]{#it{R}}=0.4, |#eta| < 0.7",
                 sphenixposx, sphenixposy - sphenix_ydiff*2, 1, 20);
        drawText("3.51 < |#eta|^{ch} < 4.56 for cent. calib.", sphenixposx, sphenixposy - sphenix_ydiff*3, 1, 20);

        cb->SaveAs(Form("biasfactor_%s_all.pdf", tag.c_str()));
        std::cout << "Saved biasfactor_" << tag << "_all.pdf\n";
    }

    // -------- Plot: R_CP (biased + unbiased) per (num, ref) pair --------
    const std::vector<std::string> centTag = {"0020", "2040", "4060", "6080", "80100"};

    auto draw_one_pair = [&](int ic, int iref)
    {
        const std::string pairName = Form("rcp_%s_%s_vs_%s_all",
                                          tag.c_str(),
                                          centTag[ic].c_str(),
                                          centTag[iref].c_str());

        TCanvas* cr = new TCanvas(("c_" + pairName).c_str(), pairName.c_str(), 700, 600);
        cr->SetTicks(1,1);
        cr->SetLeftMargin(0.13); cr->SetRightMargin(0.05);
        cr->SetTopMargin (0.05); cr->SetBottomMargin(0.11);

        TH1D* hdummy = new TH1D(("hdummy_rcp_" + pairName).c_str(), "", 60, 10, 70);
        hdummy->GetXaxis()->SetTitle("p_{T}^{jet} [GeV]");
        hdummy->GetYaxis()->SetTitle("R_{CP}");
        hdummy->GetXaxis()->CenterTitle();
        hdummy->GetYaxis()->CenterTitle();
        hdummy->GetXaxis()->SetTitleOffset(1.2);
        hdummy->SetMinimum(0.3);
        hdummy->SetMaximum(3.0);
        hdummy->Draw();

        TLine* l1 = new TLine(pTmin, 1.0, pTmax, 1.0);
        l1->SetLineStyle(2); l1->SetLineColor(kGray+2); l1->SetLineWidth(2);
        l1->Draw("same");

        // Biased R_CP
        TH1D* h_b_num = (TH1D*) hjetpt_comb[ic  ]->Clone(("b_num_" + pairName).c_str());
        TH1D* h_b_den = (TH1D*) hjetpt_comb[iref]->Clone(("b_den_" + pairName).c_str());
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

        // Unbiased R_CP (same smeared-Nch classes)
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

        TLegend* leg = new TLegend(0.18, 0.72, 0.45, 0.88);
        leg->SetHeader(Form("%s / %s", cent_str5[ic].c_str(), cent_str5[iref].c_str()));
        leg->AddEntry(h_b_num, "Biased",   "pe");
        leg->AddEntry(h_t_num, "Unbiased", "pe");
        SetLegendStyle(leg);
        leg->SetTextSize(0.035);
        leg->Draw("same");

        drawText("#bf{#it{sPHENIX}} Internal",                 sphenixposx, sphenixposy,                 1, 21);
        drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV",  sphenixposx, sphenixposy - sphenix_ydiff, 1, 18);
        drawText("Angantyr",                                   sphenixposx, sphenixposy - sphenix_ydiff*2, 1, 16);
        drawText("anti-k_{t} R=0.4 full jets",                 sphenixposx, sphenixposy - sphenix_ydiff*3, 1, 16);
        drawText(tag == "inc" ? "Inclusive MB"
                              : "smeared N_{ch}^{N&S} > 0.5",
                 sphenixposx, sphenixposy - sphenix_ydiff*4, 1, 16);
        cr->SaveAs((pairName + ".pdf").c_str());
        std::cout << "Saved " << pairName << ".pdf\n";

        delete h_b_den;
        delete h_t_den;
    };

    for(int ic = 0; ic < 3; ++ic) draw_one_pair(ic, 3);
    for(int ic = 0; ic < 2; ++ic) draw_one_pair(ic, 2);
}

// =====================================================================
// Driver
// =====================================================================
void draw_biasfactor_all(double cutPt = 30.0)
{
    gStyle->SetOptStat(0);
    gStyle->SetEndErrorSize(0);

    TFile* fMB = TFile::Open("../hadded/output_jet_merged.root",        "READ");
    TFile* fHI = TFile::Open("../hadded/output_jet_highpt_merged.root", "READ");
    if(!fMB || fMB->IsZombie()){ std::cerr << "Cannot open MB file\n"; return; }
    if(!fHI || fHI->IsZombie()){ std::cerr << "Cannot open high-pT file\n"; return; }

    // Option-2 weighted combine: rGlobal = sumW_HI_total / sumW_MB_total.
    // hattempted bin1 in the HI file = sumWAttempted (run_macro_highpt.cc).
    // hncollall->Integral() in the MB file = sumW of MB events post nColl/cent cuts.
    TH1D* hattempted_HI = (TH1D*) fHI->Get("hattempted");
    TH1D* hncollall_MB  = (TH1D*) fMB->Get("hncollall");
    if(!hattempted_HI || !hncollall_MB){
        std::cerr << "Missing hattempted (HI) or hncollall (MB) — cannot compute rGlobal\n";
        return;
    }
    const double sumW_HI = hattempted_HI->GetBinContent(1);
    const double sumW_MB = hncollall_MB->Integral();
    const double rGlobal = (sumW_MB > 0) ? (sumW_HI / sumW_MB) : 0.0;
    std::cout << "Stitching MB+HI at p_{T} = " << cutPt
              << " GeV; rGlobal = " << rGlobal
              << " (sumW_HI=" << sumW_HI << ", sumW_MB=" << sumW_MB << ")\n";

    TFile* fout = TFile::Open("biasfactor_all.root", "RECREATE");
    if(!fout || fout->IsZombie()){
        std::cerr << "Cannot create biasfactor_all.root\n"; return;
    }

    process(fMB, fHI, fout, cutPt, rGlobal, "",     "inc");
    process(fMB, fHI, fout, cutPt, rGlobal, "_sel", "sel");

    fout->Close();
    std::cout << "Saved biasfactor_all.root\n";

    fMB->Close();
    fHI->Close();
}
