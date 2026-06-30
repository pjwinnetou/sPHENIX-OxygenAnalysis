// draw_oo_mc_spectra.C
// O+O MC inclusive jet reco pT spectrum, one color per trigger-biased sample.
// Style mirrors pp spectraQA_0mrad_noVzCut_noTrim.pdf.
// Cuts: |vz|<60 cm, MBD nhits S&N>=1, |eta_jet|<0.7, no reco pT cut.
// Weight: event weight * calo-ET reweight.

#include <algorithm>
#include <cmath>
#include <iostream>

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TLine.h"
#include "TPad.h"
#include "TString.h"
#include "TStyle.h"

#include "../Headers/analysiscuts.h"
#include "../Headers/basicplotutils.h"
#include "../Headers/caloetreweight.h"
#include "../Headers/jettreesetup.h"
#include "../Headers/truth_sumet_weight.h"
#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"

namespace {

static const char* kMCDir =
    "/sphenix/user/jpark4/Analysis/Oxygen/sPHENIX-OxygenAnalysis/TTrees/MC/";

// Trigger-biased sample names (individual files).
static const int kNSamp = 6;
static const char* kSampTag[kNSamp] = {"jet5", "jet12", "jet20", "jet30", "jet40", "jet50"};

// Colors: [0] = All (merged), [1..6] = individual samples.
static const int kColor[kNSamp + 1] = {
    kBlack, kRed+1, kOrange+7, kGreen+2, kBlue+1, kViolet+1, kMagenta+1
};

// Load vz reweight histogram (data/MC vz ratio).
TH1D* load_vz_weight()
{
    TFile* f = TFile::Open(
        "/sphenix/user/jpark4/Analysis/Oxygen/sPHENIX-OxygenAnalysis/Corrections/weightoutput/out_weights_datamc_vzweight_dijet0.root",
        "READ");
    if (!f || f->IsZombie()) {
        std::cerr << "WARNING: cannot open vz weight file, vz reweight disabled\n";
        if (f) f->Close();
        return nullptr;
    }
    TH1D* htmp = static_cast<TH1D*>(f->Get("h_vz_ratio"));
    if (!htmp) {
        std::cerr << "WARNING: h_vz_ratio not found, vz reweight disabled\n";
        f->Close();
        return nullptr;
    }
    TH1D* h = static_cast<TH1D*>(htmp->Clone("h_vz_ratio_cached"));
    h->SetDirectory(nullptr);
    f->Close();
    return h;
}

// Fill one histogram from a given tree (already jettreesetup'd).
void fill_hist(TTree* t, TH1D* h, const char* label, TH1D* h_vz_ratio, TH1D* h_mbd_ratio, float vz_cut_val = 60.f)
{
    const Long64_t n = t->GetEntries();
    for (Long64_t i = 0; i < n; ++i) {
        t->GetEntry(i);
        if (i % 500000 == 0)
            std::cout << label << ": " << i << "/" << n
                      << " (" << Form("%.1f", 100.0*i/n) << "%)\n";
        if (std::abs(vz) > vz_cut_val) continue;
        if (!PassAnalysisMbdNhitCut(mbd_nhits_south, mbd_nhits_north)) continue;
        double w_vz = 1.0;
        if (h_vz_ratio) {
            const double wv = h_vz_ratio->GetBinContent(h_vz_ratio->FindBin(vz));
            if (wv > 0.0) w_vz = wv;
        }
        double w_mbd = 1.0;
        if (h_mbd_ratio) {
            const double wm = h_mbd_ratio->GetBinContent(h_mbd_ratio->FindBin(mbd_charge_sum * GetMbdChargeSumScaleMC()));
            if (wm > 0.0) w_mbd = wm;
        }
        // Calo-ET truth-smear weight is weight #1; vz + MBD ratios follow.
        const double w_calo = GetTruthSumETSmearWeight(static_cast<double>(totaltruth_et));
        const double wtot = weight * w_calo * w_vz * w_mbd;
        for (int j = 0; j < nJetsReco; ++j) {
            if (jet_reco_e[j] < 0.0) continue;
            if (std::abs(jet_reco_eta[j]) >= jet_eta_cut) continue;
            h->Fill(jet_reco_pt_calib[j], wtot);
        }
    }
}

} // namespace

void make_mc_sample_stack(float vz_cut_val = 60.f)
{
    gStyle->SetOptStat(0);

    // ── Load vz reweight ─────────────────────────────────────────────────────
    TH1D* h_vz_ratio = load_vz_weight();

    // ── Load MBD charge sum reweight ─────────────────────────────────────────
    TH1D* h_mbd_ratio = nullptr;
    {
        TFile* fmbd = TFile::Open("../Corrections/plots_jet_centrality/ratio_mbd_charge_sum.root", "READ");
        if (fmbd && !fmbd->IsZombie()) {
            TH1D* htmp = static_cast<TH1D*>(fmbd->Get("h_ratio_mbd_charge_sum"));
            if (htmp) { h_mbd_ratio = static_cast<TH1D*>(htmp->Clone("h_mbd_ratio_stack")); h_mbd_ratio->SetDirectory(nullptr); }
            fmbd->Close();
        }
        if (!h_mbd_ratio) std::cerr << "WARNING: cannot load h_ratio_mbd_charge_sum; MBD weight = 1\n";
    }

    // ── Book histograms ──────────────────────────────────────────────────────
    const int   kNbins = 200;
    const double kXlo  = 0.0, kXhi = 100.0;

    TH1D* hAll = new TH1D("hAll", "", kNbins, kXlo, kXhi);
    hAll->SetDirectory(nullptr); hAll->Sumw2();

    TH1D* hSamp[kNSamp];
    for (int is = 0; is < kNSamp; ++is) {
        hSamp[is] = new TH1D(Form("h_%s", kSampTag[is]), "", kNbins, kXlo, kXhi);
        hSamp[is]->SetDirectory(nullptr); hSamp[is]->Sumw2();
    }

    // ── Fill "All" from merged file ──────────────────────────────────────────
    {
        TFile* f = TFile::Open(Form("%soutree_skimjet_inclusive_merged.root", kMCDir), "READ");
        TTree* t = f ? static_cast<TTree*>(f->Get("tree")) : nullptr;
        if (!t) { std::cerr << "ERROR: cannot open merged MC file\n"; return; }
        jettreesetup(t, true);
        fill_hist(t, hAll, "All", h_vz_ratio, h_mbd_ratio, vz_cut_val);
        f->Close();
    }

    // ── Fill individual trigger-biased samples ───────────────────────────────
    for (int is = 0; is < kNSamp; ++is) {
        TFile* f = TFile::Open(
            Form("%soutree_skimjet_inclusive_%s.root", kMCDir, kSampTag[is]), "READ");
        TTree* t = f ? static_cast<TTree*>(f->Get("tree")) : nullptr;
        if (!t) {
            std::cerr << "ERROR: cannot open " << kSampTag[is] << " MC file\n";
            if (f) f->Close();
            continue;
        }
        jettreesetup(t, true);
        fill_hist(t, hSamp[is], kSampTag[is], h_vz_ratio, h_mbd_ratio, vz_cut_val);
        f->Close();
    }

    // ── Style ────────────────────────────────────────────────────────────────
    hAll->SetLineColor(kColor[0]); hAll->SetLineWidth(2);
    hAll->SetFillStyle(0); hAll->SetMarkerSize(0);
    for (int is = 0; is < kNSamp; ++is) {
        hSamp[is]->SetLineColor(kColor[is + 1]);
        hSamp[is]->SetLineWidth(2); hSamp[is]->SetFillStyle(0);
        hSamp[is]->SetMarkerStyle(kFullCircle); hSamp[is]->SetMarkerSize(0.7);
        hSamp[is]->SetMarkerColor(kColor[is + 1]);
    }

    // ── Y-range (same 1e6/1e-6 as current spectraQA) ────────────────────────
    hAll->GetXaxis()->SetRangeUser(5.0, 100.0);
    double ymax = hAll->GetMaximum(), ymin = 1e99;
    for (int b = hAll->FindBin(5.0); b <= hAll->FindBin(99.9); ++b) {
        const double v = hAll->GetBinContent(b);
        if (v > 0.0 && v < ymin) ymin = v;
    }
    for (int is = 0; is < kNSamp; ++is) {
        hSamp[is]->GetXaxis()->SetRangeUser(5.0, 100.0);
        ymax = std::max(ymax, hSamp[is]->GetMaximum());
        for (int b = hSamp[is]->FindBin(5.0); b <= hSamp[is]->FindBin(99.9); ++b) {
            const double v = hSamp[is]->GetBinContent(b);
            if (v > 0.0 && v < ymin) ymin = v;
        }
    }
    if (ymax <= 0.0) ymax = 1.0;
    if (ymin >= 1e99) ymin = 1e-6;
    hAll->SetMaximum(ymax * 1e6);
    hAll->SetMinimum(ymin * 1e-6);

    // ── Canvas ───────────────────────────────────────────────────────────────
    const double kTopFrac = 0.72, kBotFrac = 0.28;
    const double sf = kTopFrac / kBotFrac;

    TCanvas* c = new TCanvas("c_oo_mc_spectra", "OO MC spectra", 800, 900);
    c->SetFillColor(0);

    // Top pad
    TPad* pTop = new TPad("pTop", "", 0.0, kBotFrac, 1.0, 1.0);
    pTop->SetLeftMargin(0.13); pTop->SetRightMargin(0.05);
    pTop->SetBottomMargin(0.02); pTop->SetTopMargin(0.06);
    pTop->SetTicks(1, 1); pTop->SetLogy();
    pTop->Draw(); pTop->cd();

    hAll->GetXaxis()->SetLabelSize(0);
    hAll->GetXaxis()->SetTitleSize(0);
    hAll->GetYaxis()->SetTitle("Counts");
    hAll->GetYaxis()->SetTitleSize(0.055);
    hAll->GetYaxis()->SetTitleOffset(1.0);
    hAll->GetYaxis()->CenterTitle();
    hAll->Draw("HIST");
    for (int is = 0; is < kNSamp; ++is) hSamp[is]->Draw("PE same");
    hAll->Draw("HIST same");

    TLegend* leg = new TLegend(0.74, 0.48, 0.99, 0.88);
    SetLegendStyle(leg);
    leg->AddEntry(hAll, "All", "l");
    for (int is = 0; is < kNSamp; ++is) leg->AddEntry(hSamp[is], kSampTag[is], "lp");
    leg->Draw("same");

    // Labels (left column)
    const double lx = 0.35, ly = 0.84, dy = 0.052;
    drawText("#bf{#it{sPHENIX}} Internal", lx, ly,       1, 18);
    drawText("O+O #sqrt{s_{NN}} = 200 GeV",lx, ly-dy,    1, 16);
    drawText("|#eta^{jet}| < 0.7",          lx, ly-2*dy,  1, 16);
    drawText(Form("|v_{z}| < %.0f cm", vz_cut_val), lx, ly-dy*3, 1, 16);

    // Bottom pad (ratio sample / All)
    c->cd();
    TPad* pBot = new TPad("pBot", "", 0.0, 0.0, 1.0, kBotFrac);
    pBot->SetLeftMargin(0.13); pBot->SetRightMargin(0.05);
    pBot->SetTopMargin(0.02); pBot->SetBottomMargin(0.32);
    pBot->SetTicks(1, 1);
    pBot->Draw(); pBot->cd();

    bool firstRat = true;
    for (int is = 0; is < kNSamp; ++is) {
        TH1D* hRat = static_cast<TH1D*>(hSamp[is]->Clone(Form("hRat_%d", is)));
        hRat->SetDirectory(nullptr);
        hRat->Divide(hAll);
        hRat->SetLineWidth(2); hRat->SetMarkerSize(0); hRat->SetFillStyle(0);
        if (firstRat) {
            hRat->GetXaxis()->SetRangeUser(5.0, 100.0);
            hRat->GetXaxis()->SetTitle("p_{T}^{reco calib.} [GeV]");
            hRat->GetXaxis()->SetTitleOffset(0.95);
            hRat->GetXaxis()->SetTitleSize(0.04 * sf);
            hRat->GetXaxis()->SetLabelSize(0.035 * sf);
            hRat->GetXaxis()->CenterTitle();
            hRat->GetYaxis()->SetTitle("Fraction");
            hRat->GetYaxis()->SetTitleOffset(0.4);
            hRat->GetYaxis()->SetTitleSize(0.04 * sf);
            hRat->GetYaxis()->SetLabelSize(0.035 * sf);
            hRat->GetYaxis()->SetNdivisions(505);
            hRat->GetYaxis()->CenterTitle();
            hRat->SetMinimum(0.0); hRat->SetMaximum(1.1);
            hRat->Draw("HIST");
            firstRat = false;
        } else {
            hRat->Draw("HIST same");
        }
    }

    TLine* unity = new TLine(5.0, 1.0, 100.0, 1.0);
    unity->SetLineColor(kBlack); unity->SetLineStyle(1);
    unity->Draw("same");

    const char* outpdf = Form("oo_mc_spectra_vz%.0f_noTrim.pdf", vz_cut_val);
    c->SaveAs(outpdf);
    std::cout << "make_mc_sample_stack: done -> " << outpdf << "\n";
    delete c;
}
