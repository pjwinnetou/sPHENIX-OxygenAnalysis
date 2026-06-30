// Draw MB histograms from MakeBasicHistsMB.
// Run from HistMaker/Drawing/:
//   root -l drawBasicHistsMB.C
//   drawBasicHistsMB()           -- data only
//   drawBasicHistsMB(true)       -- data + MC comparison

#include "TROOT.h"
#include "TFile.h"
#include "TStyle.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TNtuple.h"
#include "TSystem.h"
#include <vector>
#include <iostream>
#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"

namespace {
struct CentralityChargeBin {
    int centrality = -1;
    double charge_low = 0.0;
    double charge_high = 0.0;
};

std::vector<CentralityChargeBin> loadCentralityChargeBins()
{
    std::vector<CentralityChargeBin> bins;
    TFile *fcent = TFile::Open("../../globalmaterial/mbdana_npart_82400.root", "READ");
    if (!fcent || fcent->IsZombie()) {
        if (fcent) fcent->Close();
        return bins;
    }

    TNtuple *tn = static_cast<TNtuple *>(fcent->Get("tn_npart"));
    if (!tn) {
        fcent->Close();
        return bins;
    }

    Float_t bin = 0.f;
    Float_t cent_low = 0.f;
    Float_t cent_high = 0.f;
    tn->SetBranchAddress("bin", &bin);
    tn->SetBranchAddress("cent_low", &cent_low);
    tn->SetBranchAddress("cent_high", &cent_high);

    const Long64_t nentries = tn->GetEntries();
    for (Long64_t i = 0; i < nentries; ++i) {
        tn->GetEntry(i);
        if (cent_low == 0.f && cent_high == 0.f) continue;
        if (cent_high <= cent_low) continue;
        const int cent_bin = static_cast<int>(bin) - 1;
        if (cent_bin < 0) continue;
        if (cent_bin == 0) {
            bins.push_back({0, static_cast<double>(cent_low), 1.0e9});
        } else {
            bins.push_back({cent_bin, cent_low, cent_high});
        }
    }

    fcent->Close();
    return bins;
}

int findCentralityBin(double mbd_charge_sum, const std::vector<CentralityChargeBin> &bins)
{
    for (const auto &bin : bins) {
        if (mbd_charge_sum >= bin.charge_low && mbd_charge_sum < bin.charge_high) {
            return bin.centrality;
        }
    }
    return -1.0;
}

TH2D *makeCentralityFromChargeHistogram(TH2D *h_charge_vs_et, const char *name)
{
    if (!h_charge_vs_et) return nullptr;

    const std::vector<CentralityChargeBin> bins = loadCentralityChargeBins();
    if (bins.empty()) return nullptr;

    TH2D *h_cent_vs_et = new TH2D(name, ";Total calo E_{T};Centrality [%]", 200, 0, 500, 100, 0, 100);
    h_cent_vs_et->SetDirectory(nullptr);

    for (int ix = 1; ix <= h_charge_vs_et->GetNbinsX(); ++ix) {
        const double mbd_charge_sum = h_charge_vs_et->GetXaxis()->GetBinCenter(ix);
        const int centrality_bin = findCentralityBin(mbd_charge_sum, bins);
        if (centrality_bin < 0) continue;

        for (int iy = 1; iy <= h_charge_vs_et->GetNbinsY(); ++iy) {
            const double weight = h_charge_vs_et->GetBinContent(ix, iy);
            if (weight <= 0.0) continue;
            const double totalcalo_et = h_charge_vs_et->GetYaxis()->GetBinCenter(iy);
            h_cent_vs_et->Fill(totalcalo_et, centrality_bin, weight);
        }
    }

    return h_cent_vs_et;
}
}

void drawBasicHistsMB(bool doComparison = false)
{
    gStyle->SetOptStat(0);
    gSystem->mkdir("plots_mb", true);

    TFile *fd = TFile::Open("../histmb_isMC0.root");
    if (!fd || fd->IsZombie()) { std::cerr << "Error: cannot open ../histmb_isMC0.root" << std::endl; return; }

    TFile *fm = nullptr;
    if (doComparison) {
        fm = TFile::Open("../histmb_isMC1.root");
        if (!fm || fm->IsZombie()) { std::cerr << "Error: cannot open ../histmb_isMC1.root" << std::endl; return; }
    }

    // ── style constants ──────────────────────────────────────────────────────
    const double sphenixposx = 0.61, sphenixposy = 0.87, sphenix_ydiff = 0.07;
    const double xpos = 0.61, ypos = 0.73, ydiff = 0.06;
    const double sphenixposx2d = 0.52, sphenixposy2d = 0.83, sphenix_ydiff2d = 0.065;

    // ── helper: single-histogram canvas ─────────────────────────────────────
    auto make1D = [&](TH1D *h, const char *sampleTag, bool isLogy = false) -> TCanvas * {
        if (!h) return nullptr;
        TCanvas *c = new TCanvas(Form("c_%s_%s", h->GetName(), sampleTag), "", 600, 500);
        c->SetTicks(1, 1);
        c->SetLeftMargin(0.13); c->SetRightMargin(0.05);
        c->SetTopMargin(0.05);  c->SetBottomMargin(0.10);
        if (isLogy) c->SetLogy();
        h->SetTitle("");
        h->SetMarkerStyle(kFullCircle); h->SetMarkerColor(kBlack);
        h->SetLineColor(kBlack); h->SetMarkerSize(1.2); h->SetLineWidth(2);
        h->GetXaxis()->CenterTitle(); h->GetYaxis()->CenterTitle();
        h->Draw("Hist");
        drawText("#bf{#it{sPHENIX}} Internal", sphenixposx, sphenixposy, 1, 21);
        drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx, sphenixposy - sphenix_ydiff, 1, 21);
        drawText("|v_{z}| < 60 cm", xpos, ypos, 1, 14);
        drawText("MBD N_{hit}^{N&S} #geq 1", xpos, ypos - ydiff, 1, 14);
        c->SaveAs(Form("plots_mb/%s.pdf", c->GetName()));
        return c;
    };

    // ── helper: data vs MC comparison canvas ────────────────────────────────
    auto make1DComp = [&](TH1D *hd, TH1D *hm, bool isLogy = false) -> TCanvas * {
        if (!hd || !hm) return nullptr;
        TCanvas *c = new TCanvas(Form("c_comp_%s", hd->GetName()), "", 600, 500);
        c->SetTicks(1, 1);
        c->SetLeftMargin(0.13); c->SetRightMargin(0.05);
        c->SetTopMargin(0.05);  c->SetBottomMargin(0.10);
        if (isLogy) c->SetLogy();

        // normalize each to unit area
        if (hd->Integral() > 0) hd->Scale(1. / hd->Integral());
        if (hm->Integral() > 0) hm->Scale(1. / hm->Integral());

        hd->SetTitle("");
        hm->SetTitle("");
        hd->SetMarkerStyle(kFullCircle); hd->SetMarkerColor(kBlack);
        hd->SetLineColor(kBlack); hd->SetMarkerSize(1.2); hd->SetLineWidth(2);
        hm->SetMarkerStyle(kOpenCircle); hm->SetMarkerColor(kRed+1);
        hm->SetLineColor(kRed+1); hm->SetMarkerSize(1.2); hm->SetLineWidth(2);

        hd->GetXaxis()->CenterTitle(); hd->GetYaxis()->CenterTitle();
        hd->GetYaxis()->SetTitle("Normalized counts");
        hd->Draw("Hist");
        hm->Draw("Hist same");

        TLegend *leg = new TLegend(xpos - 0.01, ypos - ydiff * 3.4, xpos + 0.30, ypos - ydiff * 1.4);
        leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.035);
        leg->AddEntry(hd, "Data", "l");
        leg->AddEntry(hm, "MC", "l");
        leg->Draw();

        drawText("#bf{#it{sPHENIX}} Internal", sphenixposx, sphenixposy, 1, 21);
        drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx, sphenixposy - sphenix_ydiff, 1, 21);
        drawText("|v_{z}| < 60 cm", xpos, ypos, 1, 14);
        drawText("MBD N_{hit}^{N&S} #geq 1", xpos, ypos - ydiff, 1, 14);
        c->SaveAs(Form("plots_mb/%s.pdf", c->GetName()));
        return c;
    };

    // ── helper: 2D canvas ────────────────────────────────────────────────────
    auto make2D = [&](TH2D *h, const char *sampleTag, const char *sampleLabel) -> TCanvas * {
        if (!h) return nullptr;
        TCanvas *c = new TCanvas(Form("c_%s_%s", h->GetName(), sampleTag), "", 650, 500);
        c->SetTicks(1, 1);
        c->SetLeftMargin(0.13); c->SetRightMargin(0.16);
        c->SetTopMargin(0.10);  c->SetBottomMargin(0.10);
        c->SetLogz();
        h->SetTitle("");
        h->GetXaxis()->CenterTitle(); h->GetYaxis()->CenterTitle();
        h->Draw("colz");
        drawText("#bf{#it{sPHENIX}} Internal", sphenixposx2d, sphenixposy2d, 1, 21);
        drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx2d, sphenixposy2d - sphenix_ydiff2d, 1, 21);
        drawText(sampleLabel, sphenixposx2d, sphenixposy2d - 2.0 * sphenix_ydiff2d, 1, 19);
        drawText("|v_{z}| < 60 cm", xpos, ypos-0.2, 1, 14);
        drawText("MBD N_{hit}^{N&S} #geq 1", xpos, ypos - ydiff-0.2, 1, 14);
        c->SaveAs(Form("plots_mb/%s.pdf", c->GetName()));
        return c;
    };

    // ── load data histograms ─────────────────────────────────────────────────
    TH1D *hd_vz               = (TH1D *)fd->Get("h_vz");
    TH1D *hd_vz_nhit          = (TH1D *)fd->Get("h_vz_mbd_nhit");
    TH1D *hd_mbd_charge_sum   = (TH1D *)fd->Get("h_mbd_charge_sum");
    TH1D *hd_totalemcal_et    = (TH1D *)fd->Get("h_totalemcal_et");
    TH1D *hd_totalcalo_et     = (TH1D *)fd->Get("h_totalcalo_et");
    TH2D *hd_calo_vs_mbd      = (TH2D *)fd->Get("h_totalcalo_et_vs_mbd_charge_sum");
    TH2D *hd_calo_vs_cent     = (TH2D *)fd->Get("h_totalcalo_et_vs_centrality");
    TH2D *hd_mbd_charge_sn    = (TH2D *)fd->Get("h_mbd_charge_south_vs_north");
    TH2D *hd_mbd_time_sn      = (TH2D *)fd->Get("h_mbd_time_south_vs_north");
    TH2D *hd_zdc_vs_mbd       = (TH2D *)fd->Get("h_zdc_energy_sum_vs_mbd_charge_sum");
    if (!hd_calo_vs_cent) {
        hd_calo_vs_cent = makeCentralityFromChargeHistogram(hd_calo_vs_mbd, "h_totalcalo_et_vs_centrality_data_derived");
    }

    if (hd_totalcalo_et) hd_totalcalo_et->GetXaxis()->SetTitle("Total Calo E_{T} [GeV]");

    if (doComparison) {
        // ── comparison plots ─────────────────────────────────────────────────
        TH1D *hm_vz             = (TH1D *)fm->Get("h_vz");
        TH1D *hm_vz_nhit        = (TH1D *)fm->Get("h_vz_mbd_nhit");
        TH1D *hm_mbd_charge_sum = (TH1D *)fm->Get("h_mbd_charge_sum");
        TH1D *hm_totalemcal_et  = (TH1D *)fm->Get("h_totalemcal_et");
        TH1D *hm_totalcalo_et   = (TH1D *)fm->Get("h_totalcalo_et");
        TH2D *hm_calo_vs_mbd    = (TH2D *)fm->Get("h_totalcalo_et_vs_mbd_charge_sum");
        TH2D *hm_calo_vs_cent   = (TH2D *)fm->Get("h_totalcalo_et_vs_centrality");
        TH2D *hm_mbd_charge_sn  = (TH2D *)fm->Get("h_mbd_charge_south_vs_north");
        TH2D *hm_mbd_time_sn    = (TH2D *)fm->Get("h_mbd_time_south_vs_north");
        TH2D *hm_zdc_vs_mbd     = (TH2D *)fm->Get("h_zdc_energy_sum_vs_mbd_charge_sum");
        if (!hm_calo_vs_cent) {
            hm_calo_vs_cent = makeCentralityFromChargeHistogram(hm_calo_vs_mbd, "h_totalcalo_et_vs_centrality_hijing_derived");
        }
        if (hm_totalcalo_et) hm_totalcalo_et->GetXaxis()->SetTitle("Total Calo E_{T} [GeV]");

        make1DComp(hd_vz,             hm_vz);
        make1DComp(hd_vz_nhit,        hm_vz_nhit);
        make1DComp(hd_mbd_charge_sum, hm_mbd_charge_sum, true);
        make1DComp(hd_totalemcal_et,  hm_totalemcal_et,  true);
        make1DComp(hd_totalcalo_et,   hm_totalcalo_et,   true);
        make2D(hd_calo_vs_mbd, "data", "Data");
        make2D(hd_calo_vs_cent, "data_cent", "Data");
        make2D(hd_mbd_charge_sn, "data", "Data");
        make2D(hd_mbd_time_sn, "data", "Data");
        make2D(hd_zdc_vs_mbd, "data", "Data");
        make2D(hm_calo_vs_mbd, "hijing", "Hijing");
        make2D(hm_calo_vs_cent, "hijing_cent", "Hijing");
        make2D(hm_mbd_charge_sn, "hijing", "Hijing");
        make2D(hm_mbd_time_sn, "hijing", "Hijing");
        make2D(hm_zdc_vs_mbd, "hijing", "Hijing");
    } else {
        // ── data-only plots ──────────────────────────────────────────────────
        make1D(hd_vz, "data");
        make1D(hd_vz_nhit, "data");
        make1D(hd_mbd_charge_sum, "data", true);
        make1D(hd_totalemcal_et,  "data", true);
        make1D(hd_totalcalo_et,   "data", true);
        make2D(hd_calo_vs_mbd, "data", "Data");
        make2D(hd_calo_vs_cent, "data_cent", "Data");
        make2D(hd_mbd_charge_sn, "data", "Data");
        make2D(hd_mbd_time_sn, "data", "Data");
        make2D(hd_zdc_vs_mbd, "data", "Data");
    }

    fd->Close();
    if (fm) fm->Close();
    std::cout << "Saved plots to plots_mb/" << std::endl;
}
