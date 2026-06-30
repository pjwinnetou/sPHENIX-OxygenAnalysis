// One-off comparison: MC MBD eff with vs without |η|<0.7 cut on leading reco.
//
// For each MC event:
//   leading_inside  = max-E reco jet with |η|<0.7 (current convention)
//   leading_anyeta  = max-E reco jet over the full event (no η cut)
// Both go through the same truth-match + JER smear; unmatched fakes kept w/o smear.
// Plot eff vs energy, all-cent and cent3 (60-80%).
//
// Output: compare_mbdeff_etacut_test.{root,pdf} (in Corrections/)

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TEfficiency.h"
#include "TFile.h"
#include "TGraphAsymmErrors.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TPad.h"
#include "TRandom3.h"
#include "TStyle.h"
#include "TTree.h"

#include "../Headers/basicplotutils.h"
#include "../Headers/analysiscuts.h"

namespace {
constexpr const char* kInputFile = "../TTrees/MC/outree_skimjet_inclusive_merged.root";
constexpr float kMatchDR = 0.3f;

struct Sel {
    TH1D* num_all{nullptr};
    TH1D* den_all{nullptr};
    TH1D* num_c3{nullptr};
    TH1D* den_c3{nullptr};
    void book(const char* tag) {
        num_all = new TH1D(Form("num_all_%s", tag),  ";leading jet E [GeV];Counts", 100, 0, 100);
        den_all = new TH1D(Form("den_all_%s", tag),  ";leading jet E [GeV];Counts", 100, 0, 100);
        num_c3  = new TH1D(Form("num_c3_%s",  tag),  ";leading jet E [GeV];Counts", 100, 0, 100);
        den_c3  = new TH1D(Form("den_c3_%s",  tag),  ";leading jet E [GeV];Counts", 100, 0, 100);
        for (TH1D* h : {num_all, den_all, num_c3, den_c3}) { h->Sumw2(); h->SetDirectory(nullptr); }
    }
    void fill(double e_smear, bool mbd_coinc, int cb, double w) {
        den_all->Fill(e_smear, w);
        if (mbd_coinc) num_all->Fill(e_smear, w);
        if (cb == nCentBins - 1) {
            den_c3->Fill(e_smear, w);
            if (mbd_coinc) num_c3->Fill(e_smear, w);
        }
    }
};
}  // namespace

void compare_mbdeff_etacut_test()
{
    TFile* f = TFile::Open(kInputFile, "READ");
    TTree* t = static_cast<TTree*>(f->Get("tree"));

    Float_t vz, truthvz, mbd_charge_sum;
    Double_t weight;
    Short_t mbd_nhits_north, mbd_nhits_south;
    Bool_t  isdijet;
    Int_t   nJetsReco, nJetsTruth;
    Float_t jet_reco_e[300], jet_reco_pt_calib[300], jet_reco_eta[300], jet_reco_phi[300];
    Float_t jet_truth_pt[300], jet_truth_eta[300], jet_truth_phi[300];
    t->SetBranchAddress("vz",                &vz);
    t->SetBranchAddress("truthvz",           &truthvz);
    t->SetBranchAddress("mbd_charge_sum",    &mbd_charge_sum);
    t->SetBranchAddress("mbd_nhits_north",   &mbd_nhits_north);
    t->SetBranchAddress("mbd_nhits_south",   &mbd_nhits_south);
    t->SetBranchAddress("weight",            &weight);
    t->SetBranchAddress("isdijet",           &isdijet);
    t->SetBranchAddress("nJetsReco",         &nJetsReco);
    t->SetBranchAddress("jet_reco_e",        jet_reco_e);
    t->SetBranchAddress("jet_reco_pt_calib", jet_reco_pt_calib);
    t->SetBranchAddress("jet_reco_eta",      jet_reco_eta);
    t->SetBranchAddress("jet_reco_phi",      jet_reco_phi);
    t->SetBranchAddress("nJetsTruth",        &nJetsTruth);
    t->SetBranchAddress("jet_truth_pt",      jet_truth_pt);
    t->SetBranchAddress("jet_truth_eta",     jet_truth_eta);
    t->SetBranchAddress("jet_truth_phi",     jet_truth_phi);

    Sel sel_inside, sel_anyeta;
    sel_inside.book("inside_eta07");
    sel_anyeta.book("any_eta");

    const double mbd_q_scale = GetMbdChargeSumScaleMC();
    static TRandom3 rng(123);

    const Long64_t n = t->GetEntries();
    std::cout << "compare_mbdeff_etacut_test: " << n << " entries\n";

    auto match_and_smear = [&](int leadidx, bool coinc, double& e_out) {
        if (leadidx < 0) return false;
        int   bestit = -1;
        float bestdist = kMatchDR;
        for (int it = 0; it < nJetsTruth; ++it) {
            double dphi = jet_reco_phi[leadidx] - jet_truth_phi[it];
            while (dphi >  M_PI) dphi -= 2.0 * M_PI;
            while (dphi < -M_PI) dphi += 2.0 * M_PI;
            double d;
            if (coinc) {
                const double deta = jet_reco_eta[leadidx] - jet_truth_eta[it];
                d = std::sqrt(dphi * dphi + deta * deta);
            } else {
                d = std::abs(dphi);
            }
            if (d < bestdist) { bestdist = d; bestit = it; }
        }
        if (bestit < 0) {
            e_out = jet_reco_e[leadidx];
            return true;
        }
        const double truth_e = jet_truth_pt[bestit] * std::cosh(jet_truth_eta[bestit]);
        e_out = jet_reco_e[leadidx] + rng.Gaus(0.0, kAdditionalJERSmear * truth_e);
        if (e_out < 0.0) e_out = 0.0;
        return true;
    };

    for (Long64_t i = 0; i < n; ++i) {
        t->GetEntry(i);
        if (i % 2000000 == 0) std::cout << "  entry " << i << "/" << n << std::endl;

        // dijet0 nominal: no isdijet cut
        const bool vertex_exists = (vz > -990.0f);
        const bool mbd_coinc = vertex_exists && (mbd_nhits_north > 0) && (mbd_nhits_south > 0);
        const double w = static_cast<double>(weight);
        if (!(w > 0.0) || !std::isfinite(w)) continue;

        // Leading inside |η|<0.7
        int leadidx_in = -1;
        float maxe_in = -1.0f;
        for (int ir = 0; ir < nJetsReco; ++ir) {
            if (std::abs(jet_reco_eta[ir]) >= 0.7f) continue;
            if (jet_reco_e[ir] > maxe_in) { maxe_in = jet_reco_e[ir]; leadidx_in = ir; }
        }

        // Leading any η
        int leadidx_any = -1;
        float maxe_any = -1.0f;
        for (int ir = 0; ir < nJetsReco; ++ir) {
            if (jet_reco_e[ir] > maxe_any) { maxe_any = jet_reco_e[ir]; leadidx_any = ir; }
        }

        const int cb = FindCentBinMC(mbd_charge_sum);

        double e_in;
        if (match_and_smear(leadidx_in, mbd_coinc, e_in)) sel_inside.fill(e_in, mbd_coinc, cb, w);
        double e_any;
        if (match_and_smear(leadidx_any, mbd_coinc, e_any)) sel_anyeta.fill(e_any, mbd_coinc, cb, w);
    }
    f->Close();

    // Compute efficiencies via TEfficiency
    auto eff_graph = [](TH1D* num, TH1D* den, const char* name) {
        TGraphAsymmErrors* g = new TGraphAsymmErrors();
        g->SetName(name);
        for (int b = 1; b <= num->GetNbinsX(); ++b) {
            const double d = den->GetBinContent(b);
            if (d <= 0) continue;
            const double n = num->GetBinContent(b);
            const double r = n / d;
            const double e = TEfficiency::ClopperPearson((int)d, (int)n, 0.683, true) - r;
            const double el = r - TEfficiency::ClopperPearson((int)d, (int)n, 0.683, false);
            g->SetPoint(g->GetN(), num->GetBinCenter(b), r);
            g->SetPointError(g->GetN()-1, 0,0, std::max(0., el), std::max(0., e));
        }
        return g;
    };

    auto eff_hist = [](TH1D* num, TH1D* den, const char* name) {
        TH1D* h = (TH1D*)num->Clone(name); h->Reset(); h->SetDirectory(nullptr);
        for (int b = 1; b <= num->GetNbinsX(); ++b) {
            const double d = den->GetBinContent(b);
            if (d <= 0) continue;
            const double n = num->GetBinContent(b);
            h->SetBinContent(b, n / d);
            h->SetBinError(b, std::sqrt((n / d) * (1.0 - n / d) / d));
        }
        return h;
    };

    TH1D* h_eff_all_in  = eff_hist(sel_inside.num_all, sel_inside.den_all, "h_eff_all_inside");
    TH1D* h_eff_all_any = eff_hist(sel_anyeta.num_all, sel_anyeta.den_all, "h_eff_all_anyeta");
    TH1D* h_eff_c3_in   = eff_hist(sel_inside.num_c3,  sel_inside.den_c3,  "h_eff_c3_inside");
    TH1D* h_eff_c3_any  = eff_hist(sel_anyeta.num_c3,  sel_anyeta.den_c3,  "h_eff_c3_anyeta");

    TFile* fout = TFile::Open("compare_mbdeff_etacut_test.root", "RECREATE");
    h_eff_all_in->Write(); h_eff_all_any->Write();
    h_eff_c3_in ->Write(); h_eff_c3_any ->Write();
    sel_inside.num_all->Write(); sel_inside.den_all->Write();
    sel_inside.num_c3 ->Write(); sel_inside.den_c3 ->Write();
    sel_anyeta.num_all->Write(); sel_anyeta.den_all->Write();
    sel_anyeta.num_c3 ->Write(); sel_anyeta.den_c3 ->Write();
    fout->Close();

    // Draw: 1 canvas, 2 panels (all-cent + cent3)
    gStyle->SetOptStat(0);
    TCanvas* c = new TCanvas("c_etacut", "", 1200, 600);
    c->Divide(2, 1);

    auto setup = [](TH1D* h, int color, int marker) {
        h->SetLineColor(color); h->SetMarkerColor(color); h->SetMarkerStyle(marker);
        h->SetMarkerSize(1.2); h->SetLineWidth(2);
        h->GetXaxis()->SetRangeUser(10, 80);
        h->GetYaxis()->SetRangeUser(0.7, 1.05);
        h->GetXaxis()->SetTitle("leading reco jet E [GeV]");
        h->GetYaxis()->SetTitle("MBD efficiency");
        h->SetTitle("");
    };

    c->cd(1);
    setup(h_eff_all_in,  kBlack, 20); setup(h_eff_all_any, kRed+1, 21);
    h_eff_all_in->Draw("E1");
    h_eff_all_any->Draw("E1 SAME");
    {
        TLegend* l = new TLegend(0.45, 0.20, 0.85, 0.35);
        l->SetBorderSize(0); l->SetFillStyle(0); l->SetTextSize(0.035);
        l->AddEntry((TObject*)nullptr, "0-100%", "");
        l->AddEntry(h_eff_all_in,  "leading in |#eta|<0.7", "lp");
        l->AddEntry(h_eff_all_any, "leading any #eta",     "lp");
        l->Draw();
    }

    c->cd(2);
    setup(h_eff_c3_in,  kBlack, 20); setup(h_eff_c3_any, kRed+1, 21);
    h_eff_c3_in->GetYaxis()->SetRangeUser(0.85, 1.02);
    h_eff_c3_in->Draw("E1");
    h_eff_c3_any->Draw("E1 SAME");
    {
        TLegend* l = new TLegend(0.45, 0.20, 0.85, 0.35);
        l->SetBorderSize(0); l->SetFillStyle(0); l->SetTextSize(0.035);
        l->AddEntry((TObject*)nullptr, "60-80% (cent3)", "");
        l->AddEntry(h_eff_c3_in,  "leading in |#eta|<0.7", "lp");
        l->AddEntry(h_eff_c3_any, "leading any #eta",     "lp");
        l->Draw();
    }

    c->SaveAs("compare_mbdeff_etacut_test.pdf");
    std::cout << "Wrote compare_mbdeff_etacut_test.{root,pdf}\n";

    // Quick numerical table for cent3 at E=15, 25, 40
    printf("\n=== cent3 MBD eff vs E: leading-in-|η|<0.7 vs leading-any-η ===\n");
    printf("%-8s %-15s %-15s %-12s\n", "E [GeV]", "eff (|η|<0.7)", "eff (any η)", "Δ");
    for (double e : {15., 25., 40.}) {
        int b = h_eff_c3_in->FindBin(e);
        double v_in = h_eff_c3_in ->GetBinContent(b);
        double v_an = h_eff_c3_any->GetBinContent(b);
        printf("%-8.1f %-15.4f %-15.4f %+.4f\n", e, v_in, v_an, v_an - v_in);
    }
}
