#include <iostream>
#include <string>
#include "TCanvas.h"
#include "TF1.h"
#include "TFile.h"
#include "TGraphAsymmErrors.h"
#include "TEfficiency.h"
#include "TMath.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TLegend.h"
#include "TLine.h"
#include "TStyle.h"
#include "TSystem.h"
#include "../Headers/basicplotutils.h"
#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"

namespace {
    const int kNSel = nCentBins + 1;   // 0 = inclusive, 1..4 = centrality classes
    std::string sel_tag(int i)   { return (i == 0) ? "all" : Form("cent%d", i - 1); }
    std::string sel_label(int i) { return (i == 0) ? "0-100%" : cent_str[i - 1]; }
    int sel_color(int i)         { return (i == 0) ? kBlack : color[i - 1]; }

    TH1D* make_eff(TFile* f, const char* num_name, const char* den_name, int isel, const char* out_name)
    {
        TH2D* hn2 = static_cast<TH2D*>(f->Get(num_name));
        TH2D* hd2 = static_cast<TH2D*>(f->Get(den_name));
        if (!hn2 || !hd2) { std::cerr << "missing " << num_name << " or " << den_name << std::endl; return nullptr; }
        const int b1 = (isel == 0) ? 1 : 20 * (isel - 1) + 1;
        const int b2 = (isel == 0) ? hd2->GetNbinsY() : 20 * (isel - 1) + 20;   // centbin 0-19, 20-39, 40-59, 60-79
        TH1D* hn = hn2->ProjectionX(Form("%s_num", out_name), b1, b2);
        TH1D* hd = hd2->ProjectionX(Form("%s_den", out_name), b1, b2);
        TH1D* he = static_cast<TH1D*>(hn->Clone(out_name));
        he->Divide(hn, hd, 1, 1, "B");
        he->SetDirectory(nullptr);
        he->SetTitle("");
        delete hn; delete hd;
        return he;
    }

    void style_eff(TH1D* h, int col, int marker, const char* xtitle)
    {
        h->SetLineColor(col); h->SetMarkerColor(col); h->SetMarkerStyle(marker); h->SetMarkerSize(1.0); h->SetLineWidth(2);
        h->GetXaxis()->SetTitle(xtitle); h->GetYaxis()->SetTitle("Jet12 trigger efficiency");
        h->GetXaxis()->CenterTitle(); h->GetYaxis()->CenterTitle();
        h->GetXaxis()->SetTitleSize(0.045); h->GetYaxis()->SetTitleSize(0.045);
        h->GetXaxis()->SetLabelSize(0.04);  h->GetYaxis()->SetLabelSize(0.04);
        h->GetYaxis()->SetTitleOffset(1.2);
        h->GetYaxis()->SetRangeUser(0.0, 1.35);
        h->GetXaxis()->SetRangeUser(5.0, 40.0);
    }

    TCanvas* new_canvas(const char* name)
    {
        TCanvas* c = new TCanvas(name, "", 700, 600);
        c->SetTicks(1, 1); c->SetLeftMargin(0.13); c->SetRightMargin(0.05); c->SetTopMargin(0.05); c->SetBottomMargin(0.12);
        return c;
    }

    void draw_labels(int r, const char* line3, const char* line4 = "")
    {
        drawText("#bf{#it{sPHENIX}} Internal", 0.17, 0.88, 1, 21);
        drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", 0.17, 0.83, 1, 21);
        drawText("MBD N&S #geq 1 + |z| < 150 cm, |v_{z}| < 60 cm", 0.17, 0.77, 1, 18);
        drawText(Form("anti-k_{t} R = %.1f, |#eta| < %.1f", kJetR[r], jet_eta_cut_r[r]), 0.52, 0.88, 1, 18);
        drawText(line3, 0.52, 0.83, 1, 18);
        if (line4[0]) drawText(line4, 0.52, 0.78, 1, 18);
    }
}

void drawTriggerEfficiency()
{
    gStyle->SetOptStat(0);
    gSystem->mkdir("plots_trigeff", true);
    TFile* fd = TFile::Open("trigeff_data_hists.root", "READ");
    if (!fd || fd->IsZombie()) { std::cerr << "Cannot open trigeff_data_hists.root (hadd out/trigeff_data_chunk*.root first)" << std::endl; return; }
    TFile* fm = TFile::Open("trigeff_mc_hists.root", "READ");
    if (!fm || fm->IsZombie()) { std::cerr << "WARNING: trigeff_mc_hists.root not found; MC curves skipped" << std::endl; fm = nullptr; }
    TFile* fo = new TFile("trigger_efficiency_curves.root", "RECREATE");

    const char* kind[2] = {"unsub", "sub"};
    const char* kind_label[2] = {"leading unsubtracted jet", "leading subtracted jet"};
    for (int r = 0; r < kNR; ++r) {
        const char* rs = kJetRSuffix[r];
        TH1D* e_live[2][kNSel]; TH1D* e_scaled[2][kNSel]; TH1D* e_mc[2][kNSel] = {{nullptr}};
        for (int k = 0; k < 2; ++k)
            for (int i = 0; i < kNSel; ++i) {
                e_live[k][i]   = make_eff(fd, Form("h_lead_%s_live_%s", kind[k], rs),   Form("h_lead_%s_all_%s", kind[k], rs), i, Form("h_trigeff_data_live_%s_%s_%s", kind[k], sel_tag(i).c_str(), rs));
                e_scaled[k][i] = make_eff(fd, Form("h_lead_%s_scaled_%s", kind[k], rs), Form("h_lead_%s_all_%s", kind[k], rs), i, Form("h_trigeff_data_scaled_%s_%s_%s", kind[k], sel_tag(i).c_str(), rs));
                if (!e_live[k][i] || !e_scaled[k][i]) return;
                fo->cd(); e_live[k][i]->Write(); e_scaled[k][i]->Write();
            }
        const char* var[2] = {"raw", "smear"};
        if (fm)
            for (int v = 0; v < 2; ++v)
                for (int i = 0; i < kNSel; ++i) {
                    e_mc[v][i] = make_eff(fm, Form("h_lead_reco_%s_trig_%s", var[v], rs), Form("h_lead_reco_%s_all_%s", var[v], rs), i, Form("h_trigeff_mc_%s_%s_%s", var[v], sel_tag(i).c_str(), rs));
                    if (e_mc[v][i]) { fo->cd(); e_mc[v][i]->Write(); }
                }

        {
            TCanvas* c = new_canvas(Form("c_trigeff_data_unsub_vs_sub_%s", rs));
            style_eff(e_live[0][0], kBlack, kFullCircle, "leading jet p_{T}^{calib} [GeV]");
            style_eff(e_live[1][0], kRed + 1, kFullSquare, "leading jet p_{T}^{calib} [GeV]");
            e_live[0][0]->Draw("EP"); e_live[1][0]->Draw("EP SAME");
            TLegend* leg = new TLegend(0.50, 0.20, 0.92, 0.34); SetLegendStyle(leg); leg->SetTextSize(0.03);
            leg->AddEntry(e_live[0][0], "Unsubtracted jet", "lep");
            leg->AddEntry(e_live[1][0], "Subtracted jet", "lep");
            leg->Draw("same");
            dashedLine(5, 1, 40, 1);
            draw_labels(r, "Jet 12 GeV live bit, 0-100%");
            c->SaveAs(Form("plots_trigeff/%s.pdf", c->GetName()));
        }
        {
            TH1D* hn_fit = static_cast<TH2D*>(fd->Get(Form("h_lead_sub_live_%s", rs)))->ProjectionX(Form("hn_fit_%s", rs));
            TH1D* hd_fit = static_cast<TH2D*>(fd->Get(Form("h_lead_sub_all_%s", rs)))->ProjectionX(Form("hd_fit_%s", rs));
            TGraphAsymmErrors* g_fit = new TGraphAsymmErrors(hn_fit, hd_fit, "cp");
            g_fit->SetName(Form("g_trigeff_data_live_sub_all_%s", rs));
            TEfficiency teff_fit(*hn_fit, *hd_fit);
            TF1 f_seed(Form("f_seed_%s", rs), "0.5*(1+TMath::Erf((x-[0])/(sqrt(2.)*[1])))", 8, 16);
            f_seed.SetParameters(10., 2.5);
            teff_fit.Fit(&f_seed, "RQ");
            const double mu0 = f_seed.GetParameter(0), sg0 = f_seed.GetParameter(1);
            TF1* f_fit = new TF1(Form("f_trigeff_data_live_sub_all_%s", rs),
                                 "0.5*(1+TMath::Erf((x-[0])/(sqrt(2.)*[1])))*TMath::Min(1.,1.-[2]*([3]-x))", 8, 40);
            f_fit->SetParNames("mu", "sigma", "s", "x1");
            f_fit->SetParameters(mu0, sg0, 0.005, mu0 + 10.);
            f_fit->SetParLimits(1, 0.5, 10.);
            f_fit->SetParLimits(2, 0., 0.05);
            f_fit->SetParLimits(3, mu0 + sg0, 40.);
            teff_fit.Fit(f_fit, "RQ");
            f_fit->SetLineColor(kRed + 1); f_fit->SetLineStyle(2); f_fit->SetLineWidth(2);
            fo->cd(); g_fit->Write(); f_fit->Write();
            std::cout << Form("%s fit: mu=%.2f sigma=%.2f s=%.4f x1=%.2f chi2/ndf=%.1f/%d", rs,
                              f_fit->GetParameter(0), f_fit->GetParameter(1), f_fit->GetParameter(2), f_fit->GetParameter(3),
                              f_fit->GetChisquare(), f_fit->GetNDF()) << std::endl;

            TCanvas* c = new_canvas(Form("c_trigeff_data_sub_fit_%s", rs));
            style_eff(e_live[1][0], kBlack, kFullCircle, "leading subtracted jet p_{T}^{calib} [GeV]");
            e_live[1][0]->Draw("EP");
            f_fit->Draw("same");
            TLegend* leg = new TLegend(0.50, 0.20, 0.92, 0.34); SetLegendStyle(leg); leg->SetTextSize(0.03);
            leg->AddEntry(e_live[1][0], "Data", "lep");
            leg->AddEntry(f_fit, "Fit: erf #times min(1, p_{0} + p_{1} p_{T})", "l");
            leg->Draw("same");
            dashedLine(5, 1, 40, 1);
            draw_labels(r, "Jet 12 GeV live bit, 0-100%");
            c->SaveAs(Form("plots_trigeff/%s.pdf", c->GetName()));
        }
        // 2) data per centrality, unsub and sub
        for (int k = 0; k < 2; ++k) {
            TCanvas* c = new_canvas(Form("c_trigeff_data_cent_%s_%s", kind[k], rs));
            TLegend* leg = new TLegend(0.60, 0.18, 0.92, 0.42); SetLegendStyle(leg); leg->SetTextSize(0.03);
            for (int i = 0; i < kNSel; ++i) {
                style_eff(e_live[k][i], sel_color(i), (i == 0) ? kOpenCircle : kFullCircle, Form("%s p_{T}^{calib} [GeV]", kind_label[k]));
                e_live[k][i]->Draw(i == 0 ? "EP" : "EP SAME");
                leg->AddEntry(e_live[k][i], sel_label(i).c_str(), "lep");
            }
            leg->Draw("same");
            dashedLine(5, 1, 40, 1);
            draw_labels(r, "Jet 12 GeV live bit");
            c->SaveAs(Form("plots_trigeff/%s.pdf", c->GetName()));
        }
        if (fm && e_mc[1][0]) {
            TCanvas* c = new_canvas(Form("c_trigeff_data_vs_mc_%s", rs));
            style_eff(e_live[1][0], kBlack, kFullCircle, "leading subtracted jet p_{T}^{calib} [GeV]");
            style_eff(e_mc[1][0], kRed + 1, kFullSquare, "leading subtracted jet p_{T}^{calib} [GeV]");
            e_mc[1][0]->GetXaxis()->SetRangeUser(5.0, 80.0); e_live[1][0]->GetXaxis()->SetRangeUser(5.0, 80.0);
            e_live[1][0]->Draw("EP"); e_mc[1][0]->Draw("EP SAME");
            TLegend* leg = new TLegend(0.50, 0.20, 0.92, 0.36); SetLegendStyle(leg); leg->SetTextSize(0.03);
            leg->AddEntry(e_live[1][0], "Data: Jet 12 GeV / MB", "lep");
            leg->AddEntry(e_mc[1][0], "MC: Jet 12 GeV / MB", "lep");
            leg->Draw("same");
            dashedLine(5, 1, 80, 1);
            draw_labels(r, "0-100%");
            c->SaveAs(Form("plots_trigeff/%s.pdf", c->GetName()));
            e_live[1][0]->GetXaxis()->SetRangeUser(5.0, 40.0);
        }
        // console summary, R=0.4
        if (r == 1) {
            std::cout << "R=0.4 data live-bit efficiency (unsub | sub), inclusive:" << std::endl;
            for (int b = 9; b <= 30; b += 2)
                std::cout << Form("  pT=%5.1f  %.3f | %.3f", e_live[0][0]->GetBinCenter(b), e_live[0][0]->GetBinContent(b), e_live[1][0]->GetBinContent(b)) << std::endl;
        }
    }
    fo->Close();
    std::cout << "Wrote trigger_efficiency_curves.root and plots_trigeff/" << std::endl;
}
