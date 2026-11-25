#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TPad.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TTree.h"

#include "../Headers/analysiscuts.h"
#include "../Headers/basicplotutils.h"
#include "../Headers/caloetreweight.h"
#include "../Headers/jettreesetup.h"
#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"

namespace {
constexpr double kPtMin = 19.0;
constexpr double kEtaMax = 0.7;
constexpr int kNBins = 120;
constexpr double kXMin = -0.5;
constexpr double kXMax = 2.5;
constexpr int kNSel = nCentBins + 1;

const char* sel_name(int isel)
{
  return isel == 0 ? "all" : Form("cent%d", isel - 1);
}

const char* sel_label(int isel)
{
  if (isel == 0) return "0-100%";
  return cent_str[isel - 1].c_str();
}

TH1D* book_hist(const char* name)
{
  TH1D* h = new TH1D(name, ";EMCal energy fraction;Jets", kNBins, kXMin, kXMax);
  h->Sumw2();
  return h;
}

void normalize(TH1D* h)
{
  if (!h) return;
  const double integral = h->Integral(0, h->GetNbinsX() + 1);
  if (integral > 0.0) h->Scale(1.0 / integral);
}

double get_vz_weight(TH1D* h, double x)
{
  if (!h) return 1.0;
  const double w = h->GetBinContent(h->FindBin(x));
  return w > 0.0 ? w : 1.0;
}

TH1D* get_clone(TFile* f, const char* name)
{
  TH1D* h = static_cast<TH1D*>(f->Get(name));
  if (!h) return nullptr;
  TH1D* c = static_cast<TH1D*>(h->Clone(Form("%s_draw", name)));
  c->SetDirectory(nullptr);
  return c;
}
}

void draw_emfrac_skim_extended(bool applyETWeight = true, bool applyVZWeight = true)
{
  gStyle->SetOptStat(0);
  gSystem->mkdir("plots_emfrac_extended", true);

  // [R][dijet][isel]
  TH1D* h_data[kNR][2][kNSel];
  TH1D* h_mc  [kNR][2][kNSel];
  for (int r = 0; r < kNR; ++r) {
    const char* rs = kJetRSuffix[r];
    for (int dijet = 0; dijet < 2; ++dijet) {
      for (int isel = 0; isel < kNSel; ++isel) {
        h_data[r][dijet][isel] = book_hist(Form("h_emfrac_data_dijet%d_%s_%s", dijet, sel_name(isel), rs));
        h_mc  [r][dijet][isel] = book_hist(Form("h_emfrac_mc_dijet%d_%s_%s",   dijet, sel_name(isel), rs));
      }
    }
  }

  TFile* fdata = TFile::Open("../Skimmer/outree_skimjet_data_trigger_jet12_merged.root", "READ");
  if (!fdata || fdata->IsZombie()) {
    std::cerr << "ERROR: cannot open data skim" << std::endl;
    return;
  }
  TTree* tdata = static_cast<TTree*>(fdata->Get("tree"));
  if (!tdata) {
    std::cerr << "ERROR: missing data tree" << std::endl;
    fdata->Close();
    return;
  }

  jettreesetup(tdata, false);
  const Long64_t ndata = tdata->GetEntries();
  for (Long64_t i = 0; i < ndata; ++i) {
    tdata->GetEntry(i);
    if (i % 100000 == 0) {
      std::cout << "data: " << i << " / " << ndata << " (" << Form("%.1f", 100.0 * i / ndata) << "%)" << std::endl;
    }
    if (!PassAnalysisEventCut(vz, mbd_nhits_south, mbd_nhits_north, mbd_charge_sum)) continue;

    const int cent = FindCentBin(mbd_charge_sum);
    for (int r = 0; r < kNR; ++r) {
      for (int j = 0; j < nJetsSub[r]; ++j) {
        if (ApplyOOInSituJESCorrection(jet_sub_calib_pt[r][j]) <= kPtMin) continue;
        if (std::abs(jet_sub_eta[r][j]) >= kEtaMax) continue;
        if (jet_sub_mbd_time[r][j] <= jet_time_cut_low || jet_sub_mbd_time[r][j] >= jet_time_cut_high) continue;

        for (int dijet = 0; dijet < 2; ++dijet) {
          if (dijet == 1 && !isdijet[r]) continue;
          h_data[r][dijet][0]->Fill(jet_sub_emcalfrac[r][j]);
          if (cent >= 0 && cent < nCentBins) h_data[r][dijet][cent + 1]->Fill(jet_sub_emcalfrac[r][j]);
        }
      }
    }
  }
  fdata->Close();

  TH1D* h_vz_ratio[2] = {nullptr, nullptr};
  TH1D* h_mbd_ratio = nullptr;
  if (applyVZWeight) {
    for (int dijet = 0; dijet < 2; ++dijet) {
      TFile* fw = TFile::Open(Form("../Corrections/weightoutput/out_weights_datamc_vzweight_dijet%d.root", dijet), "READ");
      if (!fw || fw->IsZombie()) {
        std::cerr << "WARNING: cannot open vz weight for dijet" << dijet << "; using weight 1" << std::endl;
        if (fw) fw->Close();
        continue;
      }
      TH1D* htmp = static_cast<TH1D*>(fw->Get("h_vz_ratio"));
      if (htmp) {
        h_vz_ratio[dijet] = static_cast<TH1D*>(htmp->Clone(Form("h_vz_ratio_dijet%d_clone", dijet)));
        h_vz_ratio[dijet]->SetDirectory(nullptr);
      }
      fw->Close();
    }
  }
  {
    TFile* fmbd = TFile::Open("../Corrections/plots_jet_centrality/ratio_mbd_charge_sum.root", "READ");
    if (fmbd && !fmbd->IsZombie()) {
      TH1D* htmp = static_cast<TH1D*>(fmbd->Get("h_ratio_mbd_charge_sum"));
      if (htmp) {
        h_mbd_ratio = static_cast<TH1D*>(htmp->Clone("h_mbd_ratio_extended"));
        h_mbd_ratio->SetDirectory(nullptr);
      }
      fmbd->Close();
    }
  }

  TFile* fmc = TFile::Open("../TTrees/MC/outree_skimjet_inclusive_merged.root", "READ");
  if (!fmc || fmc->IsZombie()) {
    std::cerr << "ERROR: cannot open MC skim" << std::endl;
    return;
  }
  TTree* tmc = static_cast<TTree*>(fmc->Get("tree"));
  if (!tmc) {
    std::cerr << "ERROR: missing MC tree" << std::endl;
    fmc->Close();
    return;
  }

  jettreesetup(tmc, true);
  const Long64_t nmc = tmc->GetEntries();
  for (Long64_t i = 0; i < nmc; ++i) {
    tmc->GetEntry(i);
    if (i % 100000 == 0) {
      std::cout << "mc: " << i << " / " << nmc << " (" << Form("%.1f", 100.0 * i / nmc) << "%)" << std::endl;
    }
    if (!PassAnalysisEventCut(vz, mbd_nhits_south, mbd_nhits_north, mbd_charge_sum)) continue;

    const int cent = FindCentBinMC(mbd_charge_sum);
    for (int r = 0; r < kNR; ++r) {
      for (int dijet = 0; dijet < 2; ++dijet) {
        if (dijet == 1 && !isdijet[r]) continue;
        double w = weight;
        if (applyVZWeight) w *= get_vz_weight(h_vz_ratio[dijet], vz);
        if (h_mbd_ratio) w *= get_vz_weight(h_mbd_ratio, mbd_charge_sum * GetMbdChargeSumScaleMC());
        if (w == 0.0) continue;

        for (int j = 0; j < nJetsReco[r]; ++j) {
          if (jet_reco_e[r][j] < 0.0) continue;
          if (jet_reco_pt_calib[r][j] <= kPtMin) continue;
          if (std::abs(jet_reco_eta[r][j]) >= kEtaMax) continue;

          h_mc[r][dijet][0]->Fill(jetfrac_emcal[r][j], w);
          if (cent >= 0 && cent < nCentBins) h_mc[r][dijet][cent + 1]->Fill(jetfrac_emcal[r][j], w);
        }
      }
    }
  }
  fmc->Close();
  delete h_mbd_ratio;

  TFile* fout = TFile::Open("emfrac_skim_extended.root", "RECREATE");
  for (int r = 0; r < kNR; ++r) {
    for (int dijet = 0; dijet < 2; ++dijet) {
      for (int isel = 0; isel < kNSel; ++isel) {
        h_data[r][dijet][isel]->Write();
        h_mc  [r][dijet][isel]->Write();
      }
    }
  }
  fout->Close();

  const int colors[kNSel] = {kBlack, kRed + 1, kBlue + 1, kGreen + 2, kMagenta + 1};
  for (int r = 0; r < kNR; ++r) {
    const char* rs = kJetRSuffix[r];
    const float r_val = kJetR[r];
    for (int dijet = 0; dijet < 2; ++dijet) {
      TCanvas* c = new TCanvas(Form("c_emfrac_skim_extended_dijet%d_%s", dijet, rs), "", 1300, 820);
      c->Divide(3, 2, 0.001, 0.001);
      for (int isel = 0; isel < kNSel; ++isel) {
        c->cd(isel + 1);
        gPad->SetLeftMargin(0.14);
        gPad->SetRightMargin(0.04);
        gPad->SetTopMargin(0.07);
        gPad->SetBottomMargin(0.13);
        gPad->SetLogy();

        TH1D* hd = static_cast<TH1D*>(h_data[r][dijet][isel]->Clone(Form("hd_draw_dijet%d_%d_%s", dijet, isel, rs)));
        TH1D* hm = static_cast<TH1D*>(h_mc  [r][dijet][isel]->Clone(Form("hm_draw_dijet%d_%d_%s", dijet, isel, rs)));
        hd->SetDirectory(nullptr);
        hm->SetDirectory(nullptr);
        normalize(hd);
        normalize(hm);

        hd->SetMarkerStyle(kFullCircle);
        hd->SetMarkerSize(0.75);
        hd->SetMarkerColor(colors[isel]);
        hd->SetLineColor(colors[isel]);
        hm->SetLineColor(kOrange + 7);
        hm->SetLineWidth(2);
        hm->SetFillColorAlpha(kOrange - 3, 0.35);

        const double ymax = std::max(hd->GetMaximum(), hm->GetMaximum());
        TH1D* frame = new TH1D(Form("frame_dijet%d_%d_%s", dijet, isel, rs), "", kNBins, kXMin, kXMax);
        frame->SetDirectory(nullptr);
        frame->GetXaxis()->SetTitle("EMCal energy fraction");
        frame->GetYaxis()->SetTitle("Normalized jets");
        frame->GetXaxis()->CenterTitle();
        frame->GetYaxis()->CenterTitle();
        frame->GetYaxis()->SetRangeUser(1e-5, std::max(0.05, ymax * 8.0));
        frame->Draw();
        hm->Draw("HIST same");
        hd->Draw("EP same");

        TLegend* leg = new TLegend(0.58, 0.72, 0.92, 0.88);
        SetLegendStyle(leg);
        leg->SetTextSize(0.04);
        leg->AddEntry(hd, "Data", "pe");
        leg->AddEntry(hm, "MC", "f");
        leg->Draw("same");

        drawText(sel_label(isel), 0.18, 0.86, 1, 16);
        drawText(Form("dijet%d", dijet), 0.18, 0.80, 1, 15);
        drawText("Data: timing cut", 0.18, 0.74, 1, 14);
        drawText("MC: no timing branch", 0.18, 0.68, 1, 14);

        delete leg;
      }
      c->cd(6);
      drawText("#bf{#it{sPHENIX}} Internal", 0.15, 0.84, 1, 22);
      drawText("O+O #sqrt{s_{NN}} = 200 GeV", 0.15, 0.76, 1, 18);
      drawText("p_{T}^{jet} > 19 GeV", 0.15, 0.68, 1, 17);
      drawText("|#eta^{jet}| < 0.7", 0.15, 0.60, 1, 17);
      drawText(Form("anti-k_{t} R=%.1f", r_val), 0.15, 0.53, 1, 17);
      drawText(Form("Data timing: %.0f < t^{jet}_{MBD} < %.0f ns", jet_time_cut_low, jet_time_cut_high), 0.15, 0.45, 1, 16);
      c->SaveAs(Form("plots_emfrac_extended/c_emfrac_skim_extended_dijet%d_%s_data_mc_cent.pdf", dijet, rs));
    }
  }

  std::cout << "Wrote CrossChecks/emfrac_skim_extended.root and per-R/dijet PDFs in plots_emfrac_extended/" << std::endl;
}
