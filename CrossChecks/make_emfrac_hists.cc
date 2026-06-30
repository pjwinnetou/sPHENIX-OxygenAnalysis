// Fill MC EMCal fraction histograms for draw_emfrac_comparison.C: integrated
// (h_emcalfrac_mc_all) and per-centrality (h_emcalfrac_mc_cent*) in
// emfrac_mc_dijet{0,1}.root. Data histograms come from HistMaker ROOT files.

#include <cmath>
#include <iostream>

#include "TFile.h"
#include "TH1D.h"
#include "TTree.h"

#include "../Headers/analysiscuts.h"
#include "../Headers/basicplotutils.h"
#include "../Headers/caloetreweight.h"
#include "../Headers/jettreesetup.h"
#include "../Headers/truth_sumet_weight.h"

namespace {
constexpr double kPtMin = 19.0;
constexpr double kPtMax = 70.0;
constexpr int kNBins = 100;
constexpr double kFracLo = 0.0;
constexpr double kFracHi = 1.0;

// Same edges as HistMaker/MakeBasicHistsJets.cpp (h_sub_jet_emcalfrac_timecut_ptbin_*).
constexpr double kEmfracPtEdges[] = {19.0, 25.0, 30.0, 40.0, 50.0, 60.0, 70.0};
constexpr int kNEmfracPtBins = sizeof(kEmfracPtEdges) / sizeof(kEmfracPtEdges[0]) - 1;

int emfrac_pt_bin(double pt)
{
  if (pt < kPtMin || pt >= kPtMax) return -1;
  for (int i = 0; i < kNEmfracPtBins; ++i) {
    if (pt >= kEmfracPtEdges[i] && pt < kEmfracPtEdges[i + 1]) return i;
  }
  return -1;
}

TH1D *book_hist(const char *name)
{
  TH1D *h = new TH1D(name, ";EMCal energy fraction;Weighted counts",
                     kNBins, kFracLo, kFracHi);
  h->Sumw2();
  return h;
}

double get_vz_weight(TH1D *h_vz_ratio, double vz_value)
{
  if (!h_vz_ratio) return 1.0;
  const double w_vz = h_vz_ratio->GetBinContent(h_vz_ratio->FindBin(vz_value));
  return (w_vz > 0.0) ? w_vz : 1.0;
}
} // namespace

void make_emfrac_hists(bool applyETWeight = true, bool applyVZWeight = true, bool usedijetcut=false)
{
  TH1D *h_mc_all = book_hist("h_emcalfrac_mc_all");
  TH1D *h_mc_ptbin[kNEmfracPtBins];
  for (int ipt = 0; ipt < kNEmfracPtBins; ++ipt) {
    h_mc_ptbin[ipt] = book_hist(Form("h_emcalfrac_mc_ptbin%d", ipt));
  }
  TH1D *h_mc_cent[nCentBins];
  TH1D *h_mc_cent_ptbin[nCentBins][kNEmfracPtBins];
  for (int ic = 0; ic < nCentBins; ++ic) {
    h_mc_cent[ic] = book_hist(Form("h_emcalfrac_mc_cent%d", ic));
    for (int ipt = 0; ipt < kNEmfracPtBins; ++ipt) {
      h_mc_cent_ptbin[ic][ipt] = book_hist(Form("h_emcalfrac_mc_cent%d_ptbin%d", ic, ipt));
    }
  }

  TH1D *h_vz_ratio = nullptr;
  if (applyVZWeight) {
    TFile *fweightvz = TFile::Open("../Corrections/weightoutput/out_weights_datamc_vzweight_dijet0.root", "READ");
    if (!fweightvz || fweightvz->IsZombie()) {
      std::cerr << "ERROR: cannot open ../Corrections/weightoutput/out_weights_datamc_vzweight_dijet0.root" << std::endl;
      if (fweightvz) fweightvz->Close();
      return;
    }
    TH1D *h_vz_ratio_tmp = static_cast<TH1D *>(fweightvz->Get("h_vz_ratio"));
    if (!h_vz_ratio_tmp) {
      std::cerr << "ERROR: no h_vz_ratio in ../Corrections/weightoutput/out_weights_datamc_vzweight_dijet0.root" << std::endl;
      fweightvz->Close();
      return;
    }
    h_vz_ratio = static_cast<TH1D *>(h_vz_ratio_tmp->Clone("h_vz_ratio_emfrac_clone"));
    h_vz_ratio->SetDirectory(nullptr);
    fweightvz->Close();
  }

  TH1D *h_mbd_ratio = nullptr;
  {
    TFile *fmbd = TFile::Open("../Corrections/plots_jet_centrality/ratio_mbd_charge_sum.root", "READ");
    if (fmbd && !fmbd->IsZombie()) {
      TH1D *htmp = static_cast<TH1D *>(fmbd->Get("h_ratio_mbd_charge_sum"));
      if (htmp) { h_mbd_ratio = static_cast<TH1D *>(htmp->Clone("h_mbd_ratio_emfrac")); h_mbd_ratio->SetDirectory(nullptr); }
      fmbd->Close();
    }
    if (!h_mbd_ratio) std::cerr << "WARNING: cannot load h_ratio_mbd_charge_sum; MBD weight = 1\n";
  }

  TFile *fmc = TFile::Open("../TTrees/MC/outree_skimjet_inclusive_merged.root", "READ");
  if (!fmc || fmc->IsZombie()) {
    std::cerr << "ERROR: cannot open ../TTrees/MC/outree_skimjet_inclusive_merged.root" << std::endl;
    if (fmc) fmc->Close();
    return;
  }
  TTree *tmc = static_cast<TTree *>(fmc->Get("tree"));
  if (!tmc) {
    std::cerr << "ERROR: no TTree 'tree' in ../TTrees/MC/outree_skimjet_inclusive_merged.root" << std::endl;
    fmc->Close();
    return;
  }

  jettreesetup(tmc, true);

  const Long64_t nentries = tmc->GetEntries();
  for (Long64_t i = 0; i < nentries; ++i) {
    tmc->GetEntry(i);
    if (i % 100000 == 0) {
      std::cout << "make_emfrac_hists MC: " << i << " / " << nentries
                << " (" << Form("%.2f", 100.0 * i / nentries) << "%)" << std::endl;
    }

    if (!PassAnalysisEventCut(vz, mbd_nhits_south, mbd_nhits_north, mbd_charge_sum)) continue;
    if (usedijetcut && !isdijet) continue;

    // Calo-ET truth-smear weight is weight #1; vz + MBD ratios follow.
    const double w_calo = GetTruthSumETSmearWeight(static_cast<double>(totaltruth_et));
    double wtot = weight * w_calo;
    if (applyVZWeight) {
      wtot *= get_vz_weight(h_vz_ratio, vz);
    }
    if (h_mbd_ratio) {
      wtot *= get_vz_weight(h_mbd_ratio, mbd_charge_sum * GetMbdChargeSumScaleMC());
    }
    if (wtot == 0.0) continue;

    const int cent = FindCentBinMC(mbd_charge_sum);
    for (int j = 0; j < nJetsReco; ++j) {
      if (jet_reco_e[j] < 0.0) continue;
      if (jet_reco_pt_calib[j] < kPtMin || jet_reco_pt_calib[j] >= kPtMax) continue;
      if (std::abs(jet_reco_eta[j]) >= jet_eta_cut) continue;

      const int ipt = emfrac_pt_bin(jet_reco_pt_calib[j]);

      h_mc_all->Fill(jetfrac_emcal[j], wtot);
      if (ipt >= 0) h_mc_ptbin[ipt]->Fill(jetfrac_emcal[j], wtot);
      if (cent >= 0) {
        h_mc_cent[cent]->Fill(jetfrac_emcal[j], wtot);
        if (ipt >= 0) h_mc_cent_ptbin[cent][ipt]->Fill(jetfrac_emcal[j], wtot);
      }
    }
  }

  TFile *fout = TFile::Open(Form("emfrac_mc_dijet%d.root",usedijetcut), "RECREATE");
  h_mc_all->Write();
  for (int ipt = 0; ipt < kNEmfracPtBins; ++ipt) {
    h_mc_ptbin[ipt]->Write();
  }
  for (int ic = 0; ic < nCentBins; ++ic) {
    h_mc_cent[ic]->Write();
    for (int ipt = 0; ipt < kNEmfracPtBins; ++ipt) {
      h_mc_cent_ptbin[ic][ipt]->Write();
    }
  }
  fout->Close();
  fmc->Close();

  std::cout << "make_emfrac_hists: wrote emfrac_mc_dijet" << usedijetcut << ".root" << std::endl;
}
