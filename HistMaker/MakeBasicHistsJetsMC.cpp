// MC jet histograms (reco + truth, tree weights applied on Fill).
// Input: ../TTrees/MC/outree_skimjet_inclusive_merged.root, tree "tree"
// Branch layout: ../Headers/jettreesetup.h with jettreesetup(tree, true).

#include <cmath>
#include <iostream>

#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TTree.h>

#include "../Headers/basicplotutils.h"
#include "../Headers/analysiscuts.h"
#include "../Headers/caloetreweight.h"
#include "../Headers/jettreesetup.h"
#include "../Headers/truth_sumet_weight.h"

using namespace std;

namespace {
void sumw2_recursively(TH1 *h)
{
   if (!h) return;
   h->Sumw2();
}

double get_vz_weight(TH1D *h_vz_ratio, double vz)
{
   if (!h_vz_ratio) return 1.;
   const double w_vz = h_vz_ratio->GetBinContent(h_vz_ratio->FindBin(vz));
   return (w_vz > 0.) ? w_vz : 1.;
}
} // namespace

void MakeBasicHistsJetsMC(bool use_MB_pt_cuts = false, bool applyETWeight = true, bool applyVZWeight = true)
{
   const double compare_pt_min = 18.0;
   const char *skim_path = "../TTrees/MC/outree_skimjet_inclusive_merged.root";
   const char *out_path = "histjet_MC_inclusive.root";

   const float jet_lead_pt_cut = use_MB_pt_cuts ? jet_lead_pt_cut_MBtrig : jet_lead_pt_cut_jettrig;

   double *ptbinjet_calib = use_MB_pt_cuts ? ptbinjet_calib_MBtrig : ptbinjet_calib_jettrig;
   int n_ptbinjet_calib = use_MB_pt_cuts ? n_ptbinjet_MBtrig_calib : n_ptbinjet_jettrig_calib;
   double *ptbinjet_reco = use_MB_pt_cuts ? ptbinjet_MBtrig : ptbinjet_jettrig;
   int n_ptbinjet_reco = use_MB_pt_cuts ? n_ptbinjet_MBtrig : n_ptbinjet_jettrig;

   TFile *f = TFile::Open(skim_path, "READ");
   if (!f || f->IsZombie()) {
      cerr << "ERROR: cannot open " << skim_path << endl;
      return;
   }
   TTree *t = (TTree *)f->Get("tree");
   if (!t) {
      cerr << "ERROR: no TTree 'tree' in " << skim_path << endl;
      f->Close();
      return;
   }

   jettreesetup(t, true);
   const bool has_truthvz = (t->GetBranch("truthvz") != nullptr);

   TH1D *h_vz_ratio = nullptr;
   if (applyVZWeight) {
      TFile *fweightvz = TFile::Open("weightoutput/out_weights_datamc_vzweight.root", "READ");
      if (!fweightvz || fweightvz->IsZombie()) {
         cerr << "ERROR: cannot open weightoutput/out_weights_datamc_vzweight.root" << endl;
         f->Close();
         return;
      }
      TH1D *h_vz_ratio_tmp = static_cast<TH1D *>(fweightvz->Get("h_vz_ratio"));
      if (!h_vz_ratio_tmp) {
         cerr << "ERROR: no h_vz_ratio in weightoutput/out_weights_datamc_vzweight.root" << endl;
         fweightvz->Close();
         f->Close();
         return;
      }
      h_vz_ratio = static_cast<TH1D *>(h_vz_ratio_tmp->Clone("h_vz_ratio_clone"));
      h_vz_ratio->SetDirectory(nullptr);
      fweightvz->Close();
   }

   TH1D *h_mbd_ratio = nullptr;
   {
      TFile *fmbd = TFile::Open("../Corrections/plots_jet_centrality/ratio_mbd_charge_sum.root", "READ");
      if (!fmbd || fmbd->IsZombie()) {
         cerr << "WARNING: cannot open ratio_mbd_charge_sum.root; MBD weight = 1\n";
      } else {
         TH1D *htmp = static_cast<TH1D *>(fmbd->Get("h_ratio_mbd_charge_sum"));
         if (htmp) { h_mbd_ratio = static_cast<TH1D *>(htmp->Clone("h_mbd_ratio_clone")); h_mbd_ratio->SetDirectory(nullptr); }
         fmbd->Close();
      }
   }

   TFile *wf = TFile::Open(out_path, "RECREATE");

   // ── Event-level (common branches) ───────────────────────────────────────
   TH1D *h_vz = new TH1D("h_vz", ";v_{z} [cm];counts", 76, -152, 152);
   TH1D *h_centbin = new TH1D("h_centbin", ";centbin;counts", 101, -0.5, 100.5);
   TH1D *h_mbd_charge_sum = new TH1D("h_mbd_charge_sum", ";MBD charge sum;counts", 100, 0, 500);
   TH1D *h_mbd_charge_sum_cent[nCentBins];
   TH1D *h_mbd_mean_time = new TH1D("h_mbd_mean_time", ";MBD mean time;counts", 100, -25, 25);
   TH2D *h_mbd_charge_sum_vs_centbin = new TH2D("h_mbd_charge_sum_vs_centbin", ";centbin;MBD charge sum", 101, -0.5, 100.5, 100, 0, 500);
   TH1D *h_totalemcal_et = new TH1D("h_totalemcal_et", ";#Sigma E_{T}^{EMCal};counts", 120, 0, 600);
   TH1D *h_totalcalo_et = new TH1D("h_totalcalo_et", ";#Sigma E_{T}^{calo};counts", 120, 0, 600);
   TH1D *h_totalcalo_et_cent[nCentBins];

   TH1D *h_njets_reco = new TH1D("h_njets_reco", ";N_{jets}^{reco};counts", 101, -0.5, 100.5);
   TH1D *h_njets_truth = new TH1D("h_njets_truth", ";N_{jets}^{truth};counts", 101, -0.5, 100.5);

   // ── Reco jets (arrays jet_reco_*) ────────────────────────────────────────
   TH1D *h_reco_jet_pt = new TH1D("h_reco_jet_pt", ";p_{T}^{reco} [GeV];counts", 100, 0, 100);
   TH1D *h_reco_jet_pt_calib = new TH1D("h_reco_jet_pt_calib", ";p_{T}^{reco,calib} [GeV];counts", 100, 0, 100);
   TH1D *h_reco_jet_pt_calib_binned = new TH1D("h_reco_jet_pt_calib_binned", ";p_{T}^{reco,calib} [GeV];counts", n_ptbinjet_calib, ptbinjet_calib);
   TH1D *h_reco_jet_eta = new TH1D("h_reco_jet_eta", ";#eta^{reco};counts", 100, -1.1, 1.1);
   TH1D *h_reco_jet_phi = new TH1D("h_reco_jet_phi", ";#varphi^{reco};counts", 100, -M_PI, M_PI);
   TH2D *h_reco_jet_eta_phi = new TH2D("h_reco_jet_eta_phi", ";#eta^{reco};#varphi^{reco}", 100, -1.1, 1.1, 100, -M_PI, M_PI);
   TH1D *h_compare_all_reco_jet_pt_calib = new TH1D("h_compare_all_reco_jet_pt_calib", ";p_{T}^{reco,calib} [GeV];counts", 100, 0, 100);
   TH1D *h_compare_all_reco_jet_eta = new TH1D("h_compare_all_reco_jet_eta", ";#eta^{reco};counts", 22, -1.1, 1.1);

   // ── Truth jets (arrays jet_truth_*) ────────────────────────────────────
   TH1D *h_truth_jet_pt = new TH1D("h_truth_jet_pt", ";p_{T}^{truth} [GeV];counts", 100, 0, 100);
   TH1D *h_truth_jet_pt_binned = new TH1D("h_truth_jet_pt_binned", ";p_{T}^{truth} [GeV];counts", n_ptbinjet_truth, ptbinjet_truth);
   TH1D *h_truth_jet_eta = new TH1D("h_truth_jet_eta", ";#eta^{truth};counts", 100, -1.1, 1.1);
   TH1D *h_truth_jet_phi = new TH1D("h_truth_jet_phi", ";#varphi^{truth};counts", 100, -M_PI, M_PI);
   TH2D *h_truth_jet_eta_phi = new TH2D("h_truth_jet_eta_phi", ";#eta^{truth};#varphi^{truth}", 100, -1.1, 1.1, 100, -M_PI, M_PI);

   // ── Leading jet / simple response (leading-by-p_{T}) ───────────────────
   TH1D *h_leading_reco_pt_calib = new TH1D("h_leading_reco_pt_calib", ";leading p_{T}^{reco,calib} [GeV];counts", 100, 0, 100);
   TH1D *h_leading_reco_eta = new TH1D("h_leading_reco_eta", ";leading #eta^{reco};counts", 22, -1.1, 1.1);
   TH1D *h_leading_reco_pt_calib_cent[nCentBins];
   TH1D *h_leading_reco_eta_cent[nCentBins];
   TH1D *h_leading_truth_pt = new TH1D("h_leading_truth_pt", ";leading p_{T}^{truth} [GeV];counts", 100, 0, 100);
   TH2D *h_leading_reco_vs_truth_pt = new TH2D("h_leading_reco_vs_truth_pt", ";leading p_{T}^{truth} [GeV];leading p_{T}^{reco,calib} [GeV]", 80, 0, 80, 80, 0, 80);

   TH1D *h_jet_pt_cent[nCentBins];
   TH1D *h_jet_pt_calib_cent[nCentBins];
   TH1D *h_truth_jet_pt_cent[nCentBins];
   TH1D *h_reco_jet_pt_calib_cent_all = new TH1D("h_reco_jet_pt_calib_cent_all", ";p_{T}^{reco,calib} [GeV];counts", n_ptbinjet_calib, ptbinjet_calib);
   TH1D *h_compare_all_reco_jet_pt_calib_cent[nCentBins];
   TH1D *h_compare_all_reco_jet_eta_cent[nCentBins];
   for (int ic = 0; ic < nCentBins; ++ic) {
      h_mbd_charge_sum_cent[ic] = new TH1D(Form("h_mbd_charge_sum_cent_%d", ic), ";MBD charge sum;counts", 100, 0, 500);
      h_totalcalo_et_cent[ic] = new TH1D(Form("h_totalcalo_et_cent_%d", ic), ";#Sigma E_{T}^{calo};counts", 120, 0, 600);
      h_leading_reco_pt_calib_cent[ic] = new TH1D(Form("h_leading_reco_pt_calib_cent_%d", ic), ";leading p_{T}^{reco,calib} [GeV];counts", 100, 0, 100);
      h_leading_reco_eta_cent[ic] = new TH1D(Form("h_leading_reco_eta_cent_%d", ic), ";leading #eta^{reco};counts", 22, -1.1, 1.1);
      h_jet_pt_cent[ic] = new TH1D(Form("h_reco_jet_pt_cent_%d", ic), ";p_{T}^{reco} [GeV];counts", n_ptbinjet_reco, ptbinjet_reco);
      h_jet_pt_calib_cent[ic] = new TH1D(Form("h_reco_jet_pt_calib_cent_%d", ic), ";p_{T}^{reco,calib} [GeV];counts", n_ptbinjet_calib, ptbinjet_calib);
      h_truth_jet_pt_cent[ic] = new TH1D(Form("h_truth_jet_pt_cent_%d", ic), ";p_{T}^{truth} [GeV];counts", n_ptbinjet_truth, ptbinjet_truth);
      h_compare_all_reco_jet_pt_calib_cent[ic] = new TH1D(Form("h_compare_all_reco_jet_pt_calib_cent_%d", ic), ";p_{T}^{reco,calib} [GeV];counts", 100, 0, 100);
      h_compare_all_reco_jet_eta_cent[ic] = new TH1D(Form("h_compare_all_reco_jet_eta_cent_%d", ic), ";#eta^{reco};counts", 22, -1.1, 1.1);
   }

   vector<TH1 *> all_hists = {
       h_vz,          h_centbin,          h_mbd_charge_sum, h_mbd_mean_time,
       h_totalemcal_et, h_totalcalo_et,   h_njets_reco,     h_njets_truth,
       h_reco_jet_pt, h_reco_jet_pt_calib, h_reco_jet_pt_calib_binned, h_reco_jet_eta,
       h_reco_jet_phi, h_compare_all_reco_jet_pt_calib, h_compare_all_reco_jet_eta, h_truth_jet_pt, h_truth_jet_pt_binned,
       h_truth_jet_eta, h_truth_jet_phi, h_reco_jet_pt_calib_cent_all,
       h_leading_reco_pt_calib, h_leading_reco_eta, h_leading_truth_pt};
   for (auto *h : all_hists) sumw2_recursively(h);
   sumw2_recursively(h_mbd_charge_sum_vs_centbin);
   sumw2_recursively(h_reco_jet_eta_phi);
   sumw2_recursively(h_truth_jet_eta_phi);
   sumw2_recursively(h_leading_reco_vs_truth_pt);
   for (int ic = 0; ic < nCentBins; ++ic) {
      sumw2_recursively(h_mbd_charge_sum_cent[ic]);
      sumw2_recursively(h_totalcalo_et_cent[ic]);
      sumw2_recursively(h_leading_reco_pt_calib_cent[ic]);
      sumw2_recursively(h_leading_reco_eta_cent[ic]);
      sumw2_recursively(h_jet_pt_cent[ic]);
      sumw2_recursively(h_jet_pt_calib_cent[ic]);
      sumw2_recursively(h_truth_jet_pt_cent[ic]);
      sumw2_recursively(h_compare_all_reco_jet_pt_calib_cent[ic]);
      sumw2_recursively(h_compare_all_reco_jet_eta_cent[ic]);
   }

   const Long64_t nentries = t->GetEntries();
   for (Long64_t i = 0; i < nentries; ++i) {
      t->GetEntry(i);
      if (i % 100000 == 0) cout << "MC jet hist: " << i << " / " << nentries << " (" << Form("%.2f", 100. * i / nentries) << "%)" << endl;

      // Calo-ET truth-smear weight is weight #1; vz + MBD ratios follow.
      const double w_calo = GetTruthSumETSmearWeight(static_cast<double>(totaltruth_et));
      const double w = weight * w_calo;

      const double totalcalo_et_scaled = totalcalo_et * GetTotalCaloETScaleFactor();
      const double mbd_charge_sum_scaled = mbd_charge_sum * GetMbdChargeSumScaleMC();
      double wtot = w;
      if (applyVZWeight) {
         wtot *= get_vz_weight(h_vz_ratio, vz);
      }
      if (h_mbd_ratio) {
         wtot *= get_vz_weight(h_mbd_ratio, mbd_charge_sum_scaled);
      }

      const bool pass_reco_event = PassAnalysisEventCut(vz, mbd_nhits_south, mbd_nhits_north, mbd_charge_sum);
      const bool pass_truth_event = has_truthvz ? PassAnalysisVzCut(truthvz) : pass_reco_event;
      const int thiscentbin = FindCentBinMC(mbd_charge_sum);

      // Reco vertex: event observables + reco jets (reco v_z)
      if (pass_reco_event) {
         h_vz->Fill(vz, wtot);
         if (centbin > -999) {
            h_centbin->Fill(centbin, wtot);
            h_mbd_charge_sum_vs_centbin->Fill(centbin, mbd_charge_sum_scaled, wtot);
         }
         h_mbd_charge_sum->Fill(mbd_charge_sum_scaled, wtot);
         h_mbd_mean_time->Fill(mbd_mean_time, wtot);
         h_totalemcal_et->Fill(totalemcal_et, wtot);
         h_totalcalo_et->Fill(totalcalo_et_scaled, wtot);
         if (thiscentbin >= 0) {
            h_mbd_charge_sum_cent[thiscentbin]->Fill(mbd_charge_sum_scaled, wtot);
            h_totalcalo_et_cent[thiscentbin]->Fill(totalcalo_et_scaled, wtot);
         }

         h_njets_reco->Fill(nJetsReco, wtot);

         int i_lead_reco = -1;
         float max_reco_calib = -1.;
         for (int j = 0; j < nJetsReco; ++j) {
            h_reco_jet_pt->Fill(jet_reco_pt[j], wtot);
            h_reco_jet_pt_calib->Fill(jet_reco_pt_calib[j], wtot);
            h_reco_jet_pt_calib_binned->Fill(jet_reco_pt_calib[j], wtot);
            h_reco_jet_eta->Fill(jet_reco_eta[j], wtot);
            h_reco_jet_phi->Fill(jet_reco_phi[j], wtot);
            h_reco_jet_eta_phi->Fill(jet_reco_eta[j], jet_reco_phi[j], wtot);
            if (std::abs(jet_reco_eta[j]) >= jet_eta_cut) continue;
            if (jet_reco_pt_calib[j] > compare_pt_min) {
               h_compare_all_reco_jet_pt_calib->Fill(jet_reco_pt_calib[j], wtot);
               h_compare_all_reco_jet_eta->Fill(jet_reco_eta[j], wtot);
               if (thiscentbin >= 0) {
                  h_compare_all_reco_jet_pt_calib_cent[thiscentbin]->Fill(jet_reco_pt_calib[j], wtot);
                  h_compare_all_reco_jet_eta_cent[thiscentbin]->Fill(jet_reco_eta[j], wtot);
               }
            }
            if (jet_reco_pt_calib[j] > max_reco_calib) {
               max_reco_calib = jet_reco_pt_calib[j];
               i_lead_reco = j;
            }
            if (thiscentbin >= 0 && jet_reco_pt_calib[j] >= jet_lead_pt_cut) {
               h_reco_jet_pt_calib_cent_all->Fill(jet_reco_pt_calib[j], wtot);
               h_jet_pt_cent[thiscentbin]->Fill(jet_reco_pt[j], wtot);
               h_jet_pt_calib_cent[thiscentbin]->Fill(jet_reco_pt_calib[j], wtot);
            }
         }
         if (i_lead_reco >= 0) {
            h_leading_reco_pt_calib->Fill(jet_reco_pt_calib[i_lead_reco], wtot);
            h_leading_reco_eta->Fill(jet_reco_eta[i_lead_reco], wtot);
            if (thiscentbin >= 0) {
               h_leading_reco_pt_calib_cent[thiscentbin]->Fill(jet_reco_pt_calib[i_lead_reco], wtot);
               h_leading_reco_eta_cent[thiscentbin]->Fill(jet_reco_eta[i_lead_reco], wtot);
            }
         }
      }

      // Truth jets: use truth vertex z when branch is present
      if (pass_truth_event) {
         h_njets_truth->Fill(nJetsTruth, wtot);

         int i_lead_truth = -1;
         float max_truth_pt = -1.;
         for (int j = 0; j < nJetsTruth; ++j) {
            h_truth_jet_pt->Fill(jet_truth_pt[j], wtot);
            h_truth_jet_pt_binned->Fill(jet_truth_pt[j], wtot);
            h_truth_jet_eta->Fill(jet_truth_eta[j], wtot);
            h_truth_jet_phi->Fill(jet_truth_phi[j], wtot);
            h_truth_jet_eta_phi->Fill(jet_truth_eta[j], jet_truth_phi[j], wtot);
            if (jet_truth_pt[j] > max_truth_pt) {
               max_truth_pt = jet_truth_pt[j];
               i_lead_truth = j;
            }
            if (thiscentbin >= 0 && jet_truth_pt[j] >= jet_lead_pt_cut)
               h_truth_jet_pt_cent[thiscentbin]->Fill(jet_truth_pt[j], wtot);
         }
         if (i_lead_truth >= 0) {
            h_leading_truth_pt->Fill(jet_truth_pt[i_lead_truth], wtot);
         }
      }

      if (pass_reco_event && pass_truth_event) {
         int i_lead_reco = -1;
         float max_reco_calib = -1.;
         for (int j = 0; j < nJetsReco; ++j) {
            if (jet_reco_pt_calib[j] > max_reco_calib) {
               max_reco_calib = jet_reco_pt_calib[j];
               i_lead_reco = j;
            }
         }
         int i_lead_truth = -1;
         float max_truth_pt = -1;
         for (int j = 0; j < nJetsTruth; ++j) {
            if (jet_truth_pt[j] > max_truth_pt) {
               max_truth_pt = jet_truth_pt[j];
               i_lead_truth = j;
            }
         }
         if (i_lead_reco >= 0 && i_lead_truth >= 0) {
            h_leading_reco_vs_truth_pt->Fill(jet_truth_pt[i_lead_truth], jet_reco_pt_calib[i_lead_reco], wtot);
         }
      }
   }

   wf->cd();
   h_vz->Write();
   h_centbin->Write();
   h_mbd_charge_sum->Write();
   h_mbd_mean_time->Write();
   h_mbd_charge_sum_vs_centbin->Write();
   h_totalemcal_et->Write();
   h_totalcalo_et->Write();
   h_njets_reco->Write();
   h_njets_truth->Write();

   h_reco_jet_pt->Write();
   h_reco_jet_pt_calib->Write();
   h_reco_jet_pt_calib_binned->Write();
   h_reco_jet_pt_calib_cent_all->Write();
   h_reco_jet_eta->Write();
   h_reco_jet_phi->Write();
   h_reco_jet_eta_phi->Write();
   h_compare_all_reco_jet_pt_calib->Write();
   h_compare_all_reco_jet_eta->Write();

   h_truth_jet_pt->Write();
   h_truth_jet_pt_binned->Write();
   h_truth_jet_eta->Write();
   h_truth_jet_phi->Write();
   h_truth_jet_eta_phi->Write();

   h_leading_reco_pt_calib->Write();
   h_leading_reco_eta->Write();
   h_leading_truth_pt->Write();
   h_leading_reco_vs_truth_pt->Write();

   for (int ic = 0; ic < nCentBins; ++ic) {
      h_mbd_charge_sum_cent[ic]->Write();
      h_totalcalo_et_cent[ic]->Write();
      h_leading_reco_pt_calib_cent[ic]->Write();
      h_leading_reco_eta_cent[ic]->Write();
      h_jet_pt_cent[ic]->Write();
      h_jet_pt_calib_cent[ic]->Write();
      h_truth_jet_pt_cent[ic]->Write();
      h_compare_all_reco_jet_pt_calib_cent[ic]->Write();
      h_compare_all_reco_jet_eta_cent[ic]->Write();
   }

   wf->Close();
   f->Close();
   cout << "Wrote " << out_path << endl;
}
