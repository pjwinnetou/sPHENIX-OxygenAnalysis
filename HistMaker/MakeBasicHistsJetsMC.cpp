
#include <cmath>
#include <iostream>
#include <string>
#include <vector>
#include <sys/wait.h>
#include <unistd.h>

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

static void MakeBasicHistsJetsMC_thread(bool use_MB_pt_cuts, bool applyETWeight, bool applyVZWeight,
                                        Long64_t start, Long64_t end, int thread)
{
   const double compare_pt_min = 18.0;
   const char *skim_path = "../TTrees/MC/outree_skimjet_inclusive_merged.root";
   const std::string out_path_str = Form("histjet_MC_inclusive_thread%d.root", thread);
   const char *out_path = out_path_str.c_str();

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
      TFile *fweightvz = TFile::Open("../Corrections/weightoutput/out_weights_datamc_vzweight_dijet0.root", "READ");
      if (!fweightvz || fweightvz->IsZombie()) {
         cerr << "ERROR: cannot open ../Corrections/weightoutput/out_weights_datamc_vzweight_dijet0.root" << endl;
         f->Close();
         return;
      }
      TH1D *h_vz_ratio_tmp = static_cast<TH1D *>(fweightvz->Get("h_vz_ratio"));
      if (!h_vz_ratio_tmp) {
         cerr << "ERROR: no h_vz_ratio in ../Corrections/weightoutput/out_weights_datamc_vzweight_dijet0.root" << endl;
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
         TH1D *htmp = static_cast<TH1D *>(fmbd->Get("h_ratio_cent"));   // tree-centbin data/MC ratio
         if (htmp) { h_mbd_ratio = static_cast<TH1D *>(htmp->Clone("h_mbd_ratio_clone")); h_mbd_ratio->SetDirectory(nullptr); }
         fmbd->Close();
      }
   }

   TFile *wf = TFile::Open(out_path, "RECREATE");

   // Event-level (common branches; R-agnostic)
   TH1D *h_vz = new TH1D("h_vz", ";v_{z} [cm];counts", 76, -152, 152);
   TH1D *h_centbin = new TH1D("h_centbin", ";centbin;counts", 101, -0.5, 100.5);
   TH1D *h_mbd_charge_sum = new TH1D("h_mbd_charge_sum", ";MBD charge sum;counts", 100, 0, 500);
   TH1D *h_mbd_charge_sum_cent[nCentBins];
   TH1D *h_mbd_mean_time = new TH1D("h_mbd_mean_time", ";MBD mean time;counts", 100, -25, 25);
   TH2D *h_mbd_charge_sum_vs_centbin = new TH2D("h_mbd_charge_sum_vs_centbin", ";centbin;MBD charge sum", 101, -0.5, 100.5, 100, 0, 500);
   TH1D *h_totalemcal_et = new TH1D("h_totalemcal_et", ";#Sigma E_{T}^{EMCal};counts", 120, 0, 600);
   TH1D *h_totalcalo_et = new TH1D("h_totalcalo_et", ";#Sigma E_{T}^{calo};counts", 120, 0, 600);
   TH1D *h_totalcalo_et_cent[nCentBins];

   // Per-R hists
   TH1D *h_njets_reco[kNR];
   TH1D *h_njets_truth[kNR];
   TH1D *h_reco_jet_pt[kNR], *h_reco_jet_pt_calib[kNR], *h_reco_jet_pt_calib_binned[kNR];
   TH1D *h_reco_jet_eta[kNR], *h_reco_jet_phi[kNR];
   TH2D *h_reco_jet_eta_phi[kNR];
   TH1D *h_compare_all_reco_jet_pt_calib[kNR], *h_compare_all_reco_jet_eta[kNR];
   TH1D *h_truth_jet_pt[kNR], *h_truth_jet_pt_binned[kNR], *h_truth_jet_eta[kNR], *h_truth_jet_phi[kNR];
   TH2D *h_truth_jet_eta_phi[kNR];
   TH1D *h_leading_reco_pt_calib[kNR], *h_leading_reco_eta[kNR];
   TH1D *h_leading_reco_pt_calib_cent[kNR][nCentBins];
   TH1D *h_leading_reco_eta_cent[kNR][nCentBins];
   TH1D *h_leading_truth_pt[kNR];
   TH2D *h_leading_reco_vs_truth_pt[kNR];
   TH1D *h_jet_pt_cent[kNR][nCentBins];
   TH1D *h_jet_pt_calib_cent[kNR][nCentBins];
   TH1D *h_truth_jet_pt_cent[kNR][nCentBins];
   TH1D *h_reco_jet_pt_calib_cent_all[kNR];
   TH1D *h_compare_all_reco_jet_pt_calib_cent[kNR][nCentBins];
   TH1D *h_compare_all_reco_jet_eta_cent[kNR][nCentBins];

   for (int r = 0; r < kNR; ++r) {
      const char *rs = kJetRSuffix[r];
      h_njets_reco[r]  = new TH1D(Form("h_njets_reco_%s", rs),  ";N_{jets}^{reco};counts", 101, -0.5, 100.5);
      h_njets_truth[r] = new TH1D(Form("h_njets_truth_%s", rs), ";N_{jets}^{truth};counts", 101, -0.5, 100.5);
      h_reco_jet_pt[r]              = new TH1D(Form("h_reco_jet_pt_%s", rs), ";p_{T}^{reco} [GeV];counts", 100, 0, 100);
      h_reco_jet_pt_calib[r]        = new TH1D(Form("h_reco_jet_pt_calib_%s", rs), ";p_{T}^{reco,calib} [GeV];counts", 100, 0, 100);
      h_reco_jet_pt_calib_binned[r] = new TH1D(Form("h_reco_jet_pt_calib_binned_%s", rs), ";p_{T}^{reco,calib} [GeV];counts", n_ptbinjet_calib, ptbinjet_calib);
      h_reco_jet_eta[r]             = new TH1D(Form("h_reco_jet_eta_%s", rs), ";#eta^{reco};counts", 100, -1.1, 1.1);
      h_reco_jet_phi[r]             = new TH1D(Form("h_reco_jet_phi_%s", rs), ";#varphi^{reco};counts", 100, -M_PI, M_PI);
      h_reco_jet_eta_phi[r]         = new TH2D(Form("h_reco_jet_eta_phi_%s", rs), ";#eta^{reco};#varphi^{reco}", 100, -1.1, 1.1, 100, -M_PI, M_PI);
      h_compare_all_reco_jet_pt_calib[r] = new TH1D(Form("h_compare_all_reco_jet_pt_calib_%s", rs), ";p_{T}^{reco,calib} [GeV];counts", 100, 0, 100);
      h_compare_all_reco_jet_eta[r]      = new TH1D(Form("h_compare_all_reco_jet_eta_%s", rs), ";#eta^{reco};counts", 22, -1.1, 1.1);
      h_truth_jet_pt[r]        = new TH1D(Form("h_truth_jet_pt_%s", rs), ";p_{T}^{truth} [GeV];counts", 100, 0, 100);
      h_truth_jet_pt_binned[r] = new TH1D(Form("h_truth_jet_pt_binned_%s", rs), ";p_{T}^{truth} [GeV];counts", n_ptbinjet_truth, ptbinjet_truth);
      h_truth_jet_eta[r]       = new TH1D(Form("h_truth_jet_eta_%s", rs), ";#eta^{truth};counts", 100, -1.1, 1.1);
      h_truth_jet_phi[r]       = new TH1D(Form("h_truth_jet_phi_%s", rs), ";#varphi^{truth};counts", 100, -M_PI, M_PI);
      h_truth_jet_eta_phi[r]   = new TH2D(Form("h_truth_jet_eta_phi_%s", rs), ";#eta^{truth};#varphi^{truth}", 100, -1.1, 1.1, 100, -M_PI, M_PI);
      h_leading_reco_pt_calib[r] = new TH1D(Form("h_leading_reco_pt_calib_%s", rs), ";leading p_{T}^{reco,calib} [GeV];counts", 100, 0, 100);
      h_leading_reco_eta[r]      = new TH1D(Form("h_leading_reco_eta_%s", rs), ";leading #eta^{reco};counts", 22, -1.1, 1.1);
      h_leading_truth_pt[r]      = new TH1D(Form("h_leading_truth_pt_%s", rs), ";leading p_{T}^{truth} [GeV];counts", 100, 0, 100);
      h_leading_reco_vs_truth_pt[r] = new TH2D(Form("h_leading_reco_vs_truth_pt_%s", rs), ";leading p_{T}^{truth} [GeV];leading p_{T}^{reco,calib} [GeV]", 80, 0, 80, 80, 0, 80);
      h_reco_jet_pt_calib_cent_all[r] = new TH1D(Form("h_reco_jet_pt_calib_cent_all_%s", rs), ";p_{T}^{reco,calib} [GeV];counts", n_ptbinjet_calib, ptbinjet_calib);
      for (int ic = 0; ic < nCentBins; ++ic) {
         h_leading_reco_pt_calib_cent[r][ic] = new TH1D(Form("h_leading_reco_pt_calib_cent_%d_%s", ic, rs), ";leading p_{T}^{reco,calib} [GeV];counts", 100, 0, 100);
         h_leading_reco_eta_cent[r][ic]      = new TH1D(Form("h_leading_reco_eta_cent_%d_%s", ic, rs), ";leading #eta^{reco};counts", 22, -1.1, 1.1);
         h_jet_pt_cent[r][ic]        = new TH1D(Form("h_reco_jet_pt_cent_%d_%s", ic, rs), ";p_{T}^{reco} [GeV];counts", n_ptbinjet_reco, ptbinjet_reco);
         h_jet_pt_calib_cent[r][ic]  = new TH1D(Form("h_reco_jet_pt_calib_cent_%d_%s", ic, rs), ";p_{T}^{reco,calib} [GeV];counts", n_ptbinjet_calib, ptbinjet_calib);
         h_truth_jet_pt_cent[r][ic]  = new TH1D(Form("h_truth_jet_pt_cent_%d_%s", ic, rs), ";p_{T}^{truth} [GeV];counts", n_ptbinjet_truth, ptbinjet_truth);
         h_compare_all_reco_jet_pt_calib_cent[r][ic] = new TH1D(Form("h_compare_all_reco_jet_pt_calib_cent_%d_%s", ic, rs), ";p_{T}^{reco,calib} [GeV];counts", 100, 0, 100);
         h_compare_all_reco_jet_eta_cent[r][ic]      = new TH1D(Form("h_compare_all_reco_jet_eta_cent_%d_%s", ic, rs), ";#eta^{reco};counts", 22, -1.1, 1.1);
      }
   }
   for (int ic = 0; ic < nCentBins; ++ic) {
      h_mbd_charge_sum_cent[ic] = new TH1D(Form("h_mbd_charge_sum_cent_%d", ic), ";MBD charge sum;counts", 100, 0, 500);
      h_totalcalo_et_cent[ic]   = new TH1D(Form("h_totalcalo_et_cent_%d", ic), ";#Sigma E_{T}^{calo};counts", 120, 0, 600);
   }

   vector<TH1 *> event_hists = { h_vz, h_centbin, h_mbd_charge_sum, h_mbd_mean_time,
                                  h_totalemcal_et, h_totalcalo_et };
   for (auto *h : event_hists) sumw2_recursively(h);
   sumw2_recursively(h_mbd_charge_sum_vs_centbin);
   for (int ic = 0; ic < nCentBins; ++ic) {
      sumw2_recursively(h_mbd_charge_sum_cent[ic]);
      sumw2_recursively(h_totalcalo_et_cent[ic]);
   }
   for (int r = 0; r < kNR; ++r) {
      for (TH1 *h : { (TH1*)h_njets_reco[r], (TH1*)h_njets_truth[r],
                       (TH1*)h_reco_jet_pt[r], (TH1*)h_reco_jet_pt_calib[r], (TH1*)h_reco_jet_pt_calib_binned[r],
                       (TH1*)h_reco_jet_eta[r], (TH1*)h_reco_jet_phi[r],
                       (TH1*)h_compare_all_reco_jet_pt_calib[r], (TH1*)h_compare_all_reco_jet_eta[r],
                       (TH1*)h_truth_jet_pt[r], (TH1*)h_truth_jet_pt_binned[r],
                       (TH1*)h_truth_jet_eta[r], (TH1*)h_truth_jet_phi[r],
                       (TH1*)h_reco_jet_pt_calib_cent_all[r],
                       (TH1*)h_leading_reco_pt_calib[r], (TH1*)h_leading_reco_eta[r],
                       (TH1*)h_leading_truth_pt[r] }) sumw2_recursively(h);
      sumw2_recursively(h_reco_jet_eta_phi[r]);
      sumw2_recursively(h_truth_jet_eta_phi[r]);
      sumw2_recursively(h_leading_reco_vs_truth_pt[r]);
      for (int ic = 0; ic < nCentBins; ++ic) {
         sumw2_recursively(h_leading_reco_pt_calib_cent[r][ic]);
         sumw2_recursively(h_leading_reco_eta_cent[r][ic]);
         sumw2_recursively(h_jet_pt_cent[r][ic]);
         sumw2_recursively(h_jet_pt_calib_cent[r][ic]);
         sumw2_recursively(h_truth_jet_pt_cent[r][ic]);
         sumw2_recursively(h_compare_all_reco_jet_pt_calib_cent[r][ic]);
         sumw2_recursively(h_compare_all_reco_jet_eta_cent[r][ic]);
      }
   }

   const Long64_t nentries = t->GetEntries();
   if (end < 0 || end > nentries) end = nentries;
   if (start < 0) start = 0;
   const Long64_t nlocal = end - start;
   for (Long64_t i = start; i < end; ++i) {
      t->GetEntry(i);
      if ((i - start) % 100000 == 0) cout << "Thread " << thread << " MC jet hist: " << (i - start) << " / " << nlocal << " (" << Form("%.2f", 100. * (i - start) / nlocal) << "%)" << endl;

      const double w_calo = GetTruthSumETSmearWeight(static_cast<double>(totaltruth_et));
      const double w = weight * w_calo;

      const double totalcalo_et_scaled = totalcalo_et * GetTotalCaloETScaleFactor();
      const double mbd_charge_sum_scaled = mbd_charge_sum * GetMbdChargeSumScaleMC();
      double wtot = w;
      if (applyVZWeight) {
         wtot *= get_vz_weight(h_vz_ratio, vz);
      }
      if (h_mbd_ratio) {
         wtot *= get_vz_weight(h_mbd_ratio, centbin + 0.5);
      }

      const bool pass_reco_event = PassAnalysisEventCut(vz, mbd_nhits_south, mbd_nhits_north, mbd_charge_sum);
      const bool pass_truth_event = has_truthvz ? PassAnalysisVzCut(truthvz) : pass_reco_event;
      const int thiscentbin = FindCentBinMC(centbin);

      // Event-level (R-agnostic)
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
      }

      for (int r = 0; r < kNR; ++r) {
         // Reco jets (reco vertex)
         if (pass_reco_event) {
            h_njets_reco[r]->Fill(nJetsReco[r], wtot);

            int i_lead_reco = -1;
            float max_reco_calib = -1.;
            for (int j = 0; j < nJetsReco[r]; ++j) {
               h_reco_jet_pt[r]->Fill(jet_reco_pt[r][j], wtot);
               h_reco_jet_pt_calib[r]->Fill(jet_reco_pt_calib[r][j], wtot);
               h_reco_jet_pt_calib_binned[r]->Fill(jet_reco_pt_calib[r][j], wtot);
               h_reco_jet_eta[r]->Fill(jet_reco_eta[r][j], wtot);
               h_reco_jet_phi[r]->Fill(jet_reco_phi[r][j], wtot);
               h_reco_jet_eta_phi[r]->Fill(jet_reco_eta[r][j], jet_reco_phi[r][j], wtot);
               if (std::abs(jet_reco_eta[r][j]) >= jet_eta_cut_r[r]) continue;
               if (jet_reco_pt_calib[r][j] > compare_pt_min) {
                  h_compare_all_reco_jet_pt_calib[r]->Fill(jet_reco_pt_calib[r][j], wtot);
                  h_compare_all_reco_jet_eta[r]->Fill(jet_reco_eta[r][j], wtot);
                  if (thiscentbin >= 0) {
                     h_compare_all_reco_jet_pt_calib_cent[r][thiscentbin]->Fill(jet_reco_pt_calib[r][j], wtot);
                     h_compare_all_reco_jet_eta_cent[r][thiscentbin]->Fill(jet_reco_eta[r][j], wtot);
                  }
               }
               if (jet_reco_pt_calib[r][j] > max_reco_calib) {
                  max_reco_calib = jet_reco_pt_calib[r][j];
                  i_lead_reco = j;
               }
               if (thiscentbin >= 0 && jet_reco_pt_calib[r][j] >= jet_lead_pt_cut) {
                  h_reco_jet_pt_calib_cent_all[r]->Fill(jet_reco_pt_calib[r][j], wtot);
                  h_jet_pt_cent[r][thiscentbin]->Fill(jet_reco_pt[r][j], wtot);
                  h_jet_pt_calib_cent[r][thiscentbin]->Fill(jet_reco_pt_calib[r][j], wtot);
               }
            }
            if (i_lead_reco >= 0) {
               h_leading_reco_pt_calib[r]->Fill(jet_reco_pt_calib[r][i_lead_reco], wtot);
               h_leading_reco_eta[r]->Fill(jet_reco_eta[r][i_lead_reco], wtot);
               if (thiscentbin >= 0) {
                  h_leading_reco_pt_calib_cent[r][thiscentbin]->Fill(jet_reco_pt_calib[r][i_lead_reco], wtot);
                  h_leading_reco_eta_cent[r][thiscentbin]->Fill(jet_reco_eta[r][i_lead_reco], wtot);
               }
            }
         }

         // Truth jets (truth vertex)
         if (pass_truth_event) {
            h_njets_truth[r]->Fill(nJetsTruth[r], wtot);

            int i_lead_truth = -1;
            float max_truth_pt = -1.;
            for (int j = 0; j < nJetsTruth[r]; ++j) {
               h_truth_jet_pt[r]->Fill(jet_truth_pt[r][j], wtot);
               h_truth_jet_pt_binned[r]->Fill(jet_truth_pt[r][j], wtot);
               h_truth_jet_eta[r]->Fill(jet_truth_eta[r][j], wtot);
               h_truth_jet_phi[r]->Fill(jet_truth_phi[r][j], wtot);
               h_truth_jet_eta_phi[r]->Fill(jet_truth_eta[r][j], jet_truth_phi[r][j], wtot);
               if (jet_truth_pt[r][j] > max_truth_pt) {
                  max_truth_pt = jet_truth_pt[r][j];
                  i_lead_truth = j;
               }
               if (thiscentbin >= 0 && jet_truth_pt[r][j] >= jet_lead_pt_cut)
                  h_truth_jet_pt_cent[r][thiscentbin]->Fill(jet_truth_pt[r][j], wtot);
            }
            if (i_lead_truth >= 0) {
               h_leading_truth_pt[r]->Fill(jet_truth_pt[r][i_lead_truth], wtot);
            }
         }

         if (pass_reco_event && pass_truth_event) {
            int i_lead_reco = -1;
            float max_reco_calib = -1.;
            for (int j = 0; j < nJetsReco[r]; ++j) {
               if (jet_reco_pt_calib[r][j] > max_reco_calib) {
                  max_reco_calib = jet_reco_pt_calib[r][j];
                  i_lead_reco = j;
               }
            }
            int i_lead_truth = -1;
            float max_truth_pt = -1;
            for (int j = 0; j < nJetsTruth[r]; ++j) {
               if (jet_truth_pt[r][j] > max_truth_pt) {
                  max_truth_pt = jet_truth_pt[r][j];
                  i_lead_truth = j;
               }
            }
            if (i_lead_reco >= 0 && i_lead_truth >= 0) {
               h_leading_reco_vs_truth_pt[r]->Fill(jet_truth_pt[r][i_lead_truth], jet_reco_pt_calib[r][i_lead_reco], wtot);
            }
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

   for (int ic = 0; ic < nCentBins; ++ic) {
      h_mbd_charge_sum_cent[ic]->Write();
      h_totalcalo_et_cent[ic]->Write();
   }
   for (int r = 0; r < kNR; ++r) {
      h_njets_reco[r]->Write();
      h_njets_truth[r]->Write();

      h_reco_jet_pt[r]->Write();
      h_reco_jet_pt_calib[r]->Write();
      h_reco_jet_pt_calib_binned[r]->Write();
      h_reco_jet_pt_calib_cent_all[r]->Write();
      h_reco_jet_eta[r]->Write();
      h_reco_jet_phi[r]->Write();
      h_reco_jet_eta_phi[r]->Write();
      h_compare_all_reco_jet_pt_calib[r]->Write();
      h_compare_all_reco_jet_eta[r]->Write();

      h_truth_jet_pt[r]->Write();
      h_truth_jet_pt_binned[r]->Write();
      h_truth_jet_eta[r]->Write();
      h_truth_jet_phi[r]->Write();
      h_truth_jet_eta_phi[r]->Write();

      h_leading_reco_pt_calib[r]->Write();
      h_leading_reco_eta[r]->Write();
      h_leading_truth_pt[r]->Write();
      h_leading_reco_vs_truth_pt[r]->Write();

      for (int ic = 0; ic < nCentBins; ++ic) {
         h_leading_reco_pt_calib_cent[r][ic]->Write();
         h_leading_reco_eta_cent[r][ic]->Write();
         h_jet_pt_cent[r][ic]->Write();
         h_jet_pt_calib_cent[r][ic]->Write();
         h_truth_jet_pt_cent[r][ic]->Write();
         h_compare_all_reco_jet_pt_calib_cent[r][ic]->Write();
         h_compare_all_reco_jet_eta_cent[r][ic]->Write();
      }
   }

   wf->Close();
   f->Close();
   cout << "Wrote " << out_path << endl;
}

void MakeBasicHistsJetsMC(bool use_MB_pt_cuts = false, bool applyETWeight = true, bool applyVZWeight = true,
                          int nthreads = 1)
{
   if (nthreads < 1) nthreads = 1;
   const char *skim_path = "../TTrees/MC/outree_skimjet_inclusive_merged.root";
   const char *out_path = "histjet_MC_inclusive.root";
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
   const Long64_t nentries = t->GetEntries();
   f->Close();
   if (nthreads > nentries && nentries > 0) nthreads = (int)nentries;
   const Long64_t entries_per_thread = nentries / nthreads;

   bool all_success = true;
   std::vector<pid_t> pids;
   for (int i = 0; i < nthreads; i++) {
      const Long64_t startEv = i * entries_per_thread;
      const Long64_t endEv = (i == nthreads - 1) ? nentries : (i + 1) * entries_per_thread;
      const pid_t pid = fork();
      if (pid == 0) {
         MakeBasicHistsJetsMC_thread(use_MB_pt_cuts, applyETWeight, applyVZWeight, startEv, endEv, i);
         _exit(0);
      } else if (pid < 0) {
         cerr << "Fork failed!" << endl;
         all_success = false;
         break;
      }
      pids.push_back(pid);
   }
   int status = 0;
   for (pid_t pid : pids) {
      if (waitpid(pid, &status, 0) == -1) {
         cerr << "Error waiting for process " << pid << endl;
         all_success = false;
      } else if (!WIFEXITED(status) || WEXITSTATUS(status) != 0) {
         cerr << "Process " << pid << " exited with error!" << endl;
         all_success = false;
      }
   }
   if (!all_success) {
      cerr << "One or more threads failed..." << endl;
      return;
   }

   const std::string merge_cmd = Form("hadd -d $TMPDIR -f %s histjet_MC_inclusive_thread*.root", out_path);
   cout << "Merging output files with command: " << merge_cmd << endl;
   if (system(merge_cmd.c_str()) != 0) {
      cerr << "Error merging files!" << endl;
      return;
   }
   if (system("rm histjet_MC_inclusive_thread*.root") != 0) {
      cerr << "Error cleaning up temporary files!" << endl;
      return;
   }
   cout << "All threads done. Output merged into " << out_path << endl;
}
