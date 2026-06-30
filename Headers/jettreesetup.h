//////////////////////////////////////////////////////////
// This class has been automatically generated on
// Tue Mar  3 09:57:52 2026 by ROOT version 6.32.06
// from TTree tree/
// found on file: ../Skimmer/outree_skimjet_data_trigger_jet12_merged.root
//////////////////////////////////////////////////////////

#ifndef jettreesetup_h
#define jettreesetup_h

#include <TROOT.h>
#include <TChain.h>
#include <TFile.h>

static const int kMaxJetTreeBranch = 10000;

   TTree          *fChain;   //!pointer to the analyzed TTree or TChain
   Int_t           fCurrent; //!current Tree number in a TChain

   // ── Common branches (data + MC) ─────────────────────────────────────────
   Float16_t       vz;
   Int_t           centbin;
   Float16_t       mbd_charge_sum;
   Float16_t       mbd_mean_time;
   Short_t         mbd_nhits_south;
   Short_t         mbd_nhits_north;
   // South/north MBD timing (data skimmer; declared for common access)
   Float16_t       mbd_time_south;
   Float16_t       mbd_time_north;
   // Calorimeter ET (MC skimmer; declared for common access)
   Float_t         totalemcal_et;
   Float_t         totalcalo_et;
   Bool_t          isdijet;          // true if event passes dijet selection (data + MC)

   // ── Data-only branches ───────────────────────────────────────────────────
   Int_t           runnumber;
   Float16_t       leading_jet_e;
   Float16_t       leading_jet_pt;
   Float16_t       leading_jet_eta;
   Float16_t       leading_jet_phi;
   Float16_t       leading_jet_time;
   Float16_t       leading_jet_mbd_time;
   Float16_t       leading_jet_pt_calib;
   Float16_t       leading_subjet_pt;
   Float16_t       leading_subjet_eta;
   Float16_t       leading_subjet_phi;
   Float16_t       leading_subjet_time;
   Float16_t       leading_subjet_mbd_time;
   Float16_t       leading_subjet_pt_calib;
   Float16_t       subleading_jet_pt;
   Float16_t       subleading_jet_eta;
   Float16_t       subleading_jet_phi;
   Float16_t       subleading_jet_time;
   Float16_t       subleading_jet_mbd_time;
   Float16_t       subleading_jet_pt_calib;
   Float16_t       subleading_subjet_pt;
   Float16_t       subleading_subjet_eta;
   Float16_t       subleading_subjet_phi;
   Float16_t       subleading_subjet_time;
   Float16_t       subleading_subjet_mbd_time;
   Float16_t       subleading_subjet_pt_calib;
   Short_t         nJets;
   Float16_t       jet_e[kMaxJetTreeBranch];            //[nJets]
   Float16_t       jet_pt[kMaxJetTreeBranch];           //[nJets]
   Float16_t       jet_eta[kMaxJetTreeBranch];          //[nJets]
   Float16_t       jet_phi[kMaxJetTreeBranch];          //[nJets]
   Float16_t       jet_time[kMaxJetTreeBranch];         //[nJets]
   Float16_t       jet_mbd_time[kMaxJetTreeBranch];     //[nJets]
   Float16_t       jet_calib_pt[kMaxJetTreeBranch];     //[nJets]
   Short_t         nJetsSub;
   Float16_t       jet_sub_pt[kMaxJetTreeBranch];       //[nJetsSub]
   Float16_t       jet_sub_eta[kMaxJetTreeBranch];      //[nJetsSub]
   Float16_t       jet_sub_e[kMaxJetTreeBranch];      //[nJetsSub]
   Float16_t       jet_sub_phi[kMaxJetTreeBranch];      //[nJetsSub]
   Float16_t       jet_sub_time[kMaxJetTreeBranch];     //[nJetsSub]
   Float16_t       jet_sub_mbd_time[kMaxJetTreeBranch]; //[nJetsSub]
   Float16_t       jet_sub_calib_pt[kMaxJetTreeBranch]; //[nJetsSubCalib]
   Float16_t       jet_sub_calib_eta[kMaxJetTreeBranch];//[nJetsSubCalib]
   Float16_t       jet_sub_calib_phi[kMaxJetTreeBranch];//[nJetsSubCalib]
   Float16_t       jet_sub_emcalfrac[kMaxJetTreeBranch];//[nJetsSub]
   Float16_t       jet_sub_ihcalfrac[kMaxJetTreeBranch];//[nJetsSub]
   Float16_t       jet_sub_ohcalfrac[kMaxJetTreeBranch];//[nJetsSub]
   Float16_t       dijet_dphi;
   Float16_t       dijet_xj;
   Float16_t       dijet_dphi_sub;
   Float16_t       dijet_xj_sub;

   // ── MC-only branches ─────────────────────────────────────────────────────
   Float_t         truthvz;       // MC-gen / embedded truth vertex z [cm] (optional branch)
   Float_t         totaltruth_et; // MC truth ΣE_T [GeV]
   Double_t        weight;
   Int_t           nJetsReco;
   Float_t         jet_reco_e[kMaxJetTreeBranch];         //[nJetsReco]
   Float_t         jet_reco_pt[kMaxJetTreeBranch];         //[nJetsReco]
   Float_t         jet_reco_pt_calib[kMaxJetTreeBranch];   //[nJetsReco]
   Float_t         jet_reco_eta[kMaxJetTreeBranch];        //[nJetsReco]
   Float_t         jet_reco_phi[kMaxJetTreeBranch];        //[nJetsReco]
   Float_t         jetfrac_ihcal[kMaxJetTreeBranch];   //[nJetsReco]
   Float_t         jetfrac_emcal[kMaxJetTreeBranch];   //[nJetsReco]
   Float_t         jetfrac_ohcal[kMaxJetTreeBranch];   //[nJetsReco]
   Int_t           nJetsTruth;
   Float_t         jet_truth_pt[kMaxJetTreeBranch];        //[nJetsTruth]
   Float_t         jet_truth_eta[kMaxJetTreeBranch];       //[nJetsTruth]
   Float_t         jet_truth_phi[kMaxJetTreeBranch];       //[nJetsTruth]

   TBranch        *b_vz;            //!
   TBranch        *b_centbin;       //!
   TBranch        *b_mbd_charge_sum;//!
   TBranch        *b_mbd_mean_time; //!
   TBranch        *b_mbd_nhits_south;//!
   TBranch        *b_mbd_nhits_north;//!
   TBranch        *b_mbd_time_south;//!
   TBranch        *b_mbd_time_north;//!
   TBranch        *b_totalemcal_et; //!
   TBranch        *b_totalcalo_et;  //!
   TBranch        *b_isdijet;       //!

   TBranch        *b_runnumber;   //!
   TBranch        *b_leading_jet_e;   //!
   TBranch        *b_leading_jet_pt;   //!
   TBranch        *b_leading_jet_eta;   //!
   TBranch        *b_leading_jet_phi;   //!
   TBranch        *b_leading_jet_time;   //!
   TBranch        *b_leading_jet_mbd_time;   //!
   TBranch        *b_leading_jet_pt_calib;   //!
   TBranch        *b_leading_subjet_pt;   //!
   TBranch        *b_leading_subjet_eta;   //!
   TBranch        *b_leading_subjet_phi;   //!
   TBranch        *b_leading_subjet_time;   //!
   TBranch        *b_leading_subjet_mbd_time;   //!
   TBranch        *b_leading_subjet_pt_calib;   //!
   TBranch        *b_subleading_jet_pt;   //!
   TBranch        *b_subleading_jet_eta;   //!
   TBranch        *b_subleading_jet_phi;   //!
   TBranch        *b_subleading_jet_time;   //!
   TBranch        *b_subleading_jet_mbd_time;   //!
   TBranch        *b_subleading_jet_pt_calib;   //!
   TBranch        *b_subleading_subjet_pt;   //!
   TBranch        *b_subleading_subjet_eta;   //!
   TBranch        *b_subleading_subjet_phi;   //!
   TBranch        *b_subleading_subjet_time;   //!
   TBranch        *b_subleading_subjet_mbd_time;   //!
   TBranch        *b_subleading_subjet_pt_calib;   //!
   TBranch        *b_nJets;   //!
   TBranch        *b_jet_e;   //!
   TBranch        *b_jet_pt;   //!
   TBranch        *b_jet_eta;   //!
   TBranch        *b_jet_phi;   //!
   TBranch        *b_jet_time;   //!
   TBranch        *b_jet_mbd_time;   //!
   TBranch        *b_jet_calib_pt;   //!
   TBranch        *b_nJetsSub;   //!
   TBranch        *b_jet_sub_pt;   //!
   TBranch        *b_jet_sub_e;   //!
   TBranch        *b_jet_sub_eta;   //!
   TBranch        *b_jet_sub_phi;   //!
   TBranch        *b_jet_sub_time;   //!
   TBranch        *b_jet_sub_mbd_time;   //!
   TBranch        *b_nJetsSubCalib;   //!
   TBranch        *b_jet_sub_calib_pt;   //!
   TBranch        *b_jet_sub_calib_eta;   //!
   TBranch        *b_jet_sub_calib_phi;   //!
   TBranch        *b_jet_sub_emcalfrac;   //!
   TBranch        *b_jet_sub_ihcalfrac;   //!
   TBranch        *b_jet_sub_ohcalfrac;   //!
   TBranch        *b_dijet_dphi;   //!
   TBranch        *b_dijet_xj;   //!
   TBranch        *b_dijet_dphi_sub;   //!
   TBranch        *b_dijet_xj_sub;   //!

   TBranch        *b_truthvz;           //!
   TBranch        *b_totaltruth_et;     //!
   TBranch        *b_weight;            //!
   TBranch        *b_nJetsReco;         //!
   TBranch        *b_jet_reco_pt;       //!
   TBranch        *b_jet_reco_pt_calib; //!
   TBranch        *b_jet_reco_e;      //!
   TBranch        *b_jet_reco_eta;      //!
   TBranch        *b_jet_reco_phi;      //!
   TBranch        *b_jetfrac_ihcal; //!
   TBranch        *b_jetfrac_emcal; //!
   TBranch        *b_jetfrac_ohcal; //!
   TBranch        *b_nJetsTruth;        //!
   TBranch        *b_jet_truth_pt;      //!
   TBranch        *b_jet_truth_eta;     //!
   TBranch        *b_jet_truth_phi;     //!



void jettreesetup(TTree *fChain, bool isMC)
{
   fChain->SetBranchAddress("vz",            &vz,            &b_vz);
   fChain->SetBranchAddress("centbin",       &centbin,       &b_centbin);
   fChain->SetBranchAddress("mbd_charge_sum",&mbd_charge_sum,&b_mbd_charge_sum);
   fChain->SetBranchAddress("mbd_mean_time", &mbd_mean_time, &b_mbd_mean_time);
   if (fChain->GetBranch("mbd_nhits_south")) {
      fChain->SetBranchAddress("mbd_nhits_south", &mbd_nhits_south, &b_mbd_nhits_south);
   } else {
      mbd_nhits_south = 0;
   }
   if (fChain->GetBranch("mbd_nhits_north")) {
      fChain->SetBranchAddress("mbd_nhits_north", &mbd_nhits_north, &b_mbd_nhits_north);
   } else {
      mbd_nhits_north = 0;
   }
   fChain->SetBranchAddress("totalemcal_et",    &totalemcal_et,    &b_totalemcal_et);
   fChain->SetBranchAddress("totalcalo_et",     &totalcalo_et,     &b_totalcalo_et);
   if (fChain->GetBranch("mbd_time_south")) {
      fChain->SetBranchAddress("mbd_time_south", &mbd_time_south, &b_mbd_time_south);
   } else {
      mbd_time_south = 0.;
   }
   if (fChain->GetBranch("mbd_time_north")) {
      fChain->SetBranchAddress("mbd_time_north", &mbd_time_north, &b_mbd_time_north);
   } else {
      mbd_time_north = 0.;
   }
   if (fChain->GetBranch("isdijet")) {
      fChain->SetBranchAddress("isdijet", &isdijet, &b_isdijet);
   } else {
      isdijet = false;
   }

   if (isMC)
   {
      if (fChain->GetBranch("truthvz")) {
         fChain->SetBranchAddress("truthvz", &truthvz, &b_truthvz);
      } else {
         truthvz = 0.;
      }
      if (fChain->GetBranch("totaltruth_et")) {
         fChain->SetBranchAddress("totaltruth_et", &totaltruth_et, &b_totaltruth_et);
      } else {
         totaltruth_et = 0.;
      }
      fChain->SetBranchAddress("weight",             &weight,           &b_weight);
      fChain->SetBranchAddress("nJetsReco",          &nJetsReco,        &b_nJetsReco);
      fChain->SetBranchAddress("jet_reco_pt",        jet_reco_pt,       &b_jet_reco_pt);
      fChain->SetBranchAddress("jet_reco_pt_calib",  jet_reco_pt_calib, &b_jet_reco_pt_calib);
      fChain->SetBranchAddress("jet_reco_e",         jet_reco_e,        &b_jet_reco_e);
      fChain->SetBranchAddress("jet_reco_eta",       jet_reco_eta,      &b_jet_reco_eta);
      fChain->SetBranchAddress("jet_reco_phi",       jet_reco_phi,      &b_jet_reco_phi);
      fChain->SetBranchAddress("jetfrac_emcal",      jetfrac_emcal,     &b_jetfrac_emcal);
      fChain->SetBranchAddress("jetfrac_ihcal",      jetfrac_ihcal,     &b_jetfrac_ihcal);
      fChain->SetBranchAddress("jetfrac_ohcal",      jetfrac_ohcal,     &b_jetfrac_ohcal);
      fChain->SetBranchAddress("nJetsTruth",         &nJetsTruth,       &b_nJetsTruth);
      fChain->SetBranchAddress("jet_truth_pt",       jet_truth_pt,      &b_jet_truth_pt);
      fChain->SetBranchAddress("jet_truth_eta",      jet_truth_eta,     &b_jet_truth_eta);
      fChain->SetBranchAddress("jet_truth_phi",      jet_truth_phi,     &b_jet_truth_phi);
   }
   else
   {
      fChain->SetBranchAddress("runnumber",      &runnumber,      &b_runnumber);
      fChain->SetBranchAddress("leading_jet_e",              &leading_jet_e,              &b_leading_jet_e);
      fChain->SetBranchAddress("leading_jet_pt",             &leading_jet_pt,             &b_leading_jet_pt);
      fChain->SetBranchAddress("leading_jet_eta",            &leading_jet_eta,            &b_leading_jet_eta);
      fChain->SetBranchAddress("leading_jet_phi",            &leading_jet_phi,            &b_leading_jet_phi);
      fChain->SetBranchAddress("leading_jet_time",           &leading_jet_time,           &b_leading_jet_time);
      fChain->SetBranchAddress("leading_jet_mbd_time",       &leading_jet_mbd_time,       &b_leading_jet_mbd_time);
      fChain->SetBranchAddress("leading_jet_pt_calib",       &leading_jet_pt_calib,       &b_leading_jet_pt_calib);
      fChain->SetBranchAddress("leading_subjet_pt",          &leading_subjet_pt,          &b_leading_subjet_pt);
      fChain->SetBranchAddress("leading_subjet_eta",         &leading_subjet_eta,         &b_leading_subjet_eta);
      fChain->SetBranchAddress("leading_subjet_phi",         &leading_subjet_phi,         &b_leading_subjet_phi);
      fChain->SetBranchAddress("leading_subjet_time",        &leading_subjet_time,        &b_leading_subjet_time);
      fChain->SetBranchAddress("leading_subjet_mbd_time",    &leading_subjet_mbd_time,    &b_leading_subjet_mbd_time);
      fChain->SetBranchAddress("leading_subjet_pt_calib",    &leading_subjet_pt_calib,    &b_leading_subjet_pt_calib);
      fChain->SetBranchAddress("subleading_jet_pt",          &subleading_jet_pt,          &b_subleading_jet_pt);
      fChain->SetBranchAddress("subleading_jet_eta",         &subleading_jet_eta,         &b_subleading_jet_eta);
      fChain->SetBranchAddress("subleading_jet_phi",         &subleading_jet_phi,         &b_subleading_jet_phi);
      fChain->SetBranchAddress("subleading_jet_time",        &subleading_jet_time,        &b_subleading_jet_time);
      fChain->SetBranchAddress("subleading_jet_mbd_time",    &subleading_jet_mbd_time,    &b_subleading_jet_mbd_time);
      fChain->SetBranchAddress("subleading_jet_pt_calib",    &subleading_jet_pt_calib,    &b_subleading_jet_pt_calib);
      fChain->SetBranchAddress("subleading_subjet_pt",       &subleading_subjet_pt,       &b_subleading_subjet_pt);
      fChain->SetBranchAddress("subleading_subjet_eta",      &subleading_subjet_eta,      &b_subleading_subjet_eta);
      fChain->SetBranchAddress("subleading_subjet_phi",      &subleading_subjet_phi,      &b_subleading_subjet_phi);
      fChain->SetBranchAddress("subleading_subjet_time",     &subleading_subjet_time,     &b_subleading_subjet_time);
      fChain->SetBranchAddress("subleading_subjet_mbd_time", &subleading_subjet_mbd_time, &b_subleading_subjet_mbd_time);
      fChain->SetBranchAddress("subleading_subjet_pt_calib", &subleading_subjet_pt_calib, &b_subleading_subjet_pt_calib);
      fChain->SetBranchAddress("nJets",            &nJets,            &b_nJets);
      fChain->SetBranchAddress("jet_e",             jet_e,             &b_jet_e);
      fChain->SetBranchAddress("jet_pt",            jet_pt,            &b_jet_pt);
      fChain->SetBranchAddress("jet_eta",           jet_eta,           &b_jet_eta);
      fChain->SetBranchAddress("jet_phi",           jet_phi,           &b_jet_phi);
      fChain->SetBranchAddress("jet_time",          jet_time,          &b_jet_time);
      fChain->SetBranchAddress("jet_mbd_time",      jet_mbd_time,      &b_jet_mbd_time);
      fChain->SetBranchAddress("jet_calib_pt",      jet_calib_pt,      &b_jet_calib_pt);
      fChain->SetBranchAddress("nJetsSub",          &nJetsSub,         &b_nJetsSub);
      fChain->SetBranchAddress("jet_sub_pt",        jet_sub_pt,        &b_jet_sub_pt);
      fChain->SetBranchAddress("jet_sub_e",       jet_sub_e,       &b_jet_sub_e);
      fChain->SetBranchAddress("jet_sub_eta",       jet_sub_eta,       &b_jet_sub_eta);
      fChain->SetBranchAddress("jet_sub_phi",       jet_sub_phi,       &b_jet_sub_phi);
      fChain->SetBranchAddress("jet_sub_time",      jet_sub_time,      &b_jet_sub_time);
      fChain->SetBranchAddress("jet_sub_mbd_time",  jet_sub_mbd_time,  &b_jet_sub_mbd_time);
      fChain->SetBranchAddress("jet_sub_calib_pt",  jet_sub_calib_pt,  &b_jet_sub_calib_pt);
      fChain->SetBranchAddress("jet_sub_calib_eta", jet_sub_calib_eta, &b_jet_sub_calib_eta);
      fChain->SetBranchAddress("jet_sub_calib_phi", jet_sub_calib_phi, &b_jet_sub_calib_phi);
      if (fChain->GetBranch("jet_sub_emcalfrac")) {
         fChain->SetBranchAddress("jet_sub_emcalfrac", jet_sub_emcalfrac, &b_jet_sub_emcalfrac);
      }
      if (fChain->GetBranch("jet_sub_ihcalfrac")) {
         fChain->SetBranchAddress("jet_sub_ihcalfrac", jet_sub_ihcalfrac, &b_jet_sub_ihcalfrac);
      }
      if (fChain->GetBranch("jet_sub_ohcalfrac")) {
         fChain->SetBranchAddress("jet_sub_ohcalfrac", jet_sub_ohcalfrac, &b_jet_sub_ohcalfrac);
      }
      fChain->SetBranchAddress("dijet_dphi",     &dijet_dphi,     &b_dijet_dphi);
      fChain->SetBranchAddress("dijet_xj",       &dijet_xj,       &b_dijet_xj);
      fChain->SetBranchAddress("dijet_dphi_sub", &dijet_dphi_sub, &b_dijet_dphi_sub);
      fChain->SetBranchAddress("dijet_xj_sub",   &dijet_xj_sub,   &b_dijet_xj_sub);
   }
}

#endif
