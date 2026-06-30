//////////////////////////////////////////////////////////
// This class has been automatically generated on
// Mon Mar  2 18:38:22 2026 by ROOT version 6.32.06
// from TTree tree/
// found on file: ../Skimmer/outree_skimphoton_data_trigger_photon5_merged.root
//////////////////////////////////////////////////////////

#ifndef photontreesetup_h
#define photontreesetup_h

#include <TROOT.h>
#include <TChain.h>
#include <TFile.h>

// Header file for the classes stored in the TTree if any.

   TTree          *fChain;   //!pointer to the analyzed TTree or TChain
   Int_t           fCurrent; //!current Tree number in a TChain

// Fixed size dimensions of array or collections stored in the TTree if any.

   // Declaration of leaf types
   Float16_t       leading_cluster_eta;
   Float16_t       leading_cluster_phi;
   Float16_t       leading_cluster_pt;
   Float16_t       leading_cluster_time;
   Float16_t       leading_cluster_iso03_emcal;
   Float16_t       leading_cluster_iso03_hcal;
   Float16_t       leading_cluster_iso04_emcal;
   Float16_t       leading_cluster_iso04_hcal;
   Float16_t       leading_cluster_bdt;
   Float16_t       vz;
   Int_t           centbin;
   Int_t           runnumber;
   Float16_t       mbd_charge_sum;
   Float16_t       mbd_mean_time;
   Float16_t       leading_cluster_mbd_time;
   Float16_t       leading_cluster_jet_pt;
   Float16_t       leading_cluster_jet_eta;
   Float16_t       leading_cluster_jet_phi;
   Float16_t       leading_cluster_jet_time;
   Float16_t       leading_cluster_jet_mbd_time;
   Float16_t       leading_cluster_jet_dphi;
   Float16_t       leading_cluster_jet_xjg;
   Float16_t       leading_cluster_jet_xjg_calib;
   Float16_t       leading_cluster_sub_jet_pt;
   Float16_t       leading_cluster_sub_jet_eta;
   Float16_t       leading_cluster_sub_jet_phi;
   Float16_t       leading_cluster_sub_jet_time;
   Float16_t       leading_cluster_sub_jet_mbd_time;
   Float16_t       leading_cluster_sub_jet_dphi;
   Float16_t       leading_cluster_sub_jet_xjg;
   Float16_t       leading_cluster_sub_jet_xjg_calib;
   Bool_t          bool_isother_jet;
   Bool_t          bool_isrecoil_jet;
   Bool_t          bool_isother_sub_jet;
   Bool_t          bool_isrecoil_sub_jet;


   // List of branches
   TBranch        *b_leading_cluster_eta;   //!
   TBranch        *b_leading_cluster_phi;   //!
   TBranch        *b_leading_cluster_pt;   //!
   TBranch        *b_leading_cluster_time;   //!
   TBranch        *b_leading_cluster_iso03_emcal;   //!
   TBranch        *b_leading_cluster_iso03_hcal;   //!
   TBranch        *b_leading_cluster_iso04_emcal;   //!
   TBranch        *b_leading_cluster_iso04_hcal;   //!
   TBranch        *b_leading_cluster_bdt;   //!
   TBranch        *b_vz;   //!
   TBranch        *b_centbin;   //!
   TBranch        *b_runnumber;   //!
   TBranch        *b_mbd_charge_sum;   //!
   TBranch        *b_mbd_mean_time;   //!
   TBranch        *b_leading_cluster_mbd_time;   //!
   TBranch        *b_leading_cluster_jet_pt;   //!
   TBranch        *b_leading_cluster_jet_eta;   //!
   TBranch        *b_leading_cluster_jet_phi;   //!
   TBranch        *b_leading_cluster_jet_time;   //!
   TBranch        *b_leading_cluster_jet_mbd_time;   //!
   TBranch        *b_leading_cluster_jet_dphi;   //!
   TBranch        *b_leading_cluster_jet_xjg;   //!
   TBranch        *b_leading_cluster_jet_xjg_calib;   //!
   TBranch        *b_leading_cluster_sub_jet_pt;   //!
   TBranch        *b_leading_cluster_sub_jet_eta;   //!
   TBranch        *b_leading_cluster_sub_jet_phi;   //!
   TBranch        *b_leading_cluster_sub_jet_time;   //!
   TBranch        *b_leading_cluster_sub_jet_mbd_time;   //!
   TBranch        *b_leading_cluster_sub_jet_dphi;   //!
   TBranch        *b_leading_cluster_sub_jet_xjg;   //!
   TBranch        *b_leading_cluster_sub_jet_xjg_calib;   //!
   TBranch        *b_bool_isother_jet;   //!
   TBranch        *b_bool_isrecoil_jet;   //!
   TBranch        *b_bool_isother_sub_jet;   //!
   TBranch        *b_bool_isrecoil_sub_jet;   //!

void photontreesetup(TTree *fChain, bool isMC)
{
   fChain->SetBranchAddress("leading_cluster_eta", &leading_cluster_eta, &b_leading_cluster_eta);
   fChain->SetBranchAddress("leading_cluster_phi", &leading_cluster_phi, &b_leading_cluster_phi);
   fChain->SetBranchAddress("leading_cluster_pt", &leading_cluster_pt, &b_leading_cluster_pt);
   fChain->SetBranchAddress("leading_cluster_time", &leading_cluster_time, &b_leading_cluster_time);
   fChain->SetBranchAddress("leading_cluster_iso03_emcal", &leading_cluster_iso03_emcal, &b_leading_cluster_iso03_emcal);
   fChain->SetBranchAddress("leading_cluster_iso03_hcal", &leading_cluster_iso03_hcal, &b_leading_cluster_iso03_hcal);
   fChain->SetBranchAddress("leading_cluster_iso04_emcal", &leading_cluster_iso04_emcal, &b_leading_cluster_iso04_emcal);
   fChain->SetBranchAddress("leading_cluster_iso04_hcal", &leading_cluster_iso04_hcal, &b_leading_cluster_iso04_hcal);
   fChain->SetBranchAddress("leading_cluster_bdt", &leading_cluster_bdt, &b_leading_cluster_bdt);
   fChain->SetBranchAddress("vz", &vz, &b_vz);
   fChain->SetBranchAddress("centbin", &centbin, &b_centbin);
   fChain->SetBranchAddress("runnumber", &runnumber, &b_runnumber);
   fChain->SetBranchAddress("mbd_charge_sum", &mbd_charge_sum, &b_mbd_charge_sum);
   fChain->SetBranchAddress("mbd_mean_time", &mbd_mean_time, &b_mbd_mean_time);
   fChain->SetBranchAddress("leading_cluster_mbd_time", &leading_cluster_mbd_time, &b_leading_cluster_mbd_time);
   fChain->SetBranchAddress("leading_cluster_jet_pt", &leading_cluster_jet_pt, &b_leading_cluster_jet_pt);
   fChain->SetBranchAddress("leading_cluster_jet_eta", &leading_cluster_jet_eta, &b_leading_cluster_jet_eta);
   fChain->SetBranchAddress("leading_cluster_jet_phi", &leading_cluster_jet_phi, &b_leading_cluster_jet_phi);
   fChain->SetBranchAddress("leading_cluster_jet_time", &leading_cluster_jet_time, &b_leading_cluster_jet_time);
   fChain->SetBranchAddress("leading_cluster_jet_mbd_time", &leading_cluster_jet_mbd_time, &b_leading_cluster_jet_mbd_time);
   fChain->SetBranchAddress("leading_cluster_jet_dphi", &leading_cluster_jet_dphi, &b_leading_cluster_jet_dphi);
   fChain->SetBranchAddress("leading_cluster_jet_xjg", &leading_cluster_jet_xjg, &b_leading_cluster_jet_xjg);
   fChain->SetBranchAddress("leading_cluster_jet_xjg_calib", &leading_cluster_jet_xjg_calib, &b_leading_cluster_jet_xjg_calib);
   fChain->SetBranchAddress("leading_cluster_sub_jet_pt", &leading_cluster_sub_jet_pt, &b_leading_cluster_sub_jet_pt);
   fChain->SetBranchAddress("leading_cluster_sub_jet_eta", &leading_cluster_sub_jet_eta, &b_leading_cluster_sub_jet_eta);
   fChain->SetBranchAddress("leading_cluster_sub_jet_phi", &leading_cluster_sub_jet_phi, &b_leading_cluster_sub_jet_phi);
   fChain->SetBranchAddress("leading_cluster_sub_jet_time", &leading_cluster_sub_jet_time, &b_leading_cluster_sub_jet_time);
   fChain->SetBranchAddress("leading_cluster_sub_jet_mbd_time", &leading_cluster_sub_jet_mbd_time, &b_leading_cluster_sub_jet_mbd_time);
   fChain->SetBranchAddress("leading_cluster_sub_jet_dphi", &leading_cluster_sub_jet_dphi, &b_leading_cluster_sub_jet_dphi);
   fChain->SetBranchAddress("leading_cluster_sub_jet_xjg", &leading_cluster_sub_jet_xjg, &b_leading_cluster_sub_jet_xjg);
   fChain->SetBranchAddress("leading_cluster_sub_jet_xjg_calib", &leading_cluster_sub_jet_xjg_calib, &b_leading_cluster_sub_jet_xjg_calib);
   fChain->SetBranchAddress("bool_isother_jet", &bool_isother_jet, &b_bool_isother_jet);
   fChain->SetBranchAddress("bool_isrecoil_jet", &bool_isrecoil_jet, &b_bool_isrecoil_jet);
   fChain->SetBranchAddress("bool_isother_sub_jet", &bool_isother_sub_jet, &b_bool_isother_sub_jet);
   fChain->SetBranchAddress("bool_isrecoil_sub_jet", &bool_isrecoil_sub_jet, &b_bool_isrecoil_sub_jet);
}

#endif
