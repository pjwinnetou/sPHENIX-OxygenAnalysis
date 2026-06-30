#ifndef treesetting_h
#define treesetting_h

#include <TROOT.h>
#include <TChain.h>
#include <TFile.h>

static const int kMaxBranch = 10000;
TTree          *fChain;   //!pointer to the analyzed TTree or TChain
Int_t           fCurrent; //!current Tree number in a TChain

   Int_t           RunNumber;
   Float_t         vz;
   Int_t           centbin;
   Bool_t          isMinBias;
   Short_t         mbd_nhits_south;
   Short_t         mbd_nhits_north;
   Float_t         mbd_charge_south;
   Float_t         mbd_charge_north;
   Float_t         mbd_mean_time;
   Float_t         totalemcal_et;
   Float_t         totalihcal_et;
   Float_t         totalohcal_et;
   Bool_t          ScaledTriggerBit[64];
   Bool_t          LiveTriggerBit[64];
   Short_t         nClustersMother;
   Float16_t       cluster_mother_eta[kMaxBranch];   //[nClustersMother]
   Float16_t       cluster_mother_phi[kMaxBranch];   //[nClustersMother]
   Float16_t       cluster_mother_e[kMaxBranch];   //[nClustersMother]
   Float16_t       cluster_mother_meantime[kMaxBranch];   //[nClustersMother]
   Float16_t       cluster_mother_drad[kMaxBranch];   //[nClustersMother]
   Float16_t       cluster_mother_e11e33[kMaxBranch];   //[nClustersMother]
   Float16_t       cluster_mother_e32e35[kMaxBranch];   //[nClustersMother]
   Float16_t       cluster_mother_et1[kMaxBranch];   //[nClustersMother]
   Float16_t       cluster_mother_weta_cogx[kMaxBranch];   //[nClustersMother]
   Float16_t       cluster_mother_wphi_cogx[kMaxBranch];   //[nClustersMother]
   Float16_t       cluster_mother_iso03_emcal[kMaxBranch];   //[nClustersMother]
   Float16_t       cluster_mother_iso03_ihcal[kMaxBranch];   //[nClustersMother]
   Float16_t       cluster_mother_iso03_ohcal[kMaxBranch];   //[nClustersMother]
   Float16_t       cluster_mother_iso04_emcal[kMaxBranch];   //[nClustersMother]
   Float16_t       cluster_mother_iso04_ihcal[kMaxBranch];   //[nClustersMother]
   Float16_t       cluster_mother_iso04_ohcal[kMaxBranch];   //[nClustersMother]
   Float16_t       cluster_mother_bdt[kMaxBranch];   //[nClustersMother]
   Short_t         nJets;
   Float16_t       jet_e[kMaxBranch];   //[nJets]
   Float16_t       jet_pt[kMaxBranch];   //[nJets]
   Float16_t       jet_eta[kMaxBranch];   //[nJets]
   Float16_t       jet_phi[kMaxBranch];   //[nJets]
   Float16_t       jet_meantime[kMaxBranch];   //[nJets]
   Float16_t       jetfrac_ihcal[kMaxBranch];   //[nJets]
   Float16_t       jetfrac_ohcal[kMaxBranch];   //[nJets]
   Float16_t       jetfrac_emcal[kMaxBranch];   //[nJets]
   Float16_t       jet_calib_pt[kMaxBranch];   //[nJets]
   Short_t         nJetsSub;
   Float16_t       jet_sub_e[kMaxBranch];   //[nJetsSub]
   Float16_t       jet_sub_pt[kMaxBranch];   //[nJetsSub]
   Float16_t       jet_sub_eta[kMaxBranch];   //[nJetsSub]
   Float16_t       jet_sub_phi[kMaxBranch];   //[nJetsSub]
   Float16_t       jet_sub_meantime[kMaxBranch];   //[nJetsSub]
   Float16_t       jetfrac_sub_ihcal[kMaxBranch];   //[nJetsSub]
   Float16_t       jetfrac_sub_ohcal[kMaxBranch];   //[nJetsSub]
   Float16_t       jetfrac_sub_emcal[kMaxBranch];   //[nJetsSub]
   Float16_t       jet_sub_calib_pt[kMaxBranch];   //[nJetsSub]
   Float16_t       jet_sub_UE_emcal[kMaxBranch];   //[nJetsSub]
   Float16_t       jet_sub_UE_ihcal[kMaxBranch];   //[nJetsSub]
   Float16_t       jet_sub_UE_ohcal[kMaxBranch];   //[nJetsSub]

   // List of branches
   TBranch        *b_RunNumber;   //!
   TBranch        *b_vz;   //!
   TBranch        *b_centbin;   //!
   TBranch        *b_isMinBias;   //!
   TBranch        *b_mbd_nhits_south;   //!
   TBranch        *b_mbd_nhits_north;   //!
   TBranch        *b_mbd_charge_south;   //!
   TBranch        *b_mbd_charge_north;   //!
   TBranch        *b_mbd_mean_time;   //!
   TBranch        *b_totalemcal_et;   //!
   TBranch        *b_totalihcal_et;   //!
   TBranch        *b_totalohcal_et;   //!
   TBranch        *b_ScaledTriggerBit;   //!
   TBranch        *b_LiveTriggerBit;   //!
   TBranch        *b_nClustersMother;   //!
   TBranch        *b_cluster_mother_eta;   //!
   TBranch        *b_cluster_mother_phi;   //!
   TBranch        *b_cluster_mother_e;   //!
   TBranch        *b_cluster_mother_meantime;   //!
   TBranch        *b_cluster_mother_drad;   //!
   TBranch        *b_cluster_mother_e11e33;   //!
   TBranch        *b_cluster_mother_e32e35;   //!
   TBranch        *b_cluster_mother_et1;   //!
   TBranch        *b_cluster_mother_weta_cogx;   //!
   TBranch        *b_cluster_mother_wphi_cogx;   //!
   TBranch        *b_cluster_mother_iso03_emcal;   //!
   TBranch        *b_cluster_mother_iso03_ihcal;   //!
   TBranch        *b_cluster_mother_iso03_ohcal;   //!
   TBranch        *b_cluster_mother_iso04_emcal;   //!
   TBranch        *b_cluster_mother_iso04_ihcal;   //!
   TBranch        *b_cluster_mother_iso04_ohcal;   //!
   TBranch        *b_cluster_mother_bdt;   //!
   TBranch        *b_nJets;   //!
   TBranch        *b_jet_e;   //!
   TBranch        *b_jet_pt;   //!
   TBranch        *b_jet_eta;   //!
   TBranch        *b_jet_phi;   //!
   TBranch        *b_jet_meantime;   //!
   TBranch        *b_jetfrac_ihcal;   //!
   TBranch        *b_jetfrac_ohcal;   //!
   TBranch        *b_jetfrac_emcal;   //!
   TBranch        *b_jet_calib_pt;   //!
   TBranch        *b_nJetsSub;   //!
   TBranch        *b_jet_sub_e;   //!
   TBranch        *b_jet_sub_pt;   //!
   TBranch        *b_jet_sub_eta;   //!
   TBranch        *b_jet_sub_phi;   //!
   TBranch        *b_jet_sub_meantime;   //!
   TBranch        *b_jetfrac_sub_ihcal;   //!
   TBranch        *b_jetfrac_sub_ohcal;   //!
   TBranch        *b_jetfrac_sub_emcal;   //!
   TBranch        *b_jet_sub_calib_pt;   //!
   TBranch        *b_jet_sub_UE_emcal;   //!
   TBranch        *b_jet_sub_UE_ihcal;   //!
   TBranch        *b_jet_sub_UE_ohcal;   //!


void treesetting(TTree *fChain, bool isMC)
{
   fChain->SetBranchAddress("RunNumber", &RunNumber, &b_RunNumber);
   fChain->SetBranchAddress("vz", &vz, &b_vz);
   fChain->SetBranchAddress("centbin", &centbin, &b_centbin);
   fChain->SetBranchAddress("isMinBias", &isMinBias, &b_isMinBias);
   fChain->SetBranchAddress("mbd_nhits_south", &mbd_nhits_south, &b_mbd_nhits_south);
   fChain->SetBranchAddress("mbd_nhits_north", &mbd_nhits_north, &b_mbd_nhits_north);
   fChain->SetBranchAddress("mbd_charge_south", &mbd_charge_south, &b_mbd_charge_south);
   fChain->SetBranchAddress("mbd_charge_north", &mbd_charge_north, &b_mbd_charge_north);
   fChain->SetBranchAddress("mbd_mean_time", &mbd_mean_time, &b_mbd_mean_time);
   fChain->SetBranchAddress("totalemcal_et", &totalemcal_et, &b_totalemcal_et);
   fChain->SetBranchAddress("totalihcal_et", &totalihcal_et, &b_totalihcal_et);
   fChain->SetBranchAddress("totalohcal_et", &totalohcal_et, &b_totalohcal_et);
   fChain->SetBranchAddress("ScaledTriggerBit", ScaledTriggerBit, &b_ScaledTriggerBit);
   fChain->SetBranchAddress("LiveTriggerBit", LiveTriggerBit, &b_LiveTriggerBit);
   fChain->SetBranchAddress("nClustersMother", &nClustersMother, &b_nClustersMother);
   fChain->SetBranchAddress("cluster_mother_eta", cluster_mother_eta, &b_cluster_mother_eta);
   fChain->SetBranchAddress("cluster_mother_phi", cluster_mother_phi, &b_cluster_mother_phi);
   fChain->SetBranchAddress("cluster_mother_e", cluster_mother_e, &b_cluster_mother_e);
   fChain->SetBranchAddress("cluster_mother_meantime", cluster_mother_meantime, &b_cluster_mother_meantime);
   fChain->SetBranchAddress("cluster_mother_drad", cluster_mother_drad, &b_cluster_mother_drad);
   fChain->SetBranchAddress("cluster_mother_e11e33", cluster_mother_e11e33, &b_cluster_mother_e11e33);
   fChain->SetBranchAddress("cluster_mother_e32e35", cluster_mother_e32e35, &b_cluster_mother_e32e35);
   fChain->SetBranchAddress("cluster_mother_et1", cluster_mother_et1, &b_cluster_mother_et1);
   fChain->SetBranchAddress("cluster_mother_weta_cogx", cluster_mother_weta_cogx, &b_cluster_mother_weta_cogx);
   fChain->SetBranchAddress("cluster_mother_wphi_cogx", cluster_mother_wphi_cogx, &b_cluster_mother_wphi_cogx);
   fChain->SetBranchAddress("cluster_mother_iso03_emcal", cluster_mother_iso03_emcal, &b_cluster_mother_iso03_emcal);
   fChain->SetBranchAddress("cluster_mother_iso03_ihcal", cluster_mother_iso03_ihcal, &b_cluster_mother_iso03_ihcal);
   fChain->SetBranchAddress("cluster_mother_iso03_ohcal", cluster_mother_iso03_ohcal, &b_cluster_mother_iso03_ohcal);
   fChain->SetBranchAddress("cluster_mother_iso04_emcal", cluster_mother_iso04_emcal, &b_cluster_mother_iso04_emcal);
   fChain->SetBranchAddress("cluster_mother_iso04_ihcal", cluster_mother_iso04_ihcal, &b_cluster_mother_iso04_ihcal);
   fChain->SetBranchAddress("cluster_mother_iso04_ohcal", cluster_mother_iso04_ohcal, &b_cluster_mother_iso04_ohcal);
   fChain->SetBranchAddress("cluster_mother_bdt", cluster_mother_bdt, &b_cluster_mother_bdt);
   fChain->SetBranchAddress("nJets", &nJets, &b_nJets);
   fChain->SetBranchAddress("jet_e", jet_e, &b_jet_e);
   fChain->SetBranchAddress("jet_pt", jet_pt, &b_jet_pt);
   fChain->SetBranchAddress("jet_eta", jet_eta, &b_jet_eta);
   fChain->SetBranchAddress("jet_phi", jet_phi, &b_jet_phi);
   fChain->SetBranchAddress("jet_meantime", jet_meantime, &b_jet_meantime);
   fChain->SetBranchAddress("jetfrac_ihcal", jetfrac_ihcal, &b_jetfrac_ihcal);
   fChain->SetBranchAddress("jetfrac_ohcal", jetfrac_ohcal, &b_jetfrac_ohcal);
   fChain->SetBranchAddress("jetfrac_emcal", jetfrac_emcal, &b_jetfrac_emcal);
   fChain->SetBranchAddress("jet_calib_pt", jet_calib_pt, &b_jet_calib_pt);
   fChain->SetBranchAddress("nJetsSub", &nJetsSub, &b_nJetsSub);
   fChain->SetBranchAddress("jet_sub_e", jet_sub_e, &b_jet_sub_e);
   fChain->SetBranchAddress("jet_sub_pt", jet_sub_pt, &b_jet_sub_pt);
   fChain->SetBranchAddress("jet_sub_eta", jet_sub_eta, &b_jet_sub_eta);
   fChain->SetBranchAddress("jet_sub_phi", jet_sub_phi, &b_jet_sub_phi);
   fChain->SetBranchAddress("jet_sub_meantime", jet_sub_meantime, &b_jet_sub_meantime);
   fChain->SetBranchAddress("jetfrac_sub_ihcal", jetfrac_sub_ihcal, &b_jetfrac_sub_ihcal);
   fChain->SetBranchAddress("jetfrac_sub_ohcal", jetfrac_sub_ohcal, &b_jetfrac_sub_ohcal);
   fChain->SetBranchAddress("jetfrac_sub_emcal", jetfrac_sub_emcal, &b_jetfrac_sub_emcal);
   fChain->SetBranchAddress("jet_sub_calib_pt", jet_sub_calib_pt, &b_jet_sub_calib_pt);
   fChain->SetBranchAddress("jet_sub_UE_emcal", jet_sub_UE_emcal, &b_jet_sub_UE_emcal);
   fChain->SetBranchAddress("jet_sub_UE_ihcal", jet_sub_UE_ihcal, &b_jet_sub_UE_ihcal);
   fChain->SetBranchAddress("jet_sub_UE_ohcal", jet_sub_UE_ohcal, &b_jet_sub_UE_ohcal);
}

#endif 
