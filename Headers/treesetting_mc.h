#ifndef treesetting_mc_h
#define treesetting_mc_h

#include <TROOT.h>
#include <TChain.h>
#include <TFile.h>

static const int kNJets = 300; 
Int_t           RunNumber;
Float_t         vz;
Int_t           centbin;
Bool_t          isMinBias;
Short_t         mbd_nhits_south;
Short_t         mbd_nhits_north;
Float_t         mbd_charge_south;
Float_t         mbd_charge_north;
Float_t         mbd_mean_time;
Float_t         totalemcalenergy;
Float_t         totalihcalenergy;
Float_t         totalohcalenergy;
Float_t         totalemcal_et;
Float_t         totalihcal_et;
Float_t         totalohcal_et;
Float_t         truth_sumet;
Float_t         truth_vz;
Float_t         truth_vx;
Float_t         truth_vy;
Int_t           ncoll;
Int_t           npart;
Float_t         bimp;
Short_t         nJets;
Float16_t       jet_e[kNJets];   //[nJets]
Float16_t       jet_pt[kNJets];   //[nJets]
Float16_t       jet_eta[kNJets];   //[nJets]
Float16_t       jet_phi[kNJets];   //[nJets]
Float16_t       jet_meantime[kNJets];   //[nJets]
Float16_t       jetfrac_ihcal[kNJets];   //[nJets]
Float16_t       jetfrac_ohcal[kNJets];   //[nJets]
Float16_t       jetfrac_emcal[kNJets];   //[nJets]
Float16_t       jet_calib_pt[kNJets];   //[nJets]
Short_t         nJetsSub;
Float16_t       jet_sub_e[kNJets];   //[nJetsSub]
Float16_t       jet_sub_pt[kNJets];   //[nJetsSub]
Float16_t       jet_sub_eta[kNJets];   //[nJetsSub]
Float16_t       jet_sub_phi[kNJets];   //[nJetsSub]
Float16_t       jet_sub_meantime[kNJets];   //[nJetsSub]
Float16_t       jetfrac_sub_ihcal[kNJets];   //[nJetsSub]
Float16_t       jetfrac_sub_ohcal[kNJets];   //[nJetsSub]
Float16_t       jetfrac_sub_emcal[kNJets];   //[nJetsSub]
Float16_t       jet_sub_calib_pt[kNJets];   //[nJetsSub]
Float16_t       jet_sub_UE_emcal[kNJets];   //[nJetsSub]
Float16_t       jet_sub_UE_ihcal[kNJets];   //[nJetsSub]
Float16_t       jet_sub_UE_ohcal[kNJets];   //[nJetsSub]
Short_t         nTruthJets;
Float16_t       truth_jet_e[kNJets];   //[nTruthJets]
Float16_t       truth_jet_pt[kNJets];   //[nTruthJets]
Float16_t       truth_jet_eta[kNJets];   //[nTruthJets]
Float16_t       truth_jet_phi[kNJets];   //[nTruthJets]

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
TBranch        *b_totalemcalenergy;   //!
TBranch        *b_totalihcalenergy;   //!
TBranch        *b_totalohcalenergy;   //!
TBranch        *b_truthsumet;   //!
TBranch        *b_totalemcal_et;   //!
TBranch        *b_totalihcal_et;   //!
TBranch        *b_totalohcal_et;   //!
TBranch        *b_truth_vz;   //!
TBranch        *b_truth_vx;   //!
TBranch        *b_truth_vy;   //!
TBranch        *b_ncoll;   //!
TBranch        *b_npart;   //!
TBranch        *b_bimp;   //!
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
TBranch        *b_nTruthJets;   //!
TBranch        *b_truth_jet_e;   //!
TBranch        *b_truth_jet_pt;   //!
TBranch        *b_truth_jet_eta;   //!
TBranch        *b_truth_jet_phi;   //!

void treesetting_mc(TTree *tree)
{
   tree->SetBranchAddress("RunNumber", &RunNumber, &b_RunNumber);
   tree->SetBranchAddress("vz", &vz, &b_vz);
   tree->SetBranchAddress("centbin", &centbin, &b_centbin);
   tree->SetBranchAddress("isMinBias", &isMinBias, &b_isMinBias);
   tree->SetBranchAddress("mbd_nhits_south", &mbd_nhits_south, &b_mbd_nhits_south);
   tree->SetBranchAddress("mbd_nhits_north", &mbd_nhits_north, &b_mbd_nhits_north);
   tree->SetBranchAddress("mbd_charge_south", &mbd_charge_south, &b_mbd_charge_south);
   tree->SetBranchAddress("mbd_charge_north", &mbd_charge_north, &b_mbd_charge_north);
   tree->SetBranchAddress("mbd_mean_time", &mbd_mean_time, &b_mbd_mean_time);
   tree->SetBranchAddress("totalemcalenergy", &totalemcalenergy, &b_totalemcalenergy);
   tree->SetBranchAddress("totalihcalenergy", &totalihcalenergy, &b_totalihcalenergy);
   tree->SetBranchAddress("totalohcalenergy", &totalohcalenergy, &b_totalohcalenergy);
   tree->SetBranchAddress("totalemcal_et", &totalemcal_et, &b_totalemcal_et);
   tree->SetBranchAddress("totalihcal_et", &totalihcal_et, &b_totalihcal_et);
   tree->SetBranchAddress("totalohcal_et", &totalohcal_et, &b_totalohcal_et);
   tree->SetBranchAddress("truth_sumet", &truth_sumet, &b_truthsumet);
   tree->SetBranchAddress("truth_vz", &truth_vz, &b_truth_vz);
   tree->SetBranchAddress("truth_vx", &truth_vx, &b_truth_vx);
   tree->SetBranchAddress("truth_vy", &truth_vy, &b_truth_vy);
   tree->SetBranchAddress("ncoll", &ncoll, &b_ncoll);
   tree->SetBranchAddress("npart", &npart, &b_npart);
   tree->SetBranchAddress("bimp", &bimp, &b_bimp);
   tree->SetBranchAddress("nJets", &nJets, &b_nJets);
   tree->SetBranchAddress("jet_e", jet_e, &b_jet_e);
   tree->SetBranchAddress("jet_pt", jet_pt, &b_jet_pt);
   tree->SetBranchAddress("jet_eta", jet_eta, &b_jet_eta);
   tree->SetBranchAddress("jet_phi", jet_phi, &b_jet_phi);
   tree->SetBranchAddress("jet_meantime", jet_meantime, &b_jet_meantime);
   tree->SetBranchAddress("jetfrac_ihcal", jetfrac_ihcal, &b_jetfrac_ihcal);
   tree->SetBranchAddress("jetfrac_ohcal", jetfrac_ohcal, &b_jetfrac_ohcal);
   tree->SetBranchAddress("jetfrac_emcal", jetfrac_emcal, &b_jetfrac_emcal);
   tree->SetBranchAddress("jet_calib_pt", jet_calib_pt, &b_jet_calib_pt);
   tree->SetBranchAddress("nJetsSub", &nJetsSub, &b_nJetsSub);
   tree->SetBranchAddress("jet_sub_e", jet_sub_e, &b_jet_sub_e);
   tree->SetBranchAddress("jet_sub_pt", jet_sub_pt, &b_jet_sub_pt);
   tree->SetBranchAddress("jet_sub_eta", jet_sub_eta, &b_jet_sub_eta);
   tree->SetBranchAddress("jet_sub_phi", jet_sub_phi, &b_jet_sub_phi);
   tree->SetBranchAddress("jet_sub_meantime", jet_sub_meantime, &b_jet_sub_meantime);
   tree->SetBranchAddress("jetfrac_sub_ihcal", jetfrac_sub_ihcal, &b_jetfrac_sub_ihcal);
   tree->SetBranchAddress("jetfrac_sub_ohcal", jetfrac_sub_ohcal, &b_jetfrac_sub_ohcal);
   tree->SetBranchAddress("jetfrac_sub_emcal", jetfrac_sub_emcal, &b_jetfrac_sub_emcal);
   tree->SetBranchAddress("jet_sub_calib_pt", jet_sub_calib_pt, &b_jet_sub_calib_pt);
   tree->SetBranchAddress("jet_sub_UE_emcal", jet_sub_UE_emcal, &b_jet_sub_UE_emcal);
   tree->SetBranchAddress("jet_sub_UE_ihcal", jet_sub_UE_ihcal, &b_jet_sub_UE_ihcal);
   tree->SetBranchAddress("jet_sub_UE_ohcal", jet_sub_UE_ohcal, &b_jet_sub_UE_ohcal);
   tree->SetBranchAddress("nTruthJets", &nTruthJets, &b_nTruthJets);
   tree->SetBranchAddress("truth_jet_e", truth_jet_e, &b_truth_jet_e);
   tree->SetBranchAddress("truth_jet_pt", truth_jet_pt, &b_truth_jet_pt);
   tree->SetBranchAddress("truth_jet_eta", truth_jet_eta, &b_truth_jet_eta);
   tree->SetBranchAddress("truth_jet_phi", truth_jet_phi, &b_truth_jet_phi);
}

#endif 
