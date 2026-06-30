#ifndef mbtreesetup_h
#define mbtreesetup_h

#include <TBranch.h>
#include <TChain.h>
#include <TFile.h>
#include <TROOT.h>
#include <TTree.h>

static const int kMaxMBTriggerBits = 64;
static const int kMaxMBJets = 16;
static const int kMaxMBSubJets = 4;
static const int kMaxMBTruthJets = 1;

TTree          *mb_fChain;   //! pointer to the analyzed TTree or TChain
Int_t           mb_fCurrent; //! current Tree number in a TChain

// Declaration of leaf types
Int_t           RunNumber;
Float_t         vz;
Int_t           centbin;
Bool_t          isMinBias;
Short_t         mbd_nhits_south;
Short_t         mbd_nhits_north;
Float_t         mbd_charge_south;
Float_t         mbd_charge_north;
Float_t         mbd_time_south;
Float_t         mbd_time_north;
Float_t         mbd_mean_time;
Float_t         totalemcalenergy;
Float_t         totalihcalenergy;
Float_t         totalohcalenergy;
Float_t         totalemcal_et;
Float_t         totalihcal_et;
Float_t         totalohcal_et;
Float_t         zdc_energy_south;
Float_t         zdc_energy_north;
Bool_t          ScaledTriggerBit[kMaxMBTriggerBits];
Bool_t          LiveTriggerBit[kMaxMBTriggerBits];
Float_t         truth_vz;
Float_t         truth_vx;
Float_t         truth_vy;
Float_t         truth_sumet;
Int_t           ncoll;
Int_t           npart;
Float_t         bimp;
Short_t         nJets;
Float16_t       jet_e[kMaxMBJets];   //[nJets]
Float16_t       jet_pt[kMaxMBJets];   //[nJets]
Float16_t       jet_eta[kMaxMBJets];   //[nJets]
Float16_t       jet_phi[kMaxMBJets];   //[nJets]
Float16_t       jet_meantime[kMaxMBJets];   //[nJets]
Float16_t       jetfrac_ihcal[kMaxMBJets];   //[nJets]
Float16_t       jetfrac_ohcal[kMaxMBJets];   //[nJets]
Float16_t       jetfrac_emcal[kMaxMBJets];   //[nJets]
Float16_t       jet_calib_pt[kMaxMBJets];   //[nJets]
Short_t         nJetsSub;
Float16_t       jet_sub_e[kMaxMBSubJets];   //[nJetsSub]
Float16_t       jet_sub_pt[kMaxMBSubJets];   //[nJetsSub]
Float16_t       jet_sub_eta[kMaxMBSubJets];   //[nJetsSub]
Float16_t       jet_sub_phi[kMaxMBSubJets];   //[nJetsSub]
Float16_t       jet_sub_meantime[kMaxMBSubJets];   //[nJetsSub]
Float16_t       jetfrac_sub_ihcal[kMaxMBSubJets];   //[nJetsSub]
Float16_t       jetfrac_sub_ohcal[kMaxMBSubJets];   //[nJetsSub]
Float16_t       jetfrac_sub_emcal[kMaxMBSubJets];   //[nJetsSub]
Float16_t       jet_sub_calib_pt[kMaxMBSubJets];   //[nJetsSub]
Short_t         nTruthJets;
Float16_t       truth_jet_e[kMaxMBTruthJets];   //[nTruthJets]
Float16_t       truth_jet_pt[kMaxMBTruthJets];   //[nTruthJets]
Float16_t       truth_jet_eta[kMaxMBTruthJets];   //[nTruthJets]
Float16_t       truth_jet_phi[kMaxMBTruthJets];   //[nTruthJets]

// List of branches
TBranch        *b_RunNumber;   //!
TBranch        *b_vz;   //!
TBranch        *b_centbin;   //!
TBranch        *b_isMinBias;   //!
TBranch        *b_mbd_nhits_south;   //!
TBranch        *b_mbd_nhits_north;   //!
TBranch        *b_mbd_charge_south;   //!
TBranch        *b_mbd_charge_north;   //!
TBranch        *b_mbd_time_south;   //!
TBranch        *b_mbd_time_north;   //!
TBranch        *b_mbd_mean_time;   //!
TBranch        *b_totalemcalenergy;   //!
TBranch        *b_totalihcalenergy;   //!
TBranch        *b_totalohcalenergy;   //!
TBranch        *b_totalemcal_et;   //!
TBranch        *b_totalihcal_et;   //!
TBranch        *b_totalohcal_et;   //!
TBranch        *b_zdc_energy_south;   //!
TBranch        *b_zdc_energy_north;   //!
TBranch        *b_ScaledTriggerBit;   //!
TBranch        *b_LiveTriggerBit;   //!
TBranch        *b_truth_vz;   //!
TBranch        *b_truth_vx;   //!
TBranch        *b_truth_vy;   //!
TBranch        *b_truth_sumet;   //!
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
TBranch        *b_nTruthJets;   //!
TBranch        *b_truth_jet_e;   //!
TBranch        *b_truth_jet_pt;   //!
TBranch        *b_truth_jet_eta;   //!
TBranch        *b_truth_jet_phi;   //!

void mbtreesetup(TTree *tree)
{
   if (!tree) return;

   mb_fChain = tree;
   mb_fCurrent = -1;

   auto set_if_present = [tree](const char *name, void *address, TBranch **branch) {
      if (tree->GetBranch(name)) {
         tree->SetBranchAddress(name, address, branch);
      } else if (branch) {
         *branch = nullptr;
      }
   };

   set_if_present("RunNumber", &RunNumber, &b_RunNumber);
   set_if_present("vz", &vz, &b_vz);
   set_if_present("centbin", &centbin, &b_centbin);
   set_if_present("isMinBias", &isMinBias, &b_isMinBias);
   set_if_present("mbd_nhits_south", &mbd_nhits_south, &b_mbd_nhits_south);
   set_if_present("mbd_nhits_north", &mbd_nhits_north, &b_mbd_nhits_north);
   set_if_present("mbd_charge_south", &mbd_charge_south, &b_mbd_charge_south);
   set_if_present("mbd_charge_north", &mbd_charge_north, &b_mbd_charge_north);
   set_if_present("mbd_time_south", &mbd_time_south, &b_mbd_time_south);
   set_if_present("mbd_time_north", &mbd_time_north, &b_mbd_time_north);
   set_if_present("mbd_mean_time", &mbd_mean_time, &b_mbd_mean_time);
   set_if_present("totalemcalenergy", &totalemcalenergy, &b_totalemcalenergy);
   set_if_present("totalihcalenergy", &totalihcalenergy, &b_totalihcalenergy);
   set_if_present("totalohcalenergy", &totalohcalenergy, &b_totalohcalenergy);
   set_if_present("totalemcal_et", &totalemcal_et, &b_totalemcal_et);
   set_if_present("totalihcal_et", &totalihcal_et, &b_totalihcal_et);
   set_if_present("totalohcal_et", &totalohcal_et, &b_totalohcal_et);
   set_if_present("zdc_energy_south", &zdc_energy_south, &b_zdc_energy_south);
   set_if_present("zdc_energy_north", &zdc_energy_north, &b_zdc_energy_north);
   set_if_present("ScaledTriggerBit", ScaledTriggerBit, &b_ScaledTriggerBit);
   set_if_present("LiveTriggerBit", LiveTriggerBit, &b_LiveTriggerBit);

   // The remaining branches are present only in the MC towerntup.
   set_if_present("truth_vz", &truth_vz, &b_truth_vz);
   set_if_present("truth_vx", &truth_vx, &b_truth_vx);
   set_if_present("truth_vy", &truth_vy, &b_truth_vy);
   set_if_present("truth_sumet", &truth_sumet, &b_truth_sumet);
   set_if_present("ncoll", &ncoll, &b_ncoll);
   set_if_present("npart", &npart, &b_npart);
   set_if_present("bimp", &bimp, &b_bimp);
   set_if_present("nJets", &nJets, &b_nJets);
   set_if_present("jet_e", jet_e, &b_jet_e);
   set_if_present("jet_pt", jet_pt, &b_jet_pt);
   set_if_present("jet_eta", jet_eta, &b_jet_eta);
   set_if_present("jet_phi", jet_phi, &b_jet_phi);
   set_if_present("jet_meantime", jet_meantime, &b_jet_meantime);
   set_if_present("jetfrac_ihcal", jetfrac_ihcal, &b_jetfrac_ihcal);
   set_if_present("jetfrac_ohcal", jetfrac_ohcal, &b_jetfrac_ohcal);
   set_if_present("jetfrac_emcal", jetfrac_emcal, &b_jetfrac_emcal);
   set_if_present("jet_calib_pt", jet_calib_pt, &b_jet_calib_pt);
   set_if_present("nJetsSub", &nJetsSub, &b_nJetsSub);
   set_if_present("jet_sub_e", jet_sub_e, &b_jet_sub_e);
   set_if_present("jet_sub_pt", jet_sub_pt, &b_jet_sub_pt);
   set_if_present("jet_sub_eta", jet_sub_eta, &b_jet_sub_eta);
   set_if_present("jet_sub_phi", jet_sub_phi, &b_jet_sub_phi);
   set_if_present("jet_sub_meantime", jet_sub_meantime, &b_jet_sub_meantime);
   set_if_present("jetfrac_sub_ihcal", jetfrac_sub_ihcal, &b_jetfrac_sub_ihcal);
   set_if_present("jetfrac_sub_ohcal", jetfrac_sub_ohcal, &b_jetfrac_sub_ohcal);
   set_if_present("jetfrac_sub_emcal", jetfrac_sub_emcal, &b_jetfrac_sub_emcal);
   set_if_present("jet_sub_calib_pt", jet_sub_calib_pt, &b_jet_sub_calib_pt);
   set_if_present("nTruthJets", &nTruthJets, &b_nTruthJets);
   set_if_present("truth_jet_e", truth_jet_e, &b_truth_jet_e);
   set_if_present("truth_jet_pt", truth_jet_pt, &b_truth_jet_pt);
   set_if_present("truth_jet_eta", truth_jet_eta, &b_truth_jet_eta);
   set_if_present("truth_jet_phi", truth_jet_phi, &b_truth_jet_phi);
}

#endif
