#ifndef PPANALYSIS_TREESETTING_H
#define PPANALYSIS_TREESETTING_H

#include <TBranch.h>
#include <TTree.h>

static const int kMaxBranch = 10000;

Int_t RunNumber;
Float_t vz;
Int_t centbin;
Short_t mbd_nhits_south;
Short_t mbd_nhits_north;
Float_t mbd_charge_south;
Float_t mbd_charge_north;
Float_t mbd_mean_time;
Float_t totalemcal_et;
Float_t totalihcal_et;
Float_t totalohcal_et;
Bool_t ScaledTriggerBit[64];
Short_t nJets;
Float16_t jet_e[kMaxBranch];
Float16_t jet_pt[kMaxBranch];
Float16_t jet_eta[kMaxBranch];
Float16_t jet_phi[kMaxBranch];
Float16_t jet_meantime[kMaxBranch];
Float16_t jet_calib_pt[kMaxBranch];
Short_t nJetsSub;
Float16_t jet_sub_e[kMaxBranch];
Float16_t jet_sub_pt[kMaxBranch];
Float16_t jet_sub_eta[kMaxBranch];
Float16_t jet_sub_phi[kMaxBranch];
Float16_t jet_sub_meantime[kMaxBranch];
Float16_t jetfrac_sub_ihcal[kMaxBranch];
Float16_t jetfrac_sub_ohcal[kMaxBranch];
Float16_t jetfrac_sub_emcal[kMaxBranch];
Float16_t jet_sub_calib_pt[kMaxBranch];
Float16_t jet_sub_UE_emcal[kMaxBranch];
Float16_t jet_sub_UE_ihcal[kMaxBranch];
Float16_t jet_sub_UE_ohcal[kMaxBranch];

TBranch *b_RunNumber;
TBranch *b_vz;
TBranch *b_centbin;
TBranch *b_mbd_nhits_south;
TBranch *b_mbd_nhits_north;
TBranch *b_mbd_charge_south;
TBranch *b_mbd_charge_north;
TBranch *b_mbd_mean_time;
TBranch *b_totalemcal_et;
TBranch *b_totalihcal_et;
TBranch *b_totalohcal_et;
TBranch *b_ScaledTriggerBit;
TBranch *b_nJets;
TBranch *b_jet_e;
TBranch *b_jet_pt;
TBranch *b_jet_eta;
TBranch *b_jet_phi;
TBranch *b_jet_meantime;
TBranch *b_jet_calib_pt;
TBranch *b_nJetsSub;
TBranch *b_jet_sub_e;
TBranch *b_jet_sub_pt;
TBranch *b_jet_sub_eta;
TBranch *b_jet_sub_phi;
TBranch *b_jet_sub_meantime;
TBranch *b_jetfrac_sub_ihcal;
TBranch *b_jetfrac_sub_ohcal;
TBranch *b_jetfrac_sub_emcal;
TBranch *b_jet_sub_calib_pt;
TBranch *b_jet_sub_UE_emcal;
TBranch *b_jet_sub_UE_ihcal;
TBranch *b_jet_sub_UE_ohcal;

#endif
