#ifndef treesetting_h
#define treesetting_h

#include <TROOT.h>
#include <TChain.h>
#include <TFile.h>
#include <TString.h>

static const int    kNR                 = 6;
static const float  kJetR[kNR]          = { 0.3, 0.4, 0.5, 0.6, 0.7, 0.8 };
static const char  *kJetRSuffix[kNR]    = { "r03","r04","r05","r06","r07","r08" };

static const int kMaxBranch = 10000;
TTree          *fChain;
Int_t           fCurrent;

Int_t     RunNumber;
Float_t   vz;
Int_t     centbin;
Bool_t    isMinBias;
Short_t   mbd_nhits_south;
Short_t   mbd_nhits_north;
Float_t   mbd_charge_south;
Float_t   mbd_charge_north;
Float_t   mbd_mean_time;
Float_t   mbd_time_south;
Float_t   mbd_time_north;
Float_t   totalemcal_et;
Float_t   totalihcal_et;
Float_t   totalohcal_et;
Float_t   totalemcalenergy;
Float_t   totalihcalenergy;
Float_t   totalohcalenergy;
Float_t   zdc_energy_south;
Float_t   zdc_energy_north;
Bool_t    ScaledTriggerBit[64];
Bool_t    LiveTriggerBit[64];

Short_t   nClusters;
Float16_t cluster_eta[kMaxBranch];
Float16_t cluster_phi[kMaxBranch];
Float16_t cluster_e[kMaxBranch];
Float16_t cluster_meantime[kMaxBranch];
Float16_t cluster_drad[kMaxBranch];
Float16_t cluster_e11e33[kMaxBranch];
Float16_t cluster_e32e35[kMaxBranch];
Float16_t cluster_et1[kMaxBranch];
Float16_t cluster_weta_cogx[kMaxBranch];
Float16_t cluster_wphi_cogx[kMaxBranch];
Float16_t cluster_iso03_emcal[kMaxBranch];
Float16_t cluster_iso03_ihcal[kMaxBranch];
Float16_t cluster_iso03_ohcal[kMaxBranch];
Float16_t cluster_iso04_emcal[kMaxBranch];
Float16_t cluster_iso04_ihcal[kMaxBranch];
Float16_t cluster_iso04_ohcal[kMaxBranch];
Float16_t cluster_iso03_sub_emcal[kMaxBranch];
Float16_t cluster_iso03_sub_ihcal[kMaxBranch];
Float16_t cluster_iso03_sub_ohcal[kMaxBranch];
Float16_t cluster_iso04_sub_emcal[kMaxBranch];
Float16_t cluster_iso04_sub_ihcal[kMaxBranch];
Float16_t cluster_iso04_sub_ohcal[kMaxBranch];
Float16_t cluster_bdt[kMaxBranch];

Short_t   nPairs;
Float16_t diphoton_e[kMaxBranch];
Float16_t diphoton_m[kMaxBranch];
Float16_t diphoton_eta[kMaxBranch];
Float16_t diphoton_phi[kMaxBranch];
Short_t   diphoton_idx1[kMaxBranch];
Short_t   diphoton_idx2[kMaxBranch];
Float16_t diphoton_e1[kMaxBranch];
Float16_t diphoton_eta1[kMaxBranch];
Float16_t diphoton_phi1[kMaxBranch];
Float16_t diphoton_e2[kMaxBranch];
Float16_t diphoton_eta2[kMaxBranch];
Float16_t diphoton_phi2[kMaxBranch];

Short_t   nJets[kNR];
Float16_t jet_e        [kNR][kMaxBranch];
Float16_t jet_pt       [kNR][kMaxBranch];
Float16_t jet_eta      [kNR][kMaxBranch];
Float16_t jet_phi      [kNR][kMaxBranch];
Float16_t jet_meantime [kNR][kMaxBranch];
Float16_t jet_calib_pt [kNR][kMaxBranch];
Float16_t jetfrac_emcal[kNR][kMaxBranch];
Float16_t jetfrac_ihcal[kNR][kMaxBranch];
Float16_t jetfrac_ohcal[kNR][kMaxBranch];
Bool_t    isdijet[kNR];

Short_t   nJetsSub[kNR];
Float16_t jet_sub_e        [kNR][kMaxBranch];
Float16_t jet_sub_pt       [kNR][kMaxBranch];
Float16_t jet_sub_eta      [kNR][kMaxBranch];
Float16_t jet_sub_phi      [kNR][kMaxBranch];
Float16_t jet_sub_meantime [kNR][kMaxBranch];
Float16_t jet_sub_calib_pt [kNR][kMaxBranch];
Float16_t jetfrac_sub_emcal[kNR][kMaxBranch];
Float16_t jetfrac_sub_ihcal[kNR][kMaxBranch];
Float16_t jetfrac_sub_ohcal[kNR][kMaxBranch];
Float16_t jet_sub_UE_emcal [kNR][kMaxBranch];
Float16_t jet_sub_UE_ihcal [kNR][kMaxBranch];
Float16_t jet_sub_UE_ohcal [kNR][kMaxBranch];

TBranch *b_RunNumber, *b_vz, *b_centbin, *b_isMinBias;
TBranch *b_mbd_nhits_south, *b_mbd_nhits_north;
TBranch *b_mbd_charge_south, *b_mbd_charge_north;
TBranch *b_mbd_mean_time, *b_mbd_time_south, *b_mbd_time_north;
TBranch *b_totalemcal_et, *b_totalihcal_et, *b_totalohcal_et;
TBranch *b_totalemcalenergy, *b_totalihcalenergy, *b_totalohcalenergy;
TBranch *b_zdc_energy_south, *b_zdc_energy_north;
TBranch *b_ScaledTriggerBit, *b_LiveTriggerBit;

TBranch *b_nClusters;
TBranch *b_cluster_eta, *b_cluster_phi, *b_cluster_e, *b_cluster_meantime, *b_cluster_drad;
TBranch *b_cluster_e11e33, *b_cluster_e32e35, *b_cluster_et1;
TBranch *b_cluster_weta_cogx, *b_cluster_wphi_cogx;
TBranch *b_cluster_iso03_emcal, *b_cluster_iso03_ihcal, *b_cluster_iso03_ohcal;
TBranch *b_cluster_iso04_emcal, *b_cluster_iso04_ihcal, *b_cluster_iso04_ohcal;
TBranch *b_cluster_iso03_sub_emcal, *b_cluster_iso03_sub_ihcal, *b_cluster_iso03_sub_ohcal;
TBranch *b_cluster_iso04_sub_emcal, *b_cluster_iso04_sub_ihcal, *b_cluster_iso04_sub_ohcal;
TBranch *b_cluster_bdt;

TBranch *b_nPairs;
TBranch *b_diphoton_e, *b_diphoton_m, *b_diphoton_eta, *b_diphoton_phi;
TBranch *b_diphoton_idx1, *b_diphoton_idx2;
TBranch *b_diphoton_e1, *b_diphoton_eta1, *b_diphoton_phi1;
TBranch *b_diphoton_e2, *b_diphoton_eta2, *b_diphoton_phi2;

TBranch *b_nJets[kNR];
TBranch *b_jet_e[kNR], *b_jet_pt[kNR], *b_jet_eta[kNR], *b_jet_phi[kNR];
TBranch *b_jet_meantime[kNR], *b_jet_calib_pt[kNR];
TBranch *b_jetfrac_emcal[kNR], *b_jetfrac_ihcal[kNR], *b_jetfrac_ohcal[kNR];
TBranch *b_isdijet[kNR];

TBranch *b_nJetsSub[kNR];
TBranch *b_jet_sub_e[kNR], *b_jet_sub_pt[kNR], *b_jet_sub_eta[kNR], *b_jet_sub_phi[kNR];
TBranch *b_jet_sub_meantime[kNR], *b_jet_sub_calib_pt[kNR];
TBranch *b_jetfrac_sub_emcal[kNR], *b_jetfrac_sub_ihcal[kNR], *b_jetfrac_sub_ohcal[kNR];
TBranch *b_jet_sub_UE_emcal[kNR], *b_jet_sub_UE_ihcal[kNR], *b_jet_sub_UE_ohcal[kNR];

inline void treesetting(TTree *fChain, bool /*isMC*/)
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
    fChain->SetBranchAddress("mbd_time_south", &mbd_time_south, &b_mbd_time_south);
    fChain->SetBranchAddress("mbd_time_north", &mbd_time_north, &b_mbd_time_north);
    fChain->SetBranchAddress("totalemcal_et", &totalemcal_et, &b_totalemcal_et);
    fChain->SetBranchAddress("totalihcal_et", &totalihcal_et, &b_totalihcal_et);
    fChain->SetBranchAddress("totalohcal_et", &totalohcal_et, &b_totalohcal_et);
    fChain->SetBranchAddress("totalemcalenergy", &totalemcalenergy, &b_totalemcalenergy);
    fChain->SetBranchAddress("totalihcalenergy", &totalihcalenergy, &b_totalihcalenergy);
    fChain->SetBranchAddress("totalohcalenergy", &totalohcalenergy, &b_totalohcalenergy);
    fChain->SetBranchAddress("zdc_energy_south", &zdc_energy_south, &b_zdc_energy_south);
    fChain->SetBranchAddress("zdc_energy_north", &zdc_energy_north, &b_zdc_energy_north);
    fChain->SetBranchAddress("ScaledTriggerBit", ScaledTriggerBit, &b_ScaledTriggerBit);
    fChain->SetBranchAddress("LiveTriggerBit", LiveTriggerBit, &b_LiveTriggerBit);

    fChain->SetBranchAddress("nClusters", &nClusters, &b_nClusters);
    fChain->SetBranchAddress("cluster_eta", cluster_eta, &b_cluster_eta);
    fChain->SetBranchAddress("cluster_phi", cluster_phi, &b_cluster_phi);
    fChain->SetBranchAddress("cluster_e", cluster_e, &b_cluster_e);
    fChain->SetBranchAddress("cluster_meantime", cluster_meantime, &b_cluster_meantime);
    fChain->SetBranchAddress("cluster_drad", cluster_drad, &b_cluster_drad);
    fChain->SetBranchAddress("cluster_e11e33", cluster_e11e33, &b_cluster_e11e33);
    fChain->SetBranchAddress("cluster_e32e35", cluster_e32e35, &b_cluster_e32e35);
    fChain->SetBranchAddress("cluster_et1", cluster_et1, &b_cluster_et1);
    fChain->SetBranchAddress("cluster_weta_cogx", cluster_weta_cogx, &b_cluster_weta_cogx);
    fChain->SetBranchAddress("cluster_wphi_cogx", cluster_wphi_cogx, &b_cluster_wphi_cogx);
    fChain->SetBranchAddress("cluster_iso03_emcal", cluster_iso03_emcal, &b_cluster_iso03_emcal);
    fChain->SetBranchAddress("cluster_iso03_ihcal", cluster_iso03_ihcal, &b_cluster_iso03_ihcal);
    fChain->SetBranchAddress("cluster_iso03_ohcal", cluster_iso03_ohcal, &b_cluster_iso03_ohcal);
    fChain->SetBranchAddress("cluster_iso04_emcal", cluster_iso04_emcal, &b_cluster_iso04_emcal);
    fChain->SetBranchAddress("cluster_iso04_ihcal", cluster_iso04_ihcal, &b_cluster_iso04_ihcal);
    fChain->SetBranchAddress("cluster_iso04_ohcal", cluster_iso04_ohcal, &b_cluster_iso04_ohcal);
    fChain->SetBranchAddress("cluster_iso03_sub_emcal", cluster_iso03_sub_emcal, &b_cluster_iso03_sub_emcal);
    fChain->SetBranchAddress("cluster_iso03_sub_ihcal", cluster_iso03_sub_ihcal, &b_cluster_iso03_sub_ihcal);
    fChain->SetBranchAddress("cluster_iso03_sub_ohcal", cluster_iso03_sub_ohcal, &b_cluster_iso03_sub_ohcal);
    fChain->SetBranchAddress("cluster_iso04_sub_emcal", cluster_iso04_sub_emcal, &b_cluster_iso04_sub_emcal);
    fChain->SetBranchAddress("cluster_iso04_sub_ihcal", cluster_iso04_sub_ihcal, &b_cluster_iso04_sub_ihcal);
    fChain->SetBranchAddress("cluster_iso04_sub_ohcal", cluster_iso04_sub_ohcal, &b_cluster_iso04_sub_ohcal);
    fChain->SetBranchAddress("cluster_bdt", cluster_bdt, &b_cluster_bdt);

    fChain->SetBranchAddress("nPairs", &nPairs, &b_nPairs);
    fChain->SetBranchAddress("diphoton_e", diphoton_e, &b_diphoton_e);
    fChain->SetBranchAddress("diphoton_m", diphoton_m, &b_diphoton_m);
    fChain->SetBranchAddress("diphoton_eta", diphoton_eta, &b_diphoton_eta);
    fChain->SetBranchAddress("diphoton_phi", diphoton_phi, &b_diphoton_phi);
    fChain->SetBranchAddress("diphoton_idx1", diphoton_idx1, &b_diphoton_idx1);
    fChain->SetBranchAddress("diphoton_idx2", diphoton_idx2, &b_diphoton_idx2);
    fChain->SetBranchAddress("diphoton_e1", diphoton_e1, &b_diphoton_e1);
    fChain->SetBranchAddress("diphoton_eta1", diphoton_eta1, &b_diphoton_eta1);
    fChain->SetBranchAddress("diphoton_phi1", diphoton_phi1, &b_diphoton_phi1);
    fChain->SetBranchAddress("diphoton_e2", diphoton_e2, &b_diphoton_e2);
    fChain->SetBranchAddress("diphoton_eta2", diphoton_eta2, &b_diphoton_eta2);
    fChain->SetBranchAddress("diphoton_phi2", diphoton_phi2, &b_diphoton_phi2);

    for(int r=0; r<kNR; ++r){
        const char *s = kJetRSuffix[r];
        fChain->SetBranchAddress(Form("nJets_%s",s),          &nJets[r],          &b_nJets[r]);
        fChain->SetBranchAddress(Form("jet_%s_e",s),          jet_e[r],           &b_jet_e[r]);
        fChain->SetBranchAddress(Form("jet_%s_pt",s),         jet_pt[r],          &b_jet_pt[r]);
        fChain->SetBranchAddress(Form("jet_%s_eta",s),        jet_eta[r],         &b_jet_eta[r]);
        fChain->SetBranchAddress(Form("jet_%s_phi",s),        jet_phi[r],         &b_jet_phi[r]);
        fChain->SetBranchAddress(Form("jet_%s_meantime",s),   jet_meantime[r],    &b_jet_meantime[r]);
        fChain->SetBranchAddress(Form("jet_%s_calib_pt",s),   jet_calib_pt[r],    &b_jet_calib_pt[r]);
        fChain->SetBranchAddress(Form("jetfrac_%s_emcal",s),  jetfrac_emcal[r],   &b_jetfrac_emcal[r]);
        fChain->SetBranchAddress(Form("jetfrac_%s_ihcal",s),  jetfrac_ihcal[r],   &b_jetfrac_ihcal[r]);
        fChain->SetBranchAddress(Form("jetfrac_%s_ohcal",s),  jetfrac_ohcal[r],   &b_jetfrac_ohcal[r]);
        fChain->SetBranchAddress(Form("isdijet_%s",s),        &isdijet[r],        &b_isdijet[r]);

        fChain->SetBranchAddress(Form("nJetsSub_%s",s),           &nJetsSub[r],           &b_nJetsSub[r]);
        fChain->SetBranchAddress(Form("jet_sub_%s_e",s),          jet_sub_e[r],           &b_jet_sub_e[r]);
        fChain->SetBranchAddress(Form("jet_sub_%s_pt",s),         jet_sub_pt[r],          &b_jet_sub_pt[r]);
        fChain->SetBranchAddress(Form("jet_sub_%s_eta",s),        jet_sub_eta[r],         &b_jet_sub_eta[r]);
        fChain->SetBranchAddress(Form("jet_sub_%s_phi",s),        jet_sub_phi[r],         &b_jet_sub_phi[r]);
        fChain->SetBranchAddress(Form("jet_sub_%s_meantime",s),   jet_sub_meantime[r],    &b_jet_sub_meantime[r]);
        fChain->SetBranchAddress(Form("jet_sub_%s_calib_pt",s),   jet_sub_calib_pt[r],    &b_jet_sub_calib_pt[r]);
        fChain->SetBranchAddress(Form("jetfrac_sub_%s_emcal",s),  jetfrac_sub_emcal[r],   &b_jetfrac_sub_emcal[r]);
        fChain->SetBranchAddress(Form("jetfrac_sub_%s_ihcal",s),  jetfrac_sub_ihcal[r],   &b_jetfrac_sub_ihcal[r]);
        fChain->SetBranchAddress(Form("jetfrac_sub_%s_ohcal",s),  jetfrac_sub_ohcal[r],   &b_jetfrac_sub_ohcal[r]);
        fChain->SetBranchAddress(Form("jet_sub_%s_UE_emcal",s),   jet_sub_UE_emcal[r],    &b_jet_sub_UE_emcal[r]);
        fChain->SetBranchAddress(Form("jet_sub_%s_UE_ihcal",s),   jet_sub_UE_ihcal[r],    &b_jet_sub_UE_ihcal[r]);
        fChain->SetBranchAddress(Form("jet_sub_%s_UE_ohcal",s),   jet_sub_UE_ohcal[r],    &b_jet_sub_UE_ohcal[r]);
    }
}

#endif
