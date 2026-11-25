#ifndef jettreesetup_h
#define jettreesetup_h

#include <TROOT.h>
#include <TChain.h>
#include <TFile.h>
#include <TString.h>

static const int    kNR              = 6;
static const float  kJetR[kNR]       = { 0.3, 0.4, 0.5, 0.6, 0.7, 0.8 };
static const char  *kJetRSuffix[kNR] = { "r03","r04","r05","r06","r07","r08" };

static const int kMaxJetTreeBranch = 10000;

TTree *fChain;
Int_t  fCurrent;

Float16_t vz;
Int_t     centbin;
Float16_t mbd_charge_sum;
Float16_t mbd_mean_time;
Short_t   mbd_nhits_south;
Short_t   mbd_nhits_north;
Float_t   totalemcal_et;
Float_t   totalcalo_et;
Bool_t    isdijet[kNR];

Int_t     runnumber;
Float16_t leading_subjet_e         [kNR];
Float16_t leading_subjet_pt        [kNR];
Float16_t leading_subjet_eta       [kNR];
Float16_t leading_subjet_phi       [kNR];
Float16_t leading_subjet_time      [kNR];
Float16_t leading_subjet_mbd_time  [kNR];
Float16_t leading_subjet_pt_calib  [kNR];
Float16_t subleading_subjet_pt       [kNR];
Float16_t subleading_subjet_eta      [kNR];
Float16_t subleading_subjet_phi      [kNR];
Float16_t subleading_subjet_time     [kNR];
Float16_t subleading_subjet_mbd_time [kNR];
Float16_t subleading_subjet_pt_calib [kNR];
Float16_t dijet_dphi_sub [kNR];
Float16_t dijet_xj_sub   [kNR];

Short_t   nJetsSub          [kNR];
Float16_t jet_sub_e         [kNR][kMaxJetTreeBranch];
Float16_t jet_sub_pt        [kNR][kMaxJetTreeBranch];
Float16_t jet_sub_eta       [kNR][kMaxJetTreeBranch];
Float16_t jet_sub_phi       [kNR][kMaxJetTreeBranch];
Float16_t jet_sub_time      [kNR][kMaxJetTreeBranch];
Float16_t jet_sub_mbd_time  [kNR][kMaxJetTreeBranch];
Float16_t jet_sub_calib_pt  [kNR][kMaxJetTreeBranch];
Float16_t jet_sub_emcalfrac [kNR][kMaxJetTreeBranch];
Float16_t jet_sub_ihcalfrac [kNR][kMaxJetTreeBranch];
Float16_t jet_sub_ohcalfrac [kNR][kMaxJetTreeBranch];
Float16_t jet_sub_UE_emcal  [kNR][kMaxJetTreeBranch];
Float16_t jet_sub_UE_ihcal  [kNR][kMaxJetTreeBranch];
Float16_t jet_sub_UE_ohcal  [kNR][kMaxJetTreeBranch];

Float_t   truthvz;
Float_t   totaltruth_et;
Float_t   npart;
Float_t   ncoll;
Double_t  weight;
Short_t   mc_sample;
Bool_t    truth_inwindow[kNR];

Int_t   nJetsReco        [kNR];
Float_t jet_reco_e       [kNR][kMaxJetTreeBranch];
Float_t jet_reco_pt      [kNR][kMaxJetTreeBranch];
Float_t jet_reco_pt_calib[kNR][kMaxJetTreeBranch];
Float_t jet_reco_eta     [kNR][kMaxJetTreeBranch];
Float_t jet_reco_phi     [kNR][kMaxJetTreeBranch];
Float_t jetfrac_ihcal    [kNR][kMaxJetTreeBranch];
Float_t jetfrac_emcal    [kNR][kMaxJetTreeBranch];
Float_t jetfrac_ohcal    [kNR][kMaxJetTreeBranch];
Float_t jet_UE_emcal     [kNR][kMaxJetTreeBranch];
Float_t jet_UE_ihcal     [kNR][kMaxJetTreeBranch];
Float_t jet_UE_ohcal     [kNR][kMaxJetTreeBranch];

Int_t   nJetsTruth   [kNR];
Float_t jet_truth_pt [kNR][kMaxJetTreeBranch];
Float_t jet_truth_eta[kNR][kMaxJetTreeBranch];
Float_t jet_truth_phi[kNR][kMaxJetTreeBranch];

// Common TBranch
TBranch *b_vz, *b_centbin, *b_mbd_charge_sum, *b_mbd_mean_time;
TBranch *b_mbd_nhits_south, *b_mbd_nhits_north;
TBranch *b_totalemcal_et, *b_totalcalo_et;
TBranch *b_isdijet;

// Data-only TBranch
TBranch *b_runnumber;
TBranch *b_leading_subjet_e, *b_leading_subjet_pt, *b_leading_subjet_eta;
TBranch *b_leading_subjet_phi, *b_leading_subjet_time, *b_leading_subjet_mbd_time;
TBranch *b_leading_subjet_pt_calib;
TBranch *b_subleading_subjet_pt, *b_subleading_subjet_eta, *b_subleading_subjet_phi;
TBranch *b_subleading_subjet_time, *b_subleading_subjet_mbd_time;
TBranch *b_subleading_subjet_pt_calib;
TBranch *b_dijet_dphi_sub, *b_dijet_xj_sub;
TBranch *b_nJetsSub[kNR];
TBranch *b_jet_sub_e[kNR], *b_jet_sub_pt[kNR], *b_jet_sub_eta[kNR], *b_jet_sub_phi[kNR];
TBranch *b_jet_sub_time[kNR], *b_jet_sub_mbd_time[kNR], *b_jet_sub_calib_pt[kNR];
TBranch *b_jet_sub_emcalfrac[kNR], *b_jet_sub_ihcalfrac[kNR], *b_jet_sub_ohcalfrac[kNR];
TBranch *b_jet_sub_UE_emcal[kNR], *b_jet_sub_UE_ihcal[kNR], *b_jet_sub_UE_ohcal[kNR];

// MC-only TBranch
TBranch *b_truthvz, *b_totaltruth_et, *b_npart, *b_ncoll, *b_weight, *b_sample;
TBranch *b_truth_inwindow;
TBranch *b_nJetsReco[kNR];
TBranch *b_jet_reco_e[kNR], *b_jet_reco_pt[kNR], *b_jet_reco_pt_calib[kNR];
TBranch *b_jet_reco_eta[kNR], *b_jet_reco_phi[kNR];
TBranch *b_jetfrac_ihcal[kNR], *b_jetfrac_emcal[kNR], *b_jetfrac_ohcal[kNR];
TBranch *b_jet_UE_emcal[kNR], *b_jet_UE_ihcal[kNR], *b_jet_UE_ohcal[kNR];
TBranch *b_nJetsTruth[kNR];
TBranch *b_jet_truth_pt[kNR], *b_jet_truth_eta[kNR], *b_jet_truth_phi[kNR];


void jettreesetup(TTree *fChain, bool isMC)
{
    // Common event-level
    fChain->SetBranchAddress("vz",             &vz,             &b_vz);
    fChain->SetBranchAddress("centbin",        &centbin,        &b_centbin);
    fChain->SetBranchAddress("mbd_charge_sum", &mbd_charge_sum, &b_mbd_charge_sum);
    fChain->SetBranchAddress("mbd_mean_time",  &mbd_mean_time,  &b_mbd_mean_time);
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
    fChain->SetBranchAddress("totalemcal_et", &totalemcal_et, &b_totalemcal_et);
    fChain->SetBranchAddress("totalcalo_et",  &totalcalo_et,  &b_totalcalo_et);
    fChain->SetBranchAddress("isdijet",       isdijet,        &b_isdijet);

    if (isMC) {
        fChain->SetBranchAddress("truthvz",       &truthvz,       &b_truthvz);
        fChain->SetBranchAddress("totaltruth_et", &totaltruth_et, &b_totaltruth_et);
        if (fChain->GetBranch("npart")) fChain->SetBranchAddress("npart", &npart, &b_npart);
        if (fChain->GetBranch("ncoll")) fChain->SetBranchAddress("ncoll", &ncoll, &b_ncoll);
        fChain->SetBranchAddress("weight", &weight, &b_weight);
        if (fChain->GetBranch("sample")) fChain->SetBranchAddress("sample", &mc_sample, &b_sample);
        if (fChain->GetBranch("truth_inwindow"))
            fChain->SetBranchAddress("truth_inwindow", truth_inwindow, &b_truth_inwindow);

        for (int r = 0; r < kNR; ++r) {
            const char *s = kJetRSuffix[r];
            fChain->SetBranchAddress(Form("nJetsReco_%s",s),        &nJetsReco[r],        &b_nJetsReco[r]);
            fChain->SetBranchAddress(Form("jet_reco_%s_e",s),        jet_reco_e[r],        &b_jet_reco_e[r]);
            fChain->SetBranchAddress(Form("jet_reco_%s_pt",s),       jet_reco_pt[r],       &b_jet_reco_pt[r]);
            fChain->SetBranchAddress(Form("jet_reco_%s_pt_calib",s), jet_reco_pt_calib[r], &b_jet_reco_pt_calib[r]);
            fChain->SetBranchAddress(Form("jet_reco_%s_eta",s),      jet_reco_eta[r],      &b_jet_reco_eta[r]);
            fChain->SetBranchAddress(Form("jet_reco_%s_phi",s),      jet_reco_phi[r],      &b_jet_reco_phi[r]);
            fChain->SetBranchAddress(Form("jetfrac_%s_ihcal",s),     jetfrac_ihcal[r],     &b_jetfrac_ihcal[r]);
            fChain->SetBranchAddress(Form("jetfrac_%s_emcal",s),     jetfrac_emcal[r],     &b_jetfrac_emcal[r]);
            fChain->SetBranchAddress(Form("jetfrac_%s_ohcal",s),     jetfrac_ohcal[r],     &b_jetfrac_ohcal[r]);
            if (fChain->GetBranch(Form("jet_%s_UE_emcal",s)))
                fChain->SetBranchAddress(Form("jet_%s_UE_emcal",s), jet_UE_emcal[r], &b_jet_UE_emcal[r]);
            if (fChain->GetBranch(Form("jet_%s_UE_ihcal",s)))
                fChain->SetBranchAddress(Form("jet_%s_UE_ihcal",s), jet_UE_ihcal[r], &b_jet_UE_ihcal[r]);
            if (fChain->GetBranch(Form("jet_%s_UE_ohcal",s)))
                fChain->SetBranchAddress(Form("jet_%s_UE_ohcal",s), jet_UE_ohcal[r], &b_jet_UE_ohcal[r]);
            fChain->SetBranchAddress(Form("nJetsTruth_%s",s),   &nJetsTruth[r],   &b_nJetsTruth[r]);
            fChain->SetBranchAddress(Form("jet_truth_%s_pt",s),  jet_truth_pt[r],  &b_jet_truth_pt[r]);
            fChain->SetBranchAddress(Form("jet_truth_%s_eta",s), jet_truth_eta[r], &b_jet_truth_eta[r]);
            fChain->SetBranchAddress(Form("jet_truth_%s_phi",s), jet_truth_phi[r], &b_jet_truth_phi[r]);
        }
    } else {
        fChain->SetBranchAddress("runnumber",                  &runnumber,                  &b_runnumber);
        fChain->SetBranchAddress("leading_subjet_e",            leading_subjet_e,            &b_leading_subjet_e);
        fChain->SetBranchAddress("leading_subjet_pt",           leading_subjet_pt,           &b_leading_subjet_pt);
        fChain->SetBranchAddress("leading_subjet_eta",          leading_subjet_eta,          &b_leading_subjet_eta);
        fChain->SetBranchAddress("leading_subjet_phi",          leading_subjet_phi,          &b_leading_subjet_phi);
        fChain->SetBranchAddress("leading_subjet_time",         leading_subjet_time,         &b_leading_subjet_time);
        fChain->SetBranchAddress("leading_subjet_mbd_time",     leading_subjet_mbd_time,     &b_leading_subjet_mbd_time);
        fChain->SetBranchAddress("leading_subjet_pt_calib",     leading_subjet_pt_calib,     &b_leading_subjet_pt_calib);
        fChain->SetBranchAddress("subleading_subjet_pt",        subleading_subjet_pt,        &b_subleading_subjet_pt);
        fChain->SetBranchAddress("subleading_subjet_eta",       subleading_subjet_eta,       &b_subleading_subjet_eta);
        fChain->SetBranchAddress("subleading_subjet_phi",       subleading_subjet_phi,       &b_subleading_subjet_phi);
        fChain->SetBranchAddress("subleading_subjet_time",      subleading_subjet_time,      &b_subleading_subjet_time);
        fChain->SetBranchAddress("subleading_subjet_mbd_time",  subleading_subjet_mbd_time,  &b_subleading_subjet_mbd_time);
        fChain->SetBranchAddress("subleading_subjet_pt_calib",  subleading_subjet_pt_calib,  &b_subleading_subjet_pt_calib);
        fChain->SetBranchAddress("dijet_dphi_sub",              dijet_dphi_sub,              &b_dijet_dphi_sub);
        fChain->SetBranchAddress("dijet_xj_sub",                dijet_xj_sub,                &b_dijet_xj_sub);

        for (int r = 0; r < kNR; ++r) {
            const char *s = kJetRSuffix[r];
            fChain->SetBranchAddress(Form("nJetsSub_%s",s),         &nJetsSub[r],         &b_nJetsSub[r]);
            fChain->SetBranchAddress(Form("jet_sub_%s_e",s),         jet_sub_e[r],         &b_jet_sub_e[r]);
            fChain->SetBranchAddress(Form("jet_sub_%s_pt",s),        jet_sub_pt[r],        &b_jet_sub_pt[r]);
            fChain->SetBranchAddress(Form("jet_sub_%s_eta",s),       jet_sub_eta[r],       &b_jet_sub_eta[r]);
            fChain->SetBranchAddress(Form("jet_sub_%s_phi",s),       jet_sub_phi[r],       &b_jet_sub_phi[r]);
            fChain->SetBranchAddress(Form("jet_sub_%s_time",s),      jet_sub_time[r],      &b_jet_sub_time[r]);
            fChain->SetBranchAddress(Form("jet_sub_%s_mbd_time",s),  jet_sub_mbd_time[r],  &b_jet_sub_mbd_time[r]);
            fChain->SetBranchAddress(Form("jet_sub_%s_calib_pt",s),  jet_sub_calib_pt[r],  &b_jet_sub_calib_pt[r]);
            fChain->SetBranchAddress(Form("jet_sub_%s_emcalfrac",s), jet_sub_emcalfrac[r], &b_jet_sub_emcalfrac[r]);
            fChain->SetBranchAddress(Form("jet_sub_%s_ihcalfrac",s), jet_sub_ihcalfrac[r], &b_jet_sub_ihcalfrac[r]);
            fChain->SetBranchAddress(Form("jet_sub_%s_ohcalfrac",s), jet_sub_ohcalfrac[r], &b_jet_sub_ohcalfrac[r]);
            fChain->SetBranchAddress(Form("jet_sub_%s_UE_emcal",s),  jet_sub_UE_emcal[r],  &b_jet_sub_UE_emcal[r]);
            fChain->SetBranchAddress(Form("jet_sub_%s_UE_ihcal",s),  jet_sub_UE_ihcal[r],  &b_jet_sub_UE_ihcal[r]);
            fChain->SetBranchAddress(Form("jet_sub_%s_UE_ohcal",s),  jet_sub_UE_ohcal[r],  &b_jet_sub_UE_ohcal[r]);
        }
    }
}

#endif
