// make_spectraQA.C
// Fork-parallel maker: fills all 6 spectra variants + vz-validity split in a single tree pass.
// 6 variants: {0mrad, 1p5mrad} x {noVzCut, vzCut(|vz|<60)} x {noTrim, trim}
// + 2 extra sets (0mrad, noTrim): vz<=-990 (invalid) and vz>-990 (valid reco vz)
// Also fills 4 raw (uncalibrated) pT variants: {0mrad, 1p5mrad} x {noVzCut, vzCut}, noTrim only.
// pT trim limits (calib): jet5>30, jet12>49, jet20>69, jet30>90 GeV removed.
// Truth-vz reweighting applied via h_zvertex_reweight from each reweight file.
// Output: spectraQA_hists.root  (histograms named h_{configtag}_{sample})

#include <algorithm>
#include <cmath>
#include <iostream>
#include <vector>

#include <sys/wait.h>
#include <unistd.h>

#include "TFile.h"
#include "TH1D.h"
#include "TSystem.h"
#include "TTree.h"

static const float  kEtaCut  = 0.7f;
static const int    kMaxJets = 300;
static const int    kNBins   = 220;
static const double kPtLo    =   0.0;
static const double kPtHi    = 110.0;

static const int         kNSamples   = 7;
static const char* const kSampleName[kNSamples + 1] = {
  "all", "jet5", "jet12", "jet20", "jet30", "jet40", "jet50", "jet60"
};

// Upper pT trim limits per sample (0 = no cut)
static const double kTrimPt[kNSamples + 1] = {
  0.0,   // index 0 unused
  30.0,  // jet5
  49.0,  // jet12
  69.0,  // jet20
  90.0,  // jet30
   0.0,  // jet40
   0.0,  // jet50
   0.0,  // jet60
};

// --- 6 configurations ---
static const int kNConfigs = 6;
struct SpecConfig {
  int         rwIdx;   // index into kRwFiles[]
  bool        doVzCut;
  bool        doTrim;
  const char* tag;
};
static const SpecConfig kConfigs[kNConfigs] = {
  { 0, false, false, "0mrad_noVzCut_noTrim"   },  // 1a / 2a
  { 0, false, true,  "0mrad_noVzCut_trim"     },  // 1b
  { 0, true,  false, "0mrad_vzCut_noTrim"     },  // 2b
  { 1, false, false, "1p5mrad_noVzCut_noTrim" },  // 3a / 3c
  { 1, false, true,  "1p5mrad_noVzCut_trim"   },  // 3b
  { 1, true,  false, "1p5mrad_vzCut_noTrim"   },  // 3d
};

// --- 4 raw (uncalibrated pT) configurations: noTrim only ---
static const int kNRawConfigs = 4;
struct RawConfig {
  int         rwIdx;
  bool        doVzCut;
  const char* tag;
};
static const RawConfig kRawConfigs[kNRawConfigs] = {
  { 0, false, "0mrad_noVzCut_noTrim"   },
  { 0, true,  "0mrad_vzCut_noTrim"     },
  { 1, false, "1p5mrad_noVzCut_noTrim" },
  { 1, true,  "1p5mrad_vzCut_noTrim"   },
};
static const char* const kRwFiles[2] = {
  "input_zvertexreweight_0mrad.root",
  "input_zvertexreweight_1p5mrad.root",
};

static const int kNSelections = 6;
struct SelConfig {
  const char* tag;
  const char* histTag;
};
static const SelConfig kSelections[kNSelections] = {
  { "evtE",   ""               },
  { "evtPtE", "evtPtE_"        },
  { "evtPt",  "evtPt_"         },
  { "jetE",   "jetE_"          },
  { "jetPt",  "jetPt_"         },
  { "nocut",  "nocut_"         },
};

// -------------------------------------------------------------------------
static void run_worker(int worker, Long64_t entry_start, Long64_t entry_end)
{
  // Load both reweight histograms
  TH1D* hrw[2] = { nullptr, nullptr };
  for (int ir = 0; ir < 2; ++ir) {
    TFile* frw = TFile::Open(kRwFiles[ir], "READ");
    if (!frw || frw->IsZombie()) {
      std::cerr << "Worker " << worker << ": cannot open " << kRwFiles[ir] << "\n"; _exit(1);
    }
    hrw[ir] = static_cast<TH1D*>(frw->Get("h_zvertex_reweight")->Clone(Form("hrw_%d_%d", ir, worker)));
    hrw[ir]->SetDirectory(nullptr);
    frw->Close();
  }

  TFile* fin = TFile::Open("../../../TTrees/ppMC/outree_skimjet_inclusive_jet_merged_notrim.root", "READ");
//  TFile* fin = TFile::Open("../../../TTrees/ppMC/outree_skimjet_inclusive_jet20_notrim.root", "READ");

  if (!fin || fin->IsZombie()) {
    std::cerr << "Worker " << worker << ": cannot open input tree\n"; _exit(1);
  }
  TTree* tree = static_cast<TTree*>(fin->Get("tree"));
  if (!tree) { _exit(1); }

  Float_t  jet_reco_pt_calib[kMaxJets] = {0};
  Float_t  jet_reco_pt[kMaxJets]       = {0};
  Float_t  jet_reco_eta[kMaxJets]      = {0};
  Float_t  jet_reco_phi[kMaxJets]      = {0};
  Float_t  jet_reco_e[kMaxJets]        = {0};
  Float_t  jet_reco_emfrac[kMaxJets]   = {0};
  Int_t    nJetsReco = 0;

  Int_t nJetsTruth = 0;
  Float_t jet_truth_pt[kMaxJets] = {0};
  Float_t jet_truth_eta[kMaxJets] = {0};
  Float_t jet_truth_phi[kMaxJets] = {0};

  Double_t weight    = 0.0;
  Short_t  sample    = -1;
  Float_t  truthvz   = 0.f;
  Float_t  vz        = 0.f;
  Bool_t   jet_reco_dijet_energy[kMaxJets] = {0};
  Bool_t   jet_reco_dijet_pt[kMaxJets]     = {0};
  Bool_t   IsDijetEnergy = false;
  Bool_t   IsDijetPt     = false;
  Bool_t   IsDijetPt2    = false;

  tree->SetBranchStatus("*",                 0);
  tree->SetBranchStatus("nJetsReco",         1); tree->SetBranchAddress("nJetsReco",         &nJetsReco);
  tree->SetBranchStatus("jet_reco_pt_calib", 1); tree->SetBranchAddress("jet_reco_pt_calib", jet_reco_pt_calib);
  tree->SetBranchStatus("jet_reco_pt",       1); tree->SetBranchAddress("jet_reco_pt", jet_reco_pt);
  tree->SetBranchStatus("jet_reco_e",        1); tree->SetBranchAddress("jet_reco_e",        jet_reco_e);
  tree->SetBranchStatus("jet_reco_emfrac",   1); tree->SetBranchAddress("jet_reco_emfrac",   jet_reco_emfrac);
  tree->SetBranchStatus("jet_reco_eta",      1); tree->SetBranchAddress("jet_reco_eta",       jet_reco_eta);
  tree->SetBranchStatus("jet_reco_phi",      1); tree->SetBranchAddress("jet_reco_phi",       jet_reco_phi);
  tree->SetBranchStatus("nJetsTruth",        1); tree->SetBranchAddress("nJetsTruth",        &nJetsTruth);
  tree->SetBranchStatus("jet_truth_pt",      1); tree->SetBranchAddress("jet_truth_pt",      jet_truth_pt);
  tree->SetBranchStatus("jet_truth_eta",     1); tree->SetBranchAddress("jet_truth_eta",     jet_truth_eta);
  tree->SetBranchStatus("jet_truth_phi",     1); tree->SetBranchAddress("jet_truth_phi",     jet_truth_phi);

  tree->SetBranchStatus("weight",            1); tree->SetBranchAddress("weight",             &weight);
  tree->SetBranchStatus("sample",            1); tree->SetBranchAddress("sample",             &sample);
  tree->SetBranchStatus("truthvz",           1); tree->SetBranchAddress("truthvz",            &truthvz);
  tree->SetBranchStatus("vz",                1); tree->SetBranchAddress("vz",                 &vz);
  tree->SetBranchStatus("jet_reco_dijet_energy", 1); tree->SetBranchAddress("jet_reco_dijet_energy", jet_reco_dijet_energy);
  tree->SetBranchStatus("jet_reco_dijet_pt",     1); tree->SetBranchAddress("jet_reco_dijet_pt",     jet_reco_dijet_pt);
  tree->SetBranchStatus("IsDijetEnergy",         1); tree->SetBranchAddress("IsDijetEnergy",         &IsDijetEnergy);
  tree->SetBranchStatus("IsDijetPt",             1); tree->SetBranchAddress("IsDijetPt",             &IsDijetPt);
  tree->SetBranchStatus("IsDijetPt2",            1); tree->SetBranchAddress("IsDijetPt2",            &IsDijetPt2);

  // Book histograms for all configs (calibrated and raw pT)
  TH1D* h[kNSelections][kNConfigs][kNSamples + 1];
  for (int iv = 0; iv < kNSelections; ++iv)
    for (int ic = 0; ic < kNConfigs; ++ic)
      for (int is = 0; is <= kNSamples; ++is) {
        h[iv][ic][is] = new TH1D(Form("h_%s%s_%s", kSelections[iv].histTag, kConfigs[ic].tag, kSampleName[is]),
                           ";p_{T}^{reco,calib} [GeV];Weighted counts / 0.5 GeV",
                           kNBins, kPtLo, kPtHi);
        h[iv][ic][is]->Sumw2();
        h[iv][ic][is]->SetDirectory(nullptr);
      }

  TH1D* hraw[kNSelections][kNRawConfigs][kNSamples + 1];
  for (int iv = 0; iv < kNSelections; ++iv)
    for (int ic = 0; ic < kNRawConfigs; ++ic)
      for (int is = 0; is <= kNSamples; ++is) {
        hraw[iv][ic][is] = new TH1D(Form("h_%s%s_raw_%s", kSelections[iv].histTag, kRawConfigs[ic].tag, kSampleName[is]),
                              ";p_{T}^{reco} [GeV];Weighted counts / 0.5 GeV",
                              kNBins, kPtLo, kPtHi);
        hraw[iv][ic][is]->Sumw2();
        hraw[iv][ic][is]->SetDirectory(nullptr);
      }

  TH1D* h_vzInvalid[kNSelections][kNSamples + 1];
  TH1D* h_vzValid  [kNSelections][kNSamples + 1];
  TH1D* h_vzInvalid_nocut_jet20 = new TH1D("h_jet20_vzInvalid_nocut",
                                           ";p_{T}^{reco,calib} [GeV];Weighted counts / 0.5 GeV",
                                           kNBins, kPtLo, kPtHi);
  TH1D* h_vzValid_nocut_jet20   = new TH1D("h_jet20_vzValid_nocut",
                                           ";p_{T}^{reco,calib} [GeV];Weighted counts / 0.5 GeV",
                                           kNBins, kPtLo, kPtHi);
  h_vzInvalid_nocut_jet20->Sumw2(); h_vzInvalid_nocut_jet20->SetDirectory(nullptr);
  h_vzValid_nocut_jet20  ->Sumw2(); h_vzValid_nocut_jet20  ->SetDirectory(nullptr);
  TH1D* h_vzInvalid_nocut_emfrac09_jet20 = new TH1D("h_jet20_vzInvalid_nocut_emfrac09",
                                           ";p_{T}^{reco,calib} [GeV];Weighted counts / 0.5 GeV",
                                           kNBins, kPtLo, kPtHi);
  TH1D* h_vzValid_nocut_emfrac09_jet20   = new TH1D("h_jet20_vzValid_nocut_emfrac09",
                                           ";p_{T}^{reco,calib} [GeV];Weighted counts / 0.5 GeV",
                                           kNBins, kPtLo, kPtHi);
  h_vzInvalid_nocut_emfrac09_jet20->Sumw2(); h_vzInvalid_nocut_emfrac09_jet20->SetDirectory(nullptr);
  h_vzValid_nocut_emfrac09_jet20  ->Sumw2(); h_vzValid_nocut_emfrac09_jet20  ->SetDirectory(nullptr);
  for (int iv = 0; iv < kNSelections; ++iv)
    for (int is = 0; is <= kNSamples; ++is) {
      h_vzInvalid[iv][is] = new TH1D(Form("h_%s0mrad_vzInvalid_noTrim_%s", kSelections[iv].histTag, kSampleName[is]),
                               ";p_{T}^{reco,calib} [GeV];Weighted counts / 0.5 GeV",
                               kNBins, kPtLo, kPtHi);
      h_vzInvalid[iv][is]->Sumw2(); h_vzInvalid[iv][is]->SetDirectory(nullptr);
      h_vzValid[iv][is]   = new TH1D(Form("h_%s0mrad_vzValid_noTrim_%s", kSelections[iv].histTag, kSampleName[is]),
                               ";p_{T}^{reco,calib} [GeV];Weighted counts / 0.5 GeV",
                               kNBins, kPtLo, kPtHi);
      h_vzValid[iv][is]->Sumw2();   h_vzValid[iv][is]->SetDirectory(nullptr);
    }

  TH1D* h_vzInvalid_emfrac[kNSelections][kNSamples + 1];
  TH1D* h_vzValid_emfrac  [kNSelections][kNSamples + 1];
  TH1D* h_vzAll_emfrac    [kNSelections][kNSamples + 1];
  for (int iv = 0; iv < kNSelections; ++iv)
    for (int is = 0; is <= kNSamples; ++is) {
      h_vzInvalid_emfrac[iv][is] = new TH1D(Form("h_%s0mrad_vzInvalid_noTrim_emfrac09_%s", kSelections[iv].histTag, kSampleName[is]),
                               ";p_{T}^{reco,calib} [GeV];Weighted counts / 0.5 GeV",
                               kNBins, kPtLo, kPtHi);
      h_vzInvalid_emfrac[iv][is]->Sumw2(); h_vzInvalid_emfrac[iv][is]->SetDirectory(nullptr);
      h_vzValid_emfrac[iv][is]   = new TH1D(Form("h_%s0mrad_vzValid_noTrim_emfrac09_%s",   kSelections[iv].histTag, kSampleName[is]),
                               ";p_{T}^{reco,calib} [GeV];Weighted counts / 0.5 GeV",
                               kNBins, kPtLo, kPtHi);
      h_vzValid_emfrac[iv][is]->Sumw2();   h_vzValid_emfrac[iv][is]->SetDirectory(nullptr);
      h_vzAll_emfrac[iv][is]     = new TH1D(Form("h_%s0mrad_noVzCut_noTrim_emfrac09_%s",   kSelections[iv].histTag, kSampleName[is]),
                               ";p_{T}^{reco,calib} [GeV];Weighted counts / 0.5 GeV",
                               kNBins, kPtLo, kPtHi);
      h_vzAll_emfrac[iv][is]->Sumw2();     h_vzAll_emfrac[iv][is]->SetDirectory(nullptr);
    }

  TH1D* h_emfrac09_1p5[kNSelections][kNSamples + 1];
  for (int iv = 0; iv < kNSelections; ++iv)
    for (int is = 0; is <= kNSamples; ++is) {
      h_emfrac09_1p5[iv][is] = new TH1D(Form("h_%s1p5mrad_noVzCut_noTrim_emfrac09_%s", kSelections[iv].histTag, kSampleName[is]),
                               ";p_{T}^{reco,calib} [GeV];Weighted counts / 0.5 GeV",
                               kNBins, kPtLo, kPtHi);
      h_emfrac09_1p5[iv][is]->Sumw2(); h_emfrac09_1p5[iv][is]->SetDirectory(nullptr);
    }

  TH1D* h_ptRatio[kNSelections];
  TH1D* h_ptRatio_invalid[kNSelections];
  TH1D* h_ptRatio_lo[kNSelections];
  TH1D* h_ptRatio_invalid_lo[kNSelections];
  TH1D* h_vz_default[kNSelections];
  TH1D* h_vz[kNSelections];
  TH1D* h_vzDiff[kNSelections];
  TH1D* h_deta[kNSelections];
  TH1D* h_dphi[kNSelections];
  TH1D* h_dR[kNSelections];
  TH1D* h_emfrac[kNSelections];
  TH1D* h_emfrac_lo[kNSelections];
  TH1D* h_emfrac_alljet_hi[kNSelections];
  TH1D* h_emfrac_alljet_lo[kNSelections];
  TH1D* h_emfrac_alljet_novz_hi[kNSelections];
  TH1D* h_emfrac_alljet_novz_lo[kNSelections];
  TH1D* h_emfrac_alljet_hi_jet30[kNSelections];
  TH1D* h_emfrac_alljet_lo_jet30[kNSelections];
  TH1D* h_emfrac_alljet_novz_hi_jet30[kNSelections];
  TH1D* h_emfrac_alljet_novz_lo_jet30[kNSelections];
  TH1D* h_emfrac_alljet_hi_jet40[kNSelections];
  TH1D* h_emfrac_alljet_lo_jet40[kNSelections];
  TH1D* h_emfrac_alljet_novz_hi_jet40[kNSelections];
  TH1D* h_emfrac_alljet_novz_lo_jet40[kNSelections];
  TH1D* h_calibRaw_valid[kNSelections];
  TH1D* h_calibRaw_invalid[kNSelections];
  TH1D* h_calibRaw_valid_lo[kNSelections];
  TH1D* h_calibRaw_invalid_lo[kNSelections];
  TH1D* h_count[kNSelections];
  TH1D* h_anyCount[kNSelections];
  TH1D* h_ptFrac_nocut_valid_hi = new TH1D("h_jet20_ptFrac_nocut_valid_hi",
                                           ";p_{T}^{sublead} / p_{T}^{lead};Normalized counts",
                                           120, 0.0, 1.2);
  TH1D* h_ptFrac_nocut_invalid_hi = new TH1D("h_jet20_ptFrac_nocut_invalid_hi",
                                             ";p_{T}^{sublead} / p_{T}^{lead};Normalized counts",
                                             120, 0.0, 1.2);
  TH1D* h_ptFrac_nocut_valid_lo = new TH1D("h_jet20_ptFrac_nocut_valid_lo",
                                           ";p_{T}^{sublead} / p_{T}^{lead};Normalized counts",
                                           120, 0.0, 1.2);
  TH1D* h_ptFrac_nocut_invalid_lo = new TH1D("h_jet20_ptFrac_nocut_invalid_lo",
                                             ";p_{T}^{sublead} / p_{T}^{lead};Normalized counts",
                                             120, 0.0, 1.2);
  h_ptFrac_nocut_valid_hi  ->Sumw2(); h_ptFrac_nocut_valid_hi  ->SetDirectory(nullptr);
  h_ptFrac_nocut_invalid_hi->Sumw2(); h_ptFrac_nocut_invalid_hi->SetDirectory(nullptr);
  h_ptFrac_nocut_valid_lo  ->Sumw2(); h_ptFrac_nocut_valid_lo  ->SetDirectory(nullptr);
  h_ptFrac_nocut_invalid_lo->Sumw2(); h_ptFrac_nocut_invalid_lo->SetDirectory(nullptr);
  for (int iv = 0; iv < kNSelections; ++iv) {
    h_ptRatio[iv] = new TH1D(Form("h_%sjet20_ptRatio", kSelections[iv].histTag),
                              ";p_{T}^{reco calib.} / p_{T}^{truth};Weighted counts",
                              160, 0.0, 4.0);
    h_ptRatio[iv]->Sumw2(); h_ptRatio[iv]->SetDirectory(nullptr);

    h_ptRatio_invalid[iv] = new TH1D(Form("h_%sjet20_ptRatio_invalid", kSelections[iv].histTag),
                                      ";p_{T}^{reco calib.} / p_{T}^{truth};Weighted counts",
                                      160, 0.0, 4.0);
    h_ptRatio_invalid[iv]->Sumw2(); h_ptRatio_invalid[iv]->SetDirectory(nullptr);

    h_ptRatio_lo[iv] = new TH1D(Form("h_%sjet20_ptRatio_lo", kSelections[iv].histTag),
                                 ";p_{T}^{reco calib.} / p_{T}^{truth};Weighted counts",
                                 160, 0.0, 4.0);
    h_ptRatio_lo[iv]->Sumw2(); h_ptRatio_lo[iv]->SetDirectory(nullptr);

    h_ptRatio_invalid_lo[iv] = new TH1D(Form("h_%sjet20_ptRatio_invalid_lo", kSelections[iv].histTag),
                                         ";p_{T}^{reco calib.} / p_{T}^{truth};Weighted counts",
                                         160, 0.0, 4.0);
    h_ptRatio_invalid_lo[iv]->Sumw2(); h_ptRatio_invalid_lo[iv]->SetDirectory(nullptr);

    h_vz_default[iv] = new TH1D(Form("h_%sjet20_vz_default", kSelections[iv].histTag),
                                 ";v_{z}^{reco} [cm];Normalized counts",
                                 200, -200.0, 200.0);
    h_vz_default[iv]->Sumw2(); h_vz_default[iv]->SetDirectory(nullptr);

    h_vz[iv] = new TH1D(Form("h_%sjet20_vz", kSelections[iv].histTag),
                         ";v_{z}^{reco} [cm];Normalized counts",
                         200, -200.0, 200.0);
    h_vz[iv]->Sumw2(); h_vz[iv]->SetDirectory(nullptr);

    h_vzDiff[iv] = new TH1D(Form("h_%sjet20_vzDiff", kSelections[iv].histTag),
                             ";v_{z}^{reco} - v_{z}^{truth} [cm];Weighted counts",
                             200, -100.0, 100.0);
    h_vzDiff[iv]->Sumw2(); h_vzDiff[iv]->SetDirectory(nullptr);

    h_deta[iv] = new TH1D(Form("h_%sjet20_deta", kSelections[iv].histTag),
                           ";#eta^{reco} - #eta^{truth};Weighted counts",
                           100, -1.0, 1.0);
    h_deta[iv]->Sumw2(); h_deta[iv]->SetDirectory(nullptr);

    h_dphi[iv] = new TH1D(Form("h_%sjet20_dphi", kSelections[iv].histTag),
                           ";#phi^{reco} - #phi^{truth};Weighted counts",
                           100, -M_PI, M_PI);
    h_dphi[iv]->Sumw2(); h_dphi[iv]->SetDirectory(nullptr);

    h_dR[iv] = new TH1D(Form("h_%sjet20_dR", kSelections[iv].histTag),
                         ";#DeltaR(reco, truth);Weighted counts",
                         100, 0.0, 2.0);
    h_dR[iv]->Sumw2(); h_dR[iv]->SetDirectory(nullptr);

    h_emfrac[iv] = new TH1D(Form("h_%sjet20_emfrac", kSelections[iv].histTag),
                             ";EMCal fraction;Normalized counts",
                             100, 0.0, 1.0);
    h_emfrac[iv]->Sumw2(); h_emfrac[iv]->SetDirectory(nullptr);

    h_emfrac_lo[iv] = new TH1D(Form("h_%sjet20_emfrac_lo", kSelections[iv].histTag),
                                ";EMCal fraction;Normalized counts",
                                100, 0.0, 1.0);
    h_emfrac_lo[iv]->Sumw2(); h_emfrac_lo[iv]->SetDirectory(nullptr);

    h_emfrac_alljet_hi[iv] = new TH1D(Form("h_%sjet20_emfrac_alljet_hi", kSelections[iv].histTag),
                                       ";EMCal fraction;Normalized counts",
                                       100, 0.0, 1.0);
    h_emfrac_alljet_hi[iv]->Sumw2(); h_emfrac_alljet_hi[iv]->SetDirectory(nullptr);

    h_emfrac_alljet_lo[iv] = new TH1D(Form("h_%sjet20_emfrac_alljet_lo", kSelections[iv].histTag),
                                       ";EMCal fraction;Normalized counts",
                                       100, 0.0, 1.0);
    h_emfrac_alljet_lo[iv]->Sumw2(); h_emfrac_alljet_lo[iv]->SetDirectory(nullptr);

    h_emfrac_alljet_novz_hi[iv] = new TH1D(Form("h_%sjet20_emfrac_alljet_novz_hi", kSelections[iv].histTag),
                                             ";EMCal fraction;Normalized counts",
                                             100, 0.0, 1.0);
    h_emfrac_alljet_novz_hi[iv]->Sumw2(); h_emfrac_alljet_novz_hi[iv]->SetDirectory(nullptr);

    h_emfrac_alljet_novz_lo[iv] = new TH1D(Form("h_%sjet20_emfrac_alljet_novz_lo", kSelections[iv].histTag),
                                             ";EMCal fraction;Normalized counts",
                                             100, 0.0, 1.0);
    h_emfrac_alljet_novz_lo[iv]->Sumw2(); h_emfrac_alljet_novz_lo[iv]->SetDirectory(nullptr);

    h_emfrac_alljet_hi_jet30[iv] = new TH1D(Form("h_%sjet30_emfrac_alljet_hi", kSelections[iv].histTag),
                                       ";EMCal fraction;Normalized counts", 100, 0.0, 1.0);
    h_emfrac_alljet_hi_jet30[iv]->Sumw2(); h_emfrac_alljet_hi_jet30[iv]->SetDirectory(nullptr);
    h_emfrac_alljet_lo_jet30[iv] = new TH1D(Form("h_%sjet30_emfrac_alljet_lo", kSelections[iv].histTag),
                                       ";EMCal fraction;Normalized counts", 100, 0.0, 1.0);
    h_emfrac_alljet_lo_jet30[iv]->Sumw2(); h_emfrac_alljet_lo_jet30[iv]->SetDirectory(nullptr);
    h_emfrac_alljet_novz_hi_jet30[iv] = new TH1D(Form("h_%sjet30_emfrac_alljet_novz_hi", kSelections[iv].histTag),
                                             ";EMCal fraction;Normalized counts", 100, 0.0, 1.0);
    h_emfrac_alljet_novz_hi_jet30[iv]->Sumw2(); h_emfrac_alljet_novz_hi_jet30[iv]->SetDirectory(nullptr);
    h_emfrac_alljet_novz_lo_jet30[iv] = new TH1D(Form("h_%sjet30_emfrac_alljet_novz_lo", kSelections[iv].histTag),
                                             ";EMCal fraction;Normalized counts", 100, 0.0, 1.0);
    h_emfrac_alljet_novz_lo_jet30[iv]->Sumw2(); h_emfrac_alljet_novz_lo_jet30[iv]->SetDirectory(nullptr);

    h_emfrac_alljet_hi_jet40[iv] = new TH1D(Form("h_%sjet40_emfrac_alljet_hi", kSelections[iv].histTag),
                                       ";EMCal fraction;Normalized counts", 100, 0.0, 1.0);
    h_emfrac_alljet_hi_jet40[iv]->Sumw2(); h_emfrac_alljet_hi_jet40[iv]->SetDirectory(nullptr);
    h_emfrac_alljet_lo_jet40[iv] = new TH1D(Form("h_%sjet40_emfrac_alljet_lo", kSelections[iv].histTag),
                                       ";EMCal fraction;Normalized counts", 100, 0.0, 1.0);
    h_emfrac_alljet_lo_jet40[iv]->Sumw2(); h_emfrac_alljet_lo_jet40[iv]->SetDirectory(nullptr);
    h_emfrac_alljet_novz_hi_jet40[iv] = new TH1D(Form("h_%sjet40_emfrac_alljet_novz_hi", kSelections[iv].histTag),
                                             ";EMCal fraction;Normalized counts", 100, 0.0, 1.0);
    h_emfrac_alljet_novz_hi_jet40[iv]->Sumw2(); h_emfrac_alljet_novz_hi_jet40[iv]->SetDirectory(nullptr);
    h_emfrac_alljet_novz_lo_jet40[iv] = new TH1D(Form("h_%sjet40_emfrac_alljet_novz_lo", kSelections[iv].histTag),
                                             ";EMCal fraction;Normalized counts", 100, 0.0, 1.0);
    h_emfrac_alljet_novz_lo_jet40[iv]->Sumw2(); h_emfrac_alljet_novz_lo_jet40[iv]->SetDirectory(nullptr);

    // pTcalib/pTraw split by vz validity and pT range (>50 and <40 GeV)
    h_calibRaw_valid[iv] = new TH1D(Form("h_%sjet20_calibRaw_valid", kSelections[iv].histTag),
                                     ";p_{T}^{reco calib.} / p_{T}^{reco raw};Normalized counts",
                                     120, 0.5, 3.5);
    h_calibRaw_valid[iv]->Sumw2(); h_calibRaw_valid[iv]->SetDirectory(nullptr);

    h_calibRaw_invalid[iv] = new TH1D(Form("h_%sjet20_calibRaw_invalid", kSelections[iv].histTag),
                                       ";p_{T}^{reco calib.} / p_{T}^{reco raw};Normalized counts",
                                       120, 0.5, 3.5);
    h_calibRaw_invalid[iv]->Sumw2(); h_calibRaw_invalid[iv]->SetDirectory(nullptr);

    h_calibRaw_valid_lo[iv] = new TH1D(Form("h_%sjet20_calibRaw_valid_lo", kSelections[iv].histTag),
                                        ";p_{T}^{reco calib.} / p_{T}^{reco raw};Normalized counts",
                                        120, 0.5, 3.5);
    h_calibRaw_valid_lo[iv]->Sumw2(); h_calibRaw_valid_lo[iv]->SetDirectory(nullptr);

    h_calibRaw_invalid_lo[iv] = new TH1D(Form("h_%sjet20_calibRaw_invalid_lo", kSelections[iv].histTag),
                                          ";p_{T}^{reco calib.} / p_{T}^{reco raw};Normalized counts",
                                          120, 0.5, 3.5);
    h_calibRaw_invalid_lo[iv]->Sumw2(); h_calibRaw_invalid_lo[iv]->SetDirectory(nullptr);

    h_count[iv]    = new TH1D(Form("h_%sjet20_count", kSelections[iv].histTag),    ";;", 1, 0, 1);
    h_anyCount[iv] = new TH1D(Form("h_%sjet20_anyCount", kSelections[iv].histTag), ";;", 1, 0, 1);
    h_count[iv]   ->SetDirectory(nullptr);
    h_anyCount[iv]->SetDirectory(nullptr);
  }

  Long64_t nSelected[kNSelections] = {0};
  Long64_t nAnyPt50[kNSelections]  = {0};

  for (Long64_t i = entry_start; i < entry_end; ++i) {
    if ((i - entry_start) % 2000000 == 0)
      std::cout << "  worker " << worker << ": " << (i - entry_start)
                << " / " << (entry_end - entry_start) << "\n";
    tree->GetEntry(i);
    if (nJetsReco == 0) continue;

    // Compute reweight factors for both files upfront
    const double vzw[2]    = { hrw[0]->GetBinContent(hrw[0]->FindBin(static_cast<double>(truthvz))),hrw[1]->GetBinContent(hrw[1]->FindBin(static_cast<double>(truthvz))) };
    const double totalw[2] = { weight * vzw[0], weight * vzw[1] };
    const bool   passVzCut = (std::abs(vz) < 60);
    const bool   inSample  = (sample >= 1 && sample <= kNSamples);

    const bool vzInvalid = (vz <= -990);
    const bool passSelection[kNSelections] = {
      static_cast<bool>(IsDijetEnergy),
      static_cast<bool>(IsDijetPt),
      static_cast<bool>(IsDijetPt2),
      true,
      true,
      true   // nocut: always pass
    };

    int ldx = -1, sdx = -1;
    float lpt=-1,spt=-1;
    int rldx = -1, rsdx = -1;
    float rlpt=-1,rspt=-1;
    bool debug_printed = false;
    int   etaldx  = -1;
    int   etasdx  = -1;
    float etalene = -1.f;
    float etasene = -1.f;
    bool  anyPt50[kNSelections] = {false};
    bool  hasSelectedJet[kNSelections] = {false};
    for (int j = 0; j < nJetsReco && j < kMaxJets; ++j) {
      const double pt = static_cast<double>(jet_reco_pt_calib[j]);
      const double ptraw = static_cast<double>(jet_reco_pt[j]);
      const double en = jet_reco_e[j];
      if(en<0) continue;

      if(en > rlpt) {
        rsdx = rldx; rldx = j;
        rspt = rlpt; rlpt = en;
      } else if(en > rspt) {
        rsdx = j;
        rspt = en;
      }
      if(en > lpt) {
        sdx = ldx; ldx = j;
        spt = lpt; lpt = en;
      } else if(en > spt) {
        sdx = j;
        spt = en;
      }

      if (std::abs(jet_reco_eta[j]) >= kEtaCut) continue;
      if (jet_reco_e[j] > etalene) {
        etasdx = etaldx; etasene = etalene;
        etalene = jet_reco_e[j]; etaldx = j;
      } else if (jet_reco_e[j] > etasene) {
        etasene = jet_reco_e[j]; etasdx = j;
      }
      for (int iv = 0; iv < kNSelections; ++iv) {
        bool passThisJet = passSelection[iv];
        if (iv == 3) passThisJet = static_cast<bool>(jet_reco_dijet_energy[j]);
        if (iv == 4) passThisJet = static_cast<bool>(jet_reco_dijet_pt[j]);
        if (!passThisJet) continue;

        hasSelectedJet[iv] = true;
        if (pt > 50.0) anyPt50[iv] = true;
        if (sample == 3 && !vzInvalid) {
          if (pt > 50.0) h_emfrac_alljet_hi[iv]->Fill(static_cast<double>(jet_reco_emfrac[j]), totalw[0]);
          if (pt < 40.0) h_emfrac_alljet_lo[iv]->Fill(static_cast<double>(jet_reco_emfrac[j]), totalw[0]);
        }
        if (sample == 3 && vzInvalid) {
          if (pt > 50.0) h_emfrac_alljet_novz_hi[iv]->Fill(static_cast<double>(jet_reco_emfrac[j]), totalw[0]);
          if (pt < 40.0) h_emfrac_alljet_novz_lo[iv]->Fill(static_cast<double>(jet_reco_emfrac[j]), totalw[0]);
        }
        if (sample == 4 && !vzInvalid) {
          if (pt > 65.0) h_emfrac_alljet_hi_jet30[iv]->Fill(static_cast<double>(jet_reco_emfrac[j]), totalw[0]);
          if (pt < 40.0) h_emfrac_alljet_lo_jet30[iv]->Fill(static_cast<double>(jet_reco_emfrac[j]), totalw[0]);
        }
        if (sample == 4 && vzInvalid) {
          if (pt > 65.0) h_emfrac_alljet_novz_hi_jet30[iv]->Fill(static_cast<double>(jet_reco_emfrac[j]), totalw[0]);
          if (pt < 40.0) h_emfrac_alljet_novz_lo_jet30[iv]->Fill(static_cast<double>(jet_reco_emfrac[j]), totalw[0]);
        }
        if (sample == 5 && !vzInvalid) {
          if (pt > 70.0) h_emfrac_alljet_hi_jet40[iv]->Fill(static_cast<double>(jet_reco_emfrac[j]), totalw[0]);
          if (pt < 40.0) h_emfrac_alljet_lo_jet40[iv]->Fill(static_cast<double>(jet_reco_emfrac[j]), totalw[0]);
        }
        if (sample == 5 && vzInvalid) {
          if (pt > 70.0) h_emfrac_alljet_novz_hi_jet40[iv]->Fill(static_cast<double>(jet_reco_emfrac[j]), totalw[0]);
          if (pt < 40.0) h_emfrac_alljet_novz_lo_jet40[iv]->Fill(static_cast<double>(jet_reco_emfrac[j]), totalw[0]);
        }
        if (sample == 3 && ptraw > 0.0) {
          const double calibRaw = pt / ptraw;
          if (pt > 50.0) {
            if (!vzInvalid) h_calibRaw_valid[iv]  ->Fill(calibRaw, totalw[0]);
            else            h_calibRaw_invalid[iv]->Fill(calibRaw, totalw[0]);
          }
          if (pt < 40.0) {
            if (!vzInvalid) h_calibRaw_valid_lo[iv]  ->Fill(calibRaw, totalw[0]);
            else            h_calibRaw_invalid_lo[iv]->Fill(calibRaw, totalw[0]);
          }
        }
        for (int ic = 0; ic < kNConfigs; ++ic) {
          const SpecConfig& cfg = kConfigs[ic];
          if (cfg.doVzCut && !passVzCut) continue;
          if (cfg.doTrim && inSample && kTrimPt[sample] > 0.0 && pt > kTrimPt[sample]) continue;
          const double w = totalw[cfg.rwIdx];
          h[iv][ic][0]->Fill(pt, w);
          if (inSample) h[iv][ic][sample]->Fill(pt, w);
        }
        for (int ic = 0; ic < kNRawConfigs; ++ic) {
          const RawConfig& cfg = kRawConfigs[ic];
          if (cfg.doVzCut && !passVzCut) continue;
          const double w = totalw[cfg.rwIdx];
          hraw[iv][ic][0]->Fill(ptraw, w);
          if (inSample) hraw[iv][ic][sample]->Fill(ptraw, w);
        }

        TH1D** hVz = vzInvalid ? h_vzInvalid[iv] : h_vzValid[iv];
        hVz[0]->Fill(pt, totalw[0]);
        if (inSample) hVz[sample]->Fill(pt, totalw[0]);

        if (jet_reco_emfrac[j] < 0.9f) {
          TH1D** hVzEm = vzInvalid ? h_vzInvalid_emfrac[iv] : h_vzValid_emfrac[iv];
          hVzEm[0]->Fill(pt, totalw[0]);
          if (inSample) hVzEm[sample]->Fill(pt, totalw[0]);
          h_vzAll_emfrac[iv][0]->Fill(pt, totalw[0]);
          if (inSample) h_vzAll_emfrac[iv][sample]->Fill(pt, totalw[0]);
          h_emfrac09_1p5[iv][0]->Fill(pt, totalw[1]);
          if (inSample) h_emfrac09_1p5[iv][sample]->Fill(pt, totalw[1]);
        }
      }

      if(sample == 3 && vzInvalid && pt>50) debug_printed=true;
    }

    for (int iv = 0; iv < kNSelections; ++iv)
      if (sample == 3 && hasSelectedJet[iv])
        h_vz_default[iv]->Fill(static_cast<double>(vz), totalw[0]);

    if (sample == 3) {
      for (int j = 0; j < nJetsReco && j < kMaxJets; ++j) {
        const double pt = static_cast<double>(jet_reco_pt_calib[j]);
        const double phi = static_cast<double>(jet_reco_phi[j]);

        if (vzInvalid) h_vzInvalid_nocut_jet20->Fill(pt, totalw[0]);
        else           h_vzValid_nocut_jet20  ->Fill(pt, totalw[0]);
        if (jet_reco_emfrac[j] < 0.9f) {
          if (vzInvalid) h_vzInvalid_nocut_emfrac09_jet20->Fill(pt, totalw[0]);
          else           h_vzValid_nocut_emfrac09_jet20  ->Fill(pt, totalw[0]);
        }

        int dijetpartner = -1;
        double partnerPt = -1.0;
        for (int k = 0; k < nJetsReco && k < kMaxJets; ++k) {
          if (k == j) continue;
          double dphi = phi - jet_reco_phi[k];
          if (dphi >  M_PI) dphi -= 2*M_PI;
          if (dphi < -M_PI) dphi += 2*M_PI;
          dphi = std::abs(dphi);
          if (dphi < 3.0 * M_PI / 4.0) continue;
          const double candPt = et_reco_pt_calib[k];
          if (candPt > partnerPt) {
            dijetpartner = k;
            partnerPt = candPt;
          }
        }
        if (dijetpartner < 0 || partnerPt <= 0.0) continue;
        const double highPt = std::max(pt, partnerPt);
        const double lowPt  = std::min(pt, partnerPt);
        if (pt < partnerPt) continue;
        if (std::abs(jet_reco_eta[j]) >= kEtaCut) continue;

        const double ratio = lowPt / highPt;
        if (!vzInvalid && highPt > 50.0) h_ptFrac_nocut_valid_hi  ->Fill(ratio, totalw[0]);
        if ( vzInvalid && highPt > 50.0) h_ptFrac_nocut_invalid_hi->Fill(ratio, totalw[0]);
        if (!vzInvalid && highPt < 40.0) h_ptFrac_nocut_valid_lo  ->Fill(ratio, totalw[0]);
        if ( vzInvalid && highPt < 40.0) h_ptFrac_nocut_invalid_lo->Fill(ratio, totalw[0]);
      }
    }

    // jet20 + valid vz: leading jet emfrac for pT < 40 GeV
    for (int iv = 0; iv < kNSelections; ++iv) {
      bool passLeadSelection = passSelection[iv];
      if (etaldx >= 0) {
        if (iv == 3) passLeadSelection = static_cast<bool>(jet_reco_dijet_energy[etaldx]);
        if (iv == 4) passLeadSelection = static_cast<bool>(jet_reco_dijet_pt[etaldx]);
      }
      if (!passLeadSelection) continue;
      if (sample == 3 && !vzInvalid && etaldx >= 0 && jet_reco_pt_calib[etaldx] < 40.0f)
        h_emfrac_lo[iv]->Fill(static_cast<double>(jet_reco_emfrac[etaldx]), totalw[0]);

      // jet20 + valid vz: count events where any jet has calib pT > 50
      if (sample == 3 && !vzInvalid && anyPt50[iv]) ++nAnyPt50[iv];
    }

    // jet20: find leading truth jet (by energy) once for all pT-ratio variants
    if (sample == 3 && etaldx >= 0) {
      int   tldx  = -1;
      float tlene = -1.f;
      for (int j = 0; j < nJetsTruth && j < kMaxJets; ++j) {
        const float en = jet_truth_pt[j] * static_cast<float>(std::cosh(static_cast<double>(jet_truth_eta[j])));
        if (en > tlene) { tlene = en; tldx = j; }
      }
      const float calibPt = jet_reco_pt_calib[etaldx];

      if (tldx >= 0 && jet_truth_pt[tldx] > 0.f) {
        const double ratio = static_cast<double>(calibPt) / static_cast<double>(jet_truth_pt[tldx]);

        // valid vz + pT > 50: existing full QA block
        const double vzDiff = static_cast<double>(vz) - static_cast<double>(truthvz);
        const double deta   = static_cast<double>(jet_reco_eta[etaldx]) - static_cast<double>(jet_truth_eta[tldx]);
        double dphi = static_cast<double>(jet_reco_phi[etaldx]) - static_cast<double>(jet_truth_phi[tldx]);
        if (dphi >  M_PI) dphi -= 2*M_PI;
        if (dphi < -M_PI) dphi += 2*M_PI;
        const double dR = std::sqrt(deta*deta + dphi*dphi);
        for (int iv = 0; iv < kNSelections; ++iv) {
          bool passLeadSelection = passSelection[iv];
          if (iv == 3) passLeadSelection = static_cast<bool>(jet_reco_dijet_energy[etaldx]);
          if (iv == 4) passLeadSelection = static_cast<bool>(jet_reco_dijet_pt[etaldx]);
          if (!passLeadSelection) continue;
          if (!vzInvalid && calibPt > 50.0f) {
            ++nSelected[iv];
            h_ptRatio[iv]->Fill(ratio,                    totalw[0]);
            h_vz[iv]     ->Fill(static_cast<double>(vz),  totalw[0]);
            h_vzDiff[iv] ->Fill(vzDiff,                   totalw[0]);
            h_deta[iv]   ->Fill(deta,   totalw[0]);
            h_dphi[iv]   ->Fill(dphi,   totalw[0]);
            h_dR[iv]     ->Fill(dR,     totalw[0]);
            h_emfrac[iv] ->Fill(static_cast<double>(jet_reco_emfrac[etaldx]), totalw[0]);
          }
          if ( vzInvalid && calibPt > 50.0f) h_ptRatio_invalid[iv]   ->Fill(ratio, totalw[0]);
          if (!vzInvalid && calibPt < 40.0f) h_ptRatio_lo[iv]        ->Fill(ratio, totalw[0]);
          if ( vzInvalid && calibPt < 40.0f) h_ptRatio_invalid_lo[iv]->Fill(ratio, totalw[0]);
        }
      }
    }

    debug_printed=false;
    if(debug_printed)
    {
      int tldx = -1, tsdx = -1;
      float tlpt=-1, tspt=-1;
      for (int j = 0; j < nJetsTruth ; j++){
        double pt = static_cast<double>(jet_truth_pt[j]);
        double eta = jet_truth_eta[j];
        double en = pt * std::cosh(eta);
        if(en > tlpt) {
          tsdx = tldx; tldx = j;
          tspt = tlpt; tlpt = en;
        } else if(en > tspt) {
          tsdx = j;
          tspt = en;
        }        
      }

      auto wrapDphi = [](float p1, float p2) -> float {
        float d = std::abs(p1 -p2);
        if (d > M_PI) d = 2*M_PI - d;
        return d;
      };
      const bool hasSubReco  = (sdx  >= 0);
      const bool hasSubTruth = (tsdx >= 0);

      if(rldx != ldx){std::cout << "smth is wrong....." << std::endl; return;}

      std::cout << "===== sample " << kSampleName[sample] << " | No reco vz found | reco pt_calib > 50 GeV =====" << std::endl;
      std::cout << "  truth vz: " << truthvz << " cm" << std::endl;
      std::cout << "  reco pt calib  : leading=" << jet_reco_pt_calib[ldx]              << "  subleading=" << (hasSubReco  ? jet_reco_pt_calib[sdx]                : -999) << std::endl;
      std::cout << "  reco pt        : leading=" << jet_reco_pt[ldx]             << "  subleading=" << (hasSubReco  ? jet_reco_pt[sdx]               : -999) << std::endl;
      std::cout << "  reco energy    : leading=" << jet_reco_e[ldx]  << "  subleading=" << (hasSubReco  ? jet_reco_e[sdx]   : -999) << std::endl;
      std::cout << "  reco eta       : leading=" << jet_reco_eta[ldx]<< "  subleading=" << (hasSubReco  ? jet_reco_eta[sdx]: -999) << "  |deta|=" << (hasSubReco  ? std::abs(jet_reco_eta[ldx] - jet_reco_eta[sdx])        : -999) << std::endl;
      std::cout << "  reco phi       : leading=" << jet_reco_phi[ldx]<< "  subleading=" << (hasSubReco  ? jet_reco_phi[sdx]: -999) << "  dphi="   << (hasSubReco  ? wrapDphi(jet_reco_phi[ldx], jet_reco_phi[sdx])          : -999) << std::endl;
      std::cout << "  truth energy   : leading=" << tlpt             << "  subleading=" << (hasSubTruth ? tspt               : -999) << std::endl;
      std::cout << "  truth pt       : leading=" << jet_truth_pt[tldx]             << "  subleading=" << (hasSubTruth ? jet_truth_pt[tsdx]               : -999) << std::endl;
      std::cout << "  truth eta      : leading=" << jet_truth_eta[tldx] << "  subleading=" << (hasSubTruth ? jet_truth_eta[tsdx]: -999) << "  |deta|=" << (hasSubTruth ? std::abs(jet_truth_eta[tldx] - jet_truth_eta[tsdx]) : -999) << std::endl;
      std::cout << "  truth phi      : leading=" << jet_truth_phi[tldx] << "  subleading=" << (hasSubTruth ? jet_truth_phi[tsdx]: -999) << "  dphi="   << (hasSubTruth ? wrapDphi(jet_truth_phi[tldx], jet_truth_phi[tsdx])  : -999) << std::endl;
      std::cout << std::endl;
    }
  }

  fin->Close();

  TFile* fout = TFile::Open(Form("spectraQA_worker%d.root", worker), "RECREATE");
  if (!fout || fout->IsZombie()) { _exit(1); }
  for (int iv = 0; iv < kNSelections; ++iv) {
    for (int ic = 0; ic < kNConfigs; ++ic)
      for (int is = 0; is <= kNSamples; ++is)
        h[iv][ic][is]->Write();
    for (int ic = 0; ic < kNRawConfigs; ++ic)
      for (int is = 0; is <= kNSamples; ++is)
        hraw[iv][ic][is]->Write();
    for (int is = 0; is <= kNSamples; ++is) {
      h_vzInvalid[iv][is]->Write();
      h_vzValid  [iv][is]->Write();
    }
    for (int is = 0; is <= kNSamples; ++is) {
      h_vzInvalid_emfrac[iv][is]->Write();
      h_vzValid_emfrac  [iv][is]->Write();
      h_vzAll_emfrac    [iv][is]->Write();
      h_emfrac09_1p5    [iv][is]->Write();
    }
    h_ptRatio[iv]           ->Write();
    h_ptRatio_invalid[iv]   ->Write();
    h_ptRatio_lo[iv]        ->Write();
    h_ptRatio_invalid_lo[iv]->Write();
    h_vz_default[iv]->Write();
    h_vz[iv]        ->Write();
    h_vzDiff[iv]    ->Write();
    h_deta[iv]      ->Write();
    h_dphi[iv]      ->Write();
    h_dR[iv]        ->Write();
    h_emfrac[iv]    ->Write();
    h_emfrac_lo[iv]      ->Write();
    h_emfrac_alljet_hi[iv]->Write();
    h_emfrac_alljet_lo[iv]->Write();
    h_emfrac_alljet_novz_hi[iv]->Write();
    h_emfrac_alljet_novz_lo[iv]->Write();
    h_emfrac_alljet_hi_jet30[iv]->Write();
    h_emfrac_alljet_lo_jet30[iv]->Write();
    h_emfrac_alljet_novz_hi_jet30[iv]->Write();
    h_emfrac_alljet_novz_lo_jet30[iv]->Write();
    h_emfrac_alljet_hi_jet40[iv]->Write();
    h_emfrac_alljet_lo_jet40[iv]->Write();
    h_emfrac_alljet_novz_hi_jet40[iv]->Write();
    h_emfrac_alljet_novz_lo_jet40[iv]->Write();
    h_calibRaw_valid[iv]     ->Write();
    h_calibRaw_invalid[iv]   ->Write();
    h_calibRaw_valid_lo[iv]  ->Write();
    h_calibRaw_invalid_lo[iv]->Write();
    h_count[iv]   ->SetBinContent(1, static_cast<double>(nSelected[iv]));
    h_anyCount[iv]->SetBinContent(1, static_cast<double>(nAnyPt50[iv]));
    h_count[iv]   ->Write();
    h_anyCount[iv]->Write();
  }
  h_vzInvalid_nocut_jet20->Write();
  h_vzValid_nocut_jet20  ->Write();
  h_vzInvalid_nocut_emfrac09_jet20->Write();
  h_vzValid_nocut_emfrac09_jet20  ->Write();
  h_ptFrac_nocut_valid_hi  ->Write();
  h_ptFrac_nocut_invalid_hi->Write();
  h_ptFrac_nocut_valid_lo  ->Write();
  h_ptFrac_nocut_invalid_lo->Write();
  fout->Close();

  _exit(0);
}

// -------------------------------------------------------------------------
void make_spectraQA(int nworkers = 8)
{
  // Get total entries
  TFile* ftmp = TFile::Open("../../../TTrees/ppMC/outree_skimjet_inclusive_jet_merged_notrim.root", "READ");
  if (!ftmp || ftmp->IsZombie()) { std::cerr << "Cannot open input tree\n"; return; }
  TTree* ttmp = static_cast<TTree*>(ftmp->Get("tree"));
  if (!ttmp) { std::cerr << "Cannot find tree\n"; ftmp->Close(); return; }
  const Long64_t nentries = ttmp->GetEntries();
  ftmp->Close();

  std::cout << "make_spectraQA: " << nentries << " entries, " << nworkers << " workers\n";

  const Long64_t chunk = (nentries + nworkers - 1) / nworkers;

  std::vector<pid_t> pids;
  for (int w = 0; w < nworkers; ++w) {
    const Long64_t start = w * chunk;
    const Long64_t end   = std::min(nentries, start + chunk);
    if (start >= nentries) break;
    const pid_t pid = fork();
    if (pid == 0) {
      run_worker(w, start, end);
      _exit(0);
    } else if (pid < 0) {
      std::cerr << "Fork failed for worker " << w << "\n";
    } else {
      pids.push_back(pid);
    }
  }

  bool all_ok = true;
  for (pid_t pid : pids) {
    int status = 0;
    waitpid(pid, &status, 0);
    if (!WIFEXITED(status) || WEXITSTATUS(status) != 0) {
      std::cerr << "Worker pid " << pid << " failed\n";
      all_ok = false;
    }
  }
  if (!all_ok) { std::cerr << "Some workers failed, aborting merge\n"; return; }

  // Merge worker files
  TH1D* merged[kNSelections][kNConfigs][kNSamples + 1];
  TH1D* mergedRaw[kNSelections][kNRawConfigs][kNSamples + 1];
  TH1D* mergedInvalid[kNSelections][kNSamples + 1];
  TH1D* mergedValid  [kNSelections][kNSamples + 1];
  TH1D* mergedInvalidEmfrac[kNSelections][kNSamples + 1];
  TH1D* mergedValidEmfrac  [kNSelections][kNSamples + 1];
  TH1D* mergedAllEmfrac    [kNSelections][kNSamples + 1];
  TH1D* mergedEmfrac09_1p5 [kNSelections][kNSamples + 1];
  TH1D* mergedPtRatio[kNSelections]          = {nullptr};
  TH1D* mergedPtRatioInvalid[kNSelections]   = {nullptr};
  TH1D* mergedPtRatioLo[kNSelections]        = {nullptr};
  TH1D* mergedPtRatioInvalidLo[kNSelections] = {nullptr};
  TH1D* mergedVzDefault[kNSelections]        = {nullptr};
  TH1D* mergedVz[kNSelections]               = {nullptr};
  TH1D* mergedVzDiff[kNSelections]           = {nullptr};
  TH1D* mergedDeta[kNSelections]             = {nullptr};
  TH1D* mergedDphi[kNSelections]             = {nullptr};
  TH1D* mergedDR[kNSelections]               = {nullptr};
  TH1D* mergedEmfrac[kNSelections]           = {nullptr};
  TH1D* mergedEmfracLo[kNSelections]         = {nullptr};
  TH1D* mergedEmfracAlljetHi[kNSelections]   = {nullptr};
  TH1D* mergedEmfracAlljetLo[kNSelections]   = {nullptr};
  TH1D* mergedEmfracAlljetNovzHi[kNSelections] = {nullptr};
  TH1D* mergedEmfracAlljetNovzLo[kNSelections] = {nullptr};
  TH1D* mergedEmfracAlljetHiJet30[kNSelections]    = {nullptr};
  TH1D* mergedEmfracAlljetLoJet30[kNSelections]    = {nullptr};
  TH1D* mergedEmfracAlljetNovzHiJet30[kNSelections] = {nullptr};
  TH1D* mergedEmfracAlljetNovzLoJet30[kNSelections] = {nullptr};
  TH1D* mergedEmfracAlljetHiJet40[kNSelections]    = {nullptr};
  TH1D* mergedEmfracAlljetLoJet40[kNSelections]    = {nullptr};
  TH1D* mergedEmfracAlljetNovzHiJet40[kNSelections] = {nullptr};
  TH1D* mergedEmfracAlljetNovzLoJet40[kNSelections] = {nullptr};
  TH1D* mergedCalibRawValid[kNSelections]      = {nullptr};
  TH1D* mergedCalibRawInvalid[kNSelections]    = {nullptr};
  TH1D* mergedCalibRawValidLo[kNSelections]    = {nullptr};
  TH1D* mergedCalibRawInvalidLo[kNSelections]  = {nullptr};
  TH1D* mergedCount[kNSelections]    = {nullptr};
  TH1D* mergedAnyCount[kNSelections] = {nullptr};
  TH1D* mergedVzInvalidNocutJet20 = nullptr;
  TH1D* mergedVzValidNocutJet20   = nullptr;
  TH1D* mergedVzInvalidNocutEmfrac09Jet20 = nullptr;
  TH1D* mergedVzValidNocutEmfrac09Jet20   = nullptr;
  TH1D* mergedPtFracNocutValidHi   = nullptr;
  TH1D* mergedPtFracNocutInvalidHi = nullptr;
  TH1D* mergedPtFracNocutValidLo   = nullptr;
  TH1D* mergedPtFracNocutInvalidLo = nullptr;
  for (int iv = 0; iv < kNSelections; ++iv) {
    for (int ic = 0; ic < kNConfigs; ++ic)
      for (int is = 0; is <= kNSamples; ++is)
        merged[iv][ic][is] = nullptr;
    for (int ic = 0; ic < kNRawConfigs; ++ic)
      for (int is = 0; is <= kNSamples; ++is)
        mergedRaw[iv][ic][is] = nullptr;
    for (int is = 0; is <= kNSamples; ++is) {
      mergedInvalid[iv][is] = mergedValid[iv][is] = nullptr;
      mergedInvalidEmfrac[iv][is] = mergedValidEmfrac[iv][is] = mergedAllEmfrac[iv][is] = mergedEmfrac09_1p5[iv][is] = nullptr;
    }
  }

  for (int w = 0; w < (int)pids.size(); ++w) {
    TFile* fw = TFile::Open(Form("spectraQA_worker%d.root", w), "READ");
    for (int iv = 0; iv < kNSelections; ++iv) {
      for (int ic = 0; ic < kNConfigs; ++ic)
        for (int is = 0; is <= kNSamples; ++is) {
          const char* hname = Form("h_%s%s_%s", kSelections[iv].histTag, kConfigs[ic].tag, kSampleName[is]);
          TH1D* h = static_cast<TH1D*>(fw->Get(hname));
          if (!merged[iv][ic][is]) {
            merged[iv][ic][is] = static_cast<TH1D*>(h->Clone(hname));
            merged[iv][ic][is]->SetDirectory(nullptr);
          } else {
            merged[iv][ic][is]->Add(h);
          }
        }
      for (int ic = 0; ic < kNRawConfigs; ++ic)
        for (int is = 0; is <= kNSamples; ++is) {
          const char* rname = Form("h_%s%s_raw_%s", kSelections[iv].histTag, kRawConfigs[ic].tag, kSampleName[is]);
          TH1D* hr = static_cast<TH1D*>(fw->Get(rname));
          if (!mergedRaw[iv][ic][is]) {
            mergedRaw[iv][ic][is] = static_cast<TH1D*>(hr->Clone(rname));
            mergedRaw[iv][ic][is]->SetDirectory(nullptr);
          } else {
            mergedRaw[iv][ic][is]->Add(hr);
          }
        }
    }

    auto merge1 = [&](TH1D*& dest, const char* hname) {
      TH1D* h = static_cast<TH1D*>(fw->Get(hname));
      if (!dest) { dest = static_cast<TH1D*>(h->Clone(hname)); dest->SetDirectory(nullptr); }
      else dest->Add(h);
    };
    for (int iv = 0; iv < kNSelections; ++iv) {
      for (int is = 0; is <= kNSamples; ++is) {
        merge1(mergedInvalid[iv][is], Form("h_%s0mrad_vzInvalid_noTrim_%s", kSelections[iv].histTag, kSampleName[is]));
        merge1(mergedValid  [iv][is], Form("h_%s0mrad_vzValid_noTrim_%s",   kSelections[iv].histTag, kSampleName[is]));
        merge1(mergedInvalidEmfrac[iv][is], Form("h_%s0mrad_vzInvalid_noTrim_emfrac09_%s", kSelections[iv].histTag, kSampleName[is]));
        merge1(mergedValidEmfrac  [iv][is], Form("h_%s0mrad_vzValid_noTrim_emfrac09_%s",   kSelections[iv].histTag, kSampleName[is]));
        merge1(mergedAllEmfrac    [iv][is], Form("h_%s0mrad_noVzCut_noTrim_emfrac09_%s",   kSelections[iv].histTag, kSampleName[is]));
        merge1(mergedEmfrac09_1p5 [iv][is], Form("h_%s1p5mrad_noVzCut_noTrim_emfrac09_%s", kSelections[iv].histTag, kSampleName[is]));
      }
      merge1(mergedPtRatio[iv],          Form("h_%sjet20_ptRatio", kSelections[iv].histTag));
      merge1(mergedPtRatioInvalid[iv],   Form("h_%sjet20_ptRatio_invalid", kSelections[iv].histTag));
      merge1(mergedPtRatioLo[iv],        Form("h_%sjet20_ptRatio_lo", kSelections[iv].histTag));
      merge1(mergedPtRatioInvalidLo[iv], Form("h_%sjet20_ptRatio_invalid_lo", kSelections[iv].histTag));
      merge1(mergedVzDefault[iv], Form("h_%sjet20_vz_default", kSelections[iv].histTag));
      merge1(mergedVz[iv],        Form("h_%sjet20_vz", kSelections[iv].histTag));
      merge1(mergedVzDiff[iv],    Form("h_%sjet20_vzDiff", kSelections[iv].histTag));
      merge1(mergedDeta[iv],      Form("h_%sjet20_deta", kSelections[iv].histTag));
      merge1(mergedDphi[iv],      Form("h_%sjet20_dphi", kSelections[iv].histTag));
      merge1(mergedDR[iv],        Form("h_%sjet20_dR", kSelections[iv].histTag));
      merge1(mergedEmfrac[iv],    Form("h_%sjet20_emfrac", kSelections[iv].histTag));
      merge1(mergedEmfracLo[iv],       Form("h_%sjet20_emfrac_lo", kSelections[iv].histTag));
      merge1(mergedEmfracAlljetHi[iv], Form("h_%sjet20_emfrac_alljet_hi", kSelections[iv].histTag));
      merge1(mergedEmfracAlljetLo[iv], Form("h_%sjet20_emfrac_alljet_lo", kSelections[iv].histTag));
      merge1(mergedEmfracAlljetNovzHi[iv], Form("h_%sjet20_emfrac_alljet_novz_hi", kSelections[iv].histTag));
      merge1(mergedEmfracAlljetNovzLo[iv], Form("h_%sjet20_emfrac_alljet_novz_lo", kSelections[iv].histTag));
      merge1(mergedEmfracAlljetHiJet30[iv],    Form("h_%sjet30_emfrac_alljet_hi",       kSelections[iv].histTag));
      merge1(mergedEmfracAlljetLoJet30[iv],    Form("h_%sjet30_emfrac_alljet_lo",       kSelections[iv].histTag));
      merge1(mergedEmfracAlljetNovzHiJet30[iv],Form("h_%sjet30_emfrac_alljet_novz_hi",  kSelections[iv].histTag));
      merge1(mergedEmfracAlljetNovzLoJet30[iv],Form("h_%sjet30_emfrac_alljet_novz_lo",  kSelections[iv].histTag));
      merge1(mergedEmfracAlljetHiJet40[iv],    Form("h_%sjet40_emfrac_alljet_hi",       kSelections[iv].histTag));
      merge1(mergedEmfracAlljetLoJet40[iv],    Form("h_%sjet40_emfrac_alljet_lo",       kSelections[iv].histTag));
      merge1(mergedEmfracAlljetNovzHiJet40[iv],Form("h_%sjet40_emfrac_alljet_novz_hi",  kSelections[iv].histTag));
      merge1(mergedEmfracAlljetNovzLoJet40[iv],Form("h_%sjet40_emfrac_alljet_novz_lo",  kSelections[iv].histTag));
      merge1(mergedCalibRawValid[iv],     Form("h_%sjet20_calibRaw_valid", kSelections[iv].histTag));
      merge1(mergedCalibRawInvalid[iv],   Form("h_%sjet20_calibRaw_invalid", kSelections[iv].histTag));
      merge1(mergedCalibRawValidLo[iv],   Form("h_%sjet20_calibRaw_valid_lo", kSelections[iv].histTag));
      merge1(mergedCalibRawInvalidLo[iv], Form("h_%sjet20_calibRaw_invalid_lo", kSelections[iv].histTag));
      merge1(mergedCount[iv],    Form("h_%sjet20_count", kSelections[iv].histTag));
      merge1(mergedAnyCount[iv], Form("h_%sjet20_anyCount", kSelections[iv].histTag));
    }
    merge1(mergedVzInvalidNocutJet20, "h_jet20_vzInvalid_nocut");
    merge1(mergedVzValidNocutJet20,   "h_jet20_vzValid_nocut");
    merge1(mergedVzInvalidNocutEmfrac09Jet20, "h_jet20_vzInvalid_nocut_emfrac09");
    merge1(mergedVzValidNocutEmfrac09Jet20,   "h_jet20_vzValid_nocut_emfrac09");
    merge1(mergedPtFracNocutValidHi,   "h_jet20_ptFrac_nocut_valid_hi");
    merge1(mergedPtFracNocutInvalidHi, "h_jet20_ptFrac_nocut_invalid_hi");
    merge1(mergedPtFracNocutValidLo,   "h_jet20_ptFrac_nocut_valid_lo");
    merge1(mergedPtFracNocutInvalidLo, "h_jet20_ptFrac_nocut_invalid_lo");
    fw->Close();
    gSystem->Unlink(Form("spectraQA_worker%d.root", w));
  }

  TFile* fout = TFile::Open("spectraQA_hists.root", "RECREATE");
  if (!fout || fout->IsZombie()) { std::cerr << "Cannot create spectraQA_hists.root\n"; return; }
  for (int iv = 0; iv < kNSelections; ++iv) {
    for (int ic = 0; ic < kNConfigs; ++ic)
      for (int is = 0; is <= kNSamples; ++is)
        merged[iv][ic][is]->Write();
    for (int ic = 0; ic < kNRawConfigs; ++ic)
      for (int is = 0; is <= kNSamples; ++is)
        mergedRaw[iv][ic][is]->Write();
    for (int is = 0; is <= kNSamples; ++is) {
      mergedInvalid[iv][is]->Write();
      mergedValid  [iv][is]->Write();
    }
    for (int is = 0; is <= kNSamples; ++is) {
      mergedInvalidEmfrac[iv][is]->Write();
      mergedValidEmfrac  [iv][is]->Write();
      mergedAllEmfrac    [iv][is]->Write();
      mergedEmfrac09_1p5 [iv][is]->Write();
    }
    mergedPtRatio[iv]         ->Write();
    mergedPtRatioInvalid[iv]  ->Write();
    mergedPtRatioLo[iv]       ->Write();
    mergedPtRatioInvalidLo[iv]->Write();
    mergedVzDefault[iv]->Write();
    mergedVz[iv]       ->Write();
    mergedVzDiff[iv]   ->Write();
    mergedDeta[iv]     ->Write();
    mergedDphi[iv]     ->Write();
    mergedDR[iv]       ->Write();
    mergedEmfrac[iv]   ->Write();
    mergedEmfracLo[iv]      ->Write();
    mergedEmfracAlljetHi[iv]->Write();
    mergedEmfracAlljetLo[iv]->Write();
    mergedEmfracAlljetNovzHi[iv]->Write();
    mergedEmfracAlljetNovzLo[iv]->Write();
    mergedEmfracAlljetHiJet30[iv]->Write();
    mergedEmfracAlljetLoJet30[iv]->Write();
    mergedEmfracAlljetNovzHiJet30[iv]->Write();
    mergedEmfracAlljetNovzLoJet30[iv]->Write();
    mergedEmfracAlljetHiJet40[iv]->Write();
    mergedEmfracAlljetLoJet40[iv]->Write();
    mergedEmfracAlljetNovzHiJet40[iv]->Write();
    mergedEmfracAlljetNovzLoJet40[iv]->Write();
    mergedCalibRawValid[iv]     ->Write();
    mergedCalibRawInvalid[iv]   ->Write();
    mergedCalibRawValidLo[iv]   ->Write();
    mergedCalibRawInvalidLo[iv] ->Write();
    mergedCount[iv]   ->Write();
    mergedAnyCount[iv]->Write();
  }
  mergedVzInvalidNocutJet20->Write();
  mergedVzValidNocutJet20  ->Write();
  mergedVzInvalidNocutEmfrac09Jet20->Write();
  mergedVzValidNocutEmfrac09Jet20  ->Write();
  mergedPtFracNocutValidHi  ->Write();
  mergedPtFracNocutInvalidHi->Write();
  mergedPtFracNocutValidLo  ->Write();
  mergedPtFracNocutInvalidLo->Write();
  fout->Close();

  std::cout << "make_spectraQA: done -> spectraQA_hists.root\n";
  for (int iv = 0; iv < kNSelections; ++iv) {
    const Long64_t nLead = static_cast<Long64_t>(mergedCount[iv]->GetBinContent(1));
    const Long64_t nAny  = static_cast<Long64_t>(mergedAnyCount[iv]->GetBinContent(1));
    std::cout << "make_spectraQA: " << kSelections[iv].tag << " jet20 valid-vz, any jet calib-pT>50:         " << nAny  << "\n";
    std::cout << "make_spectraQA: " << kSelections[iv].tag << " jet20 valid-vz, leading-by-energy pT>50 too: " << nLead << "  ("
              << (nAny > 0 ? 100.0*nLead/nAny : 0.0) << "%)\n";
  }
}
