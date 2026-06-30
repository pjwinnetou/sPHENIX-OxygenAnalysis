#include <cmath>
#include <iostream>
#include <memory>

#include "TFile.h"
#include "TF1.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TProfile.h"
#include "TSystem.h"
#include "TTree.h"

#include "../Headers/basicplotutils.h"
#include "../Headers/analysiscuts.h"
#include "../Headers/caloetreweight.h"
#include "../Headers/jersmear.h"
#include "../Headers/truth_sumet_weight.h"

namespace
{
  constexpr int kMaxJets = 10000;
  constexpr int kNCentSel = nCentBins + 1;
  constexpr int kCentAll = nCentBins;
  constexpr int kNUELayers = 4;
  constexpr double kCaloEtMax = 400;
  constexpr double kMbdChargeMax = kAnalysisMbdChargeSumMax;
  constexpr double kUEMin = -5.0;
  constexpr int nCaloEtBins = 50;
  constexpr int nMbdChargeBins = 50;

  const char* cent_name(int ic)
  {
    return (ic == kCentAll) ? "all" : Form("cent%d", ic);
  }

  int cent_index(int centbin)
  {
    if (centbin >= 0 && centbin < nCentBins) return centbin;
    if (centbin >= 0 && centbin < 80) return centbin / 20;
    return -1;
  }

  struct HistSet
  {
    TH2D* h_total[kNUELayers][kNCentSel] = {};
    TH2D* h_mbd[kNUELayers][kNCentSel] = {};
    TH1D* h_totalcalo_qa = nullptr;
    TProfile* p_total[kNUELayers][kNCentSel] = {};
    TProfile* p_mbd[kNUELayers][kNCentSel] = {};
    TProfile* p_pt[kNCentSel] = {};
    TH2D* h2_pt[kNCentSel] = {};  // (jet pT, UE_total) for 1D projections per pT bin
  };

  const char* layer_name(int il)
  {
    static const char* names[kNUELayers] = {"emcal", "ihcal", "ohcal", "total"};
    return names[il];
  }

  const char* layer_title(int il)
  {
    static const char* titles[kNUELayers] = {"EMCal", "IHCal", "OHCal", "Total"};
    return titles[il];
  }

  double ue_ymax(int il)
  {
    static const double ymax[kNUELayers] = {20.0, 20.0, 20.0, 20.0};
    return ymax[il];
  }

  void book(HistSet& hs, const char* sample)
  {
    hs.h_totalcalo_qa = new TH1D(Form("h_%s_totalcaloet_qa", sample), "",
                                 nCaloEtBins, 0, kCaloEtMax);
    hs.h_totalcalo_qa->GetXaxis()->SetTitle("#Sigma E_{T}^{calo} [GeV]");
    hs.h_totalcalo_qa->GetYaxis()->SetTitle("Events");
    hs.h_totalcalo_qa->Sumw2();

    for (int il = 0; il < kNUELayers; ++il) {
      for (int ic = 0; ic < kNCentSel; ++ic) {
        const char* lname = layer_name(il);
        const char* cname = cent_name(ic);

        hs.h_total[il][ic] = new TH2D(Form("h2_%s_%s_vs_caloet_%s", sample, lname, cname), "",nCaloEtBins, 0, kCaloEtMax, 150, kUEMin, ue_ymax(il));
        hs.h_total[il][ic]->GetXaxis()->SetTitle("#Sigma E_{T}^{calo} [GeV]");
        hs.h_total[il][ic]->GetYaxis()->SetTitle(Form("UE_{%s} [GeV]", layer_title(il)));
        hs.h_total[il][ic]->Sumw2();

        hs.h_mbd[il][ic] = new TH2D(Form("h2_%s_%s_vs_mbdcharge_%s", sample, lname, cname), "",nMbdChargeBins, 0, kMbdChargeMax, 150, kUEMin, ue_ymax(il));
        hs.h_mbd[il][ic]->GetXaxis()->SetTitle("MBD charge sum");
        hs.h_mbd[il][ic]->GetYaxis()->SetTitle(Form("UE_{%s} [GeV]", layer_title(il)));
        hs.h_mbd[il][ic]->Sumw2();

        hs.p_total[il][ic] = new TProfile(Form("p_%s_%s_vs_caloet_%s", sample, lname, cname), "",nCaloEtBins, 0, kCaloEtMax, kUEMin, ue_ymax(il), "s");
        hs.p_total[il][ic]->GetXaxis()->SetTitle("#Sigma E_{T}^{calo} [GeV]");
        hs.p_total[il][ic]->GetYaxis()->SetTitle(Form("<UE_{%s}> [GeV]", layer_title(il)));

        hs.p_mbd[il][ic] = new TProfile(Form("p_%s_%s_vs_mbdcharge_%s", sample, lname, cname), "",nMbdChargeBins, 0, kMbdChargeMax, kUEMin, ue_ymax(il), "s");
        hs.p_mbd[il][ic]->GetXaxis()->SetTitle("MBD charge sum");
        hs.p_mbd[il][ic]->GetYaxis()->SetTitle(Form("<UE_{%s}> [GeV]", layer_title(il)));
      }
    }
    for (int ic = 0; ic < kNCentSel; ++ic) {
      const char* cname = cent_name(ic);
      hs.p_pt[ic] = new TProfile(Form("p_%s_total_vs_pt_%s", sample, cname), "",
                                 n_ptbinjet_jettrig_calib, ptbinjet_calib_jettrig,
                                 kUEMin, 60., "s");
      hs.p_pt[ic]->GetXaxis()->SetTitle("p_{T}^{jet,calib} [GeV]");
      hs.p_pt[ic]->GetYaxis()->SetTitle("<UE_{total}> [GeV]");

      hs.h2_pt[ic] = new TH2D(Form("h2_%s_total_vs_pt_%s", sample, cname), "",
                               n_ptbinjet_jettrig_calib, ptbinjet_calib_jettrig,
                               68, kUEMin, 20.);
      hs.h2_pt[ic]->GetXaxis()->SetTitle("p_{T}^{jet,calib} [GeV]");
      hs.h2_pt[ic]->GetYaxis()->SetTitle("UE_{total} [GeV]");
      hs.h2_pt[ic]->Sumw2();
    }
  }

  std::unique_ptr<TF1> load_timing_shift_fit(bool isMB)
  {
    const char* trigger_str = isMB ? "MB" : "jet12";
    std::unique_ptr<TFile> fin(TFile::Open(Form("../EmfracTimingShift/subjet_emcalfrac_timing_correction_dijet1_%s.root",
                                                trigger_str), "READ"));
    if (!fin || fin->IsZombie()) return nullptr;

    TF1* fit = static_cast<TF1*>(fin->Get("f_timing_shift_dijet1"));
    if (!fit) return nullptr;

    return std::unique_ptr<TF1>(static_cast<TF1*>(fit->Clone("f_timing_shift_dijet1_ue")));
  }

  void fill_one(HistSet& hs, int ic, double totalcalo, double mbd, const double ue[kNUELayers], double weight)
  {
    if (ic < 0 || ic >= kNCentSel) return;
    for (int il = 0; il < kNUELayers; ++il) {
      if (!std::isfinite(ue[il])) continue;
      hs.h_total[il][ic]->Fill(totalcalo, ue[il], weight);
      hs.h_mbd[il][ic]->Fill(mbd, ue[il], weight);
      hs.p_total[il][ic]->Fill(totalcalo, ue[il], weight);
      hs.p_mbd[il][ic]->Fill(mbd, ue[il], weight);
    }
  }

  void write(HistSet& hs)
  {
    hs.h_totalcalo_qa->Write();
    for (int il = 0; il < kNUELayers; ++il) {
      for (int ic = 0; ic < kNCentSel; ++ic) {
        hs.h_total[il][ic]->Write();
        hs.h_mbd[il][ic]->Write();
        hs.p_total[il][ic]->Write();
        hs.p_mbd[il][ic]->Write();
      }
    }
    for (int ic = 0; ic < kNCentSel; ++ic) {
      hs.p_pt[ic]->Write();
      hs.h2_pt[ic]->Write();
    }
  }

  void fill_data(const char* path, HistSet& hs, bool apply_dijet_cut,
                 bool apply_emcal_frac_cut = false,
                 bool apply_timing_shift_correction = true)
  {
    TFile* f = TFile::Open(path, "READ");
    if (!f || f->IsZombie()) {
      std::cerr << "Cannot open data input: " << path << std::endl;
      return;
    }
    TTree* t = static_cast<TTree*>(f->Get("tree"));
    if (!t) {
      std::cerr << "Cannot find tree in data input: " << path << std::endl;
      f->Close();
      return;
    }

    Int_t centbin = 0;
    Short_t nJetsSub = 0;
    Float_t totalcalo_et = 0;
    Float_t mbd_charge_sum = 0;
    Float_t vz = 0;
    Short_t mbd_nhits_south = 0;
    Short_t mbd_nhits_north = 0;
    Float_t jet_sub_UE_emcal[kMaxJets] = {};
    Float_t jet_sub_UE_ihcal[kMaxJets] = {};
    Float_t jet_sub_UE_ohcal[kMaxJets] = {};
    Float_t jet_sub_calib_pt[kMaxJets] = {};
    Float_t jet_sub_calib_eta[kMaxJets] = {};
    Float_t jet_sub_mbd_time[kMaxJets] = {};
    Float_t jet_sub_emcalfrac[kMaxJets] = {};
    Bool_t isdijet = false;

    t->SetBranchStatus("*", 0);
    t->SetBranchStatus("centbin", 1);
    t->SetBranchStatus("vz", 1);
    t->SetBranchStatus("mbd_nhits_south", 1);
    t->SetBranchStatus("mbd_nhits_north", 1);
    t->SetBranchStatus("totalcalo_et", 1);
    t->SetBranchStatus("mbd_charge_sum", 1);
    t->SetBranchStatus("nJetsSub", 1);
    t->SetBranchStatus("jet_sub_UE_emcal", 1);
    t->SetBranchStatus("jet_sub_UE_ihcal", 1);
    t->SetBranchStatus("jet_sub_UE_ohcal", 1);
    t->SetBranchStatus("jet_sub_calib_pt", 1);
    t->SetBranchStatus("jet_sub_calib_eta", 1);
    if (apply_timing_shift_correction) t->SetBranchStatus("jet_sub_mbd_time", 1);
    if (t->GetBranch("isdijet")) t->SetBranchStatus("isdijet", 1);
    if ((apply_emcal_frac_cut || apply_timing_shift_correction) && t->GetBranch("jet_sub_emcalfrac")) {
      t->SetBranchStatus("jet_sub_emcalfrac", 1);
    }

    t->SetBranchAddress("centbin", &centbin);
    t->SetBranchAddress("vz", &vz);
    t->SetBranchAddress("mbd_nhits_south", &mbd_nhits_south);
    t->SetBranchAddress("mbd_nhits_north", &mbd_nhits_north);
    t->SetBranchAddress("totalcalo_et", &totalcalo_et);
    t->SetBranchAddress("mbd_charge_sum", &mbd_charge_sum);
    t->SetBranchAddress("nJetsSub", &nJetsSub);
    t->SetBranchAddress("jet_sub_UE_emcal", jet_sub_UE_emcal);
    t->SetBranchAddress("jet_sub_UE_ihcal", jet_sub_UE_ihcal);
    t->SetBranchAddress("jet_sub_UE_ohcal", jet_sub_UE_ohcal);
    t->SetBranchAddress("jet_sub_calib_pt", jet_sub_calib_pt);
    t->SetBranchAddress("jet_sub_calib_eta", jet_sub_calib_eta);
    if (apply_timing_shift_correction) t->SetBranchAddress("jet_sub_mbd_time", jet_sub_mbd_time);
    if (t->GetBranch("isdijet")) t->SetBranchAddress("isdijet", &isdijet);
    if ((apply_emcal_frac_cut || apply_timing_shift_correction) && t->GetBranch("jet_sub_emcalfrac")) {
      t->SetBranchAddress("jet_sub_emcalfrac", jet_sub_emcalfrac);
    }

    std::unique_ptr<TF1> f_timing_shift;
    if (apply_timing_shift_correction) {
      f_timing_shift = load_timing_shift_fit(false);
      if (!f_timing_shift) {
        std::cerr << "Cannot load timing-shift correction fit for UE data histograms." << std::endl;
        f->Close();
        return;
      }
    }

    const Long64_t nentries = t->GetEntries();
    for (Long64_t i = 0; i < nentries; ++i) {
      t->GetEntry(i);
      if (i % 500000 == 0) std::cout << "data " << i << " / " << nentries << std::endl;
      if (!PassAnalysisEventCut(vz, mbd_nhits_south, mbd_nhits_north, mbd_charge_sum)) continue;
      if (apply_dijet_cut && !isdijet) continue;
      if (mbd_charge_sum > 200) continue;
      const int ic = FindCentBin(mbd_charge_sum);
      const int nj = nJetsSub;
      bool has_selected_jet = false;
      for (int j = 0; j < nj; ++j) {
        const double jet_sub_calib_pt_corr = ApplyOOInSituJESCorrection(jet_sub_calib_pt[j]);
        if (jet_sub_calib_pt_corr <= 19) continue;
        if (std::abs(jet_sub_calib_eta[j]) >= 0.7) continue;
        if (apply_emcal_frac_cut && !PassJetEmcalMinFractionCut(jet_sub_emcalfrac[j])) continue;
        if (apply_timing_shift_correction) {
          const double corrected_subjet_mbd_time =
              jet_sub_mbd_time[j] - f_timing_shift->Eval(jet_sub_emcalfrac[j]);
          if (std::abs(corrected_subjet_mbd_time) >= kSubJetMbdTimeCut) continue;
        }
        if (!has_selected_jet) {
          hs.h_totalcalo_qa->Fill(totalcalo_et, 1.0);
          has_selected_jet = true;
        }
        const double ue[kNUELayers] = {
            jet_sub_UE_emcal[j],
            jet_sub_UE_ihcal[j],
            jet_sub_UE_ohcal[j],
            jet_sub_UE_emcal[j] + jet_sub_UE_ihcal[j] + jet_sub_UE_ohcal[j]
        };
        fill_one(hs, kCentAll, totalcalo_et, mbd_charge_sum, ue, 1.0);
        fill_one(hs, ic, totalcalo_et, mbd_charge_sum, ue, 1.0);
        if (std::isfinite(ue[3])) {
          hs.p_pt[kCentAll]->Fill(jet_sub_calib_pt_corr, ue[3], 1.0);
          hs.h2_pt[kCentAll]->Fill(jet_sub_calib_pt_corr, ue[3], 1.0);
          if (ic >= 0) {
            hs.p_pt[ic]->Fill(jet_sub_calib_pt_corr, ue[3], 1.0);
            hs.h2_pt[ic]->Fill(jet_sub_calib_pt_corr, ue[3], 1.0);
          }
        }
      }
    }

    f->Close();
  }

  void fill_mc(const char* path, HistSet& hs, bool apply_dijet_cut, bool apply_emcal_frac_cut = false)
  {
    TFile* f = TFile::Open(path, "READ");
    if (!f || f->IsZombie()) {
      std::cerr << "Cannot open MC input: " << path << std::endl;
      return;
    }
    TTree* t = static_cast<TTree*>(f->Get("tree"));
    if (!t) {
      std::cerr << "Cannot find tree in MC input: " << path << std::endl;
      f->Close();
      return;
    }

    Int_t centbin = 0;
    Int_t nJetsReco = 0;
    Int_t nJetsTruth = 0;
    Float_t totalcalo_et = 0;
    Float_t mbd_charge_sum = 0;
    Double_t weight = 1.0;
    Float_t totaltruth_et = 0;
    Float_t vz = 0;
    Short_t mbd_nhits_south = 0;
    Short_t mbd_nhits_north = 0;
    Float_t jet_UE_emcal[kMaxJets] = {};
    Float_t jet_UE_ihcal[kMaxJets] = {};
    Float_t jet_UE_ohcal[kMaxJets] = {};
    Float_t jet_reco_pt_calib[kMaxJets] = {};
    Float_t jet_reco_eta[kMaxJets] = {};
    Float_t jet_reco_phi[kMaxJets] = {};
    Float_t jet_reco_pt_calib_smeared[kMaxJets] = {};
    Float_t jet_truth_pt[kMaxJets] = {};
    Float_t jet_truth_eta[kMaxJets] = {};
    Float_t jet_truth_phi[kMaxJets] = {};
    Float_t jetfrac_emcal_ue[kMaxJets] = {};
    Bool_t isdijet = false;

    t->SetBranchStatus("*", 0);
    t->SetBranchStatus("centbin", 1);
    t->SetBranchStatus("vz", 1);
    t->SetBranchStatus("mbd_nhits_south", 1);
    t->SetBranchStatus("mbd_nhits_north", 1);
    t->SetBranchStatus("totalcalo_et", 1);
    t->SetBranchStatus("mbd_charge_sum", 1);
    t->SetBranchStatus("weight", 1);
    t->SetBranchStatus("totaltruth_et", 1);
    t->SetBranchStatus("nJetsReco", 1);
    t->SetBranchStatus("jet_UE_emcal", 1);
    t->SetBranchStatus("jet_UE_ihcal", 1);
    t->SetBranchStatus("jet_UE_ohcal", 1);
    t->SetBranchStatus("jet_reco_pt_calib", 1);
    t->SetBranchStatus("jet_reco_eta", 1);
    t->SetBranchStatus("jet_reco_phi", 1);
    t->SetBranchStatus("nJetsTruth", 1);
    t->SetBranchStatus("jet_truth_pt", 1);
    t->SetBranchStatus("jet_truth_eta", 1);
    t->SetBranchStatus("jet_truth_phi", 1);
    if (t->GetBranch("isdijet")) t->SetBranchStatus("isdijet", 1);
    if (apply_emcal_frac_cut && t->GetBranch("jetfrac_emcal")) t->SetBranchStatus("jetfrac_emcal", 1);

    t->SetBranchAddress("centbin", &centbin);
    t->SetBranchAddress("vz", &vz);
    t->SetBranchAddress("mbd_nhits_south", &mbd_nhits_south);
    t->SetBranchAddress("mbd_nhits_north", &mbd_nhits_north);
    t->SetBranchAddress("totalcalo_et", &totalcalo_et);
    t->SetBranchAddress("mbd_charge_sum", &mbd_charge_sum);
    t->SetBranchAddress("weight", &weight);
    t->SetBranchAddress("totaltruth_et", &totaltruth_et);
    t->SetBranchAddress("nJetsReco", &nJetsReco);
    t->SetBranchAddress("jet_UE_emcal", jet_UE_emcal);
    t->SetBranchAddress("jet_UE_ihcal", jet_UE_ihcal);
    t->SetBranchAddress("jet_UE_ohcal", jet_UE_ohcal);
    t->SetBranchAddress("jet_reco_pt_calib", jet_reco_pt_calib);
    t->SetBranchAddress("jet_reco_eta", jet_reco_eta);
    t->SetBranchAddress("jet_reco_phi", jet_reco_phi);
    t->SetBranchAddress("nJetsTruth", &nJetsTruth);
    t->SetBranchAddress("jet_truth_pt", jet_truth_pt);
    t->SetBranchAddress("jet_truth_eta", jet_truth_eta);
    t->SetBranchAddress("jet_truth_phi", jet_truth_phi);
    if (t->GetBranch("isdijet")) t->SetBranchAddress("isdijet", &isdijet);
    if (apply_emcal_frac_cut && t->GetBranch("jetfrac_emcal")) t->SetBranchAddress("jetfrac_emcal", jetfrac_emcal_ue);

    TH1D* h_jer = load_jer_lookup("../JER/jer_lookup.root");
    if (!h_jer) {
      std::cerr << "make_ue_hists: failed to load JER lookup table" << std::endl;
      f->Close();
      return;
    }

    const char* emf = apply_emcal_frac_cut ? "_emfraccut" : "";
    TFile* fweights = TFile::Open(Form("../Corrections/weightoutput/out_weights_datamc_vzweight_dijet%d%s.root",
                                       apply_dijet_cut ? 1 : 0, emf), "READ");
    TH1D* h_vz_ratio = nullptr;
    if (fweights && !fweights->IsZombie()) {
      TH1D* htmp = static_cast<TH1D*>(fweights->Get("h_vz_ratio"));
      if (htmp) {
        h_vz_ratio = static_cast<TH1D*>(htmp->Clone("h_vz_ratio_ue"));
        h_vz_ratio->SetDirectory(nullptr);
      }
      fweights->Close();
    }
    if (!h_vz_ratio) {
      std::cerr << "Cannot load vz weight histogram; MC UE histograms will not be filled." << std::endl;
      f->Close();
      return;
    }

    TH1D* h_mbd_ratio = nullptr;
    {
      TFile* fmbd = TFile::Open("../Corrections/plots_jet_centrality/ratio_mbd_charge_sum.root", "READ");
      if (fmbd && !fmbd->IsZombie()) {
        TH1D* htmp = static_cast<TH1D*>(fmbd->Get("h_ratio_mbd_charge_sum"));
        if (htmp) { h_mbd_ratio = static_cast<TH1D*>(htmp->Clone("h_mbd_ratio_ue")); h_mbd_ratio->SetDirectory(nullptr); }
        fmbd->Close();
      }
      if (!h_mbd_ratio) std::cerr << "WARNING: cannot load h_ratio_mbd_charge_sum; MBD weight = 1\n";
    }

    const Long64_t nentries = t->GetEntries();
    for (Long64_t i = 0; i < nentries; ++i) {
      t->GetEntry(i);
      if (i % 500000 == 0) std::cout << "mc " << i << " / " << nentries << std::endl;
      if (!PassAnalysisEventCutMC(vz, mbd_nhits_south, mbd_nhits_north, mbd_charge_sum)) continue;
      if (apply_dijet_cut && !isdijet) continue;
      const double totalcalo_et_scaled = totalcalo_et * GetTotalCaloETScaleFactor();
      const double mbd_charge_sum_scaled = ScaledMbdChargeSumMC(mbd_charge_sum);
      const double uesf = GetTotalCaloETScaleFactor();
      // Calo-ET truth-smear weight is weight #1; vz + MBD ratios follow.
      const double w_calo = GetTruthSumETSmearWeight(static_cast<double>(totaltruth_et));
      const double w_vz  = h_vz_ratio->GetBinContent(h_vz_ratio->FindBin(vz));
      const double w_mbd = h_mbd_ratio ? h_mbd_ratio->GetBinContent(h_mbd_ratio->FindBin(mbd_charge_sum_scaled)) : 1.0;
      const double w_event = weight * w_calo * (w_vz > 0. ? w_vz : 1.) * (w_mbd > 0. ? w_mbd : 1.);
      if (w_event <= 0. || !std::isfinite(w_event)) continue;

      jer_smear_event(nJetsReco, jet_reco_pt_calib, jet_reco_eta, jet_reco_phi,
                      nJetsTruth, jet_truth_pt, jet_truth_eta, jet_truth_phi,
                      h_jer, jet_reco_pt_calib_smeared);

      const int ic = FindCentBinMC(mbd_charge_sum);
      const int nj = std::min<int>(nJetsReco, kMaxJets);
      bool has_selected_jet = false;
      for (int j = 0; j < nj; ++j) {
        const float smeared_pt = jet_reco_pt_calib_smeared[j];
        if (smeared_pt <= 19.0) continue;
        if (std::abs(jet_reco_eta[j]) >= 0.7) continue;
        if (apply_emcal_frac_cut && !PassJetEmcalMinFractionCut(jetfrac_emcal_ue[j])) continue;
        if (!has_selected_jet) {
          hs.h_totalcalo_qa->Fill(totalcalo_et_scaled, w_event);
          has_selected_jet = true;
        }
        const double ue[kNUELayers] = {
            jet_UE_emcal[j] * uesf,
            jet_UE_ihcal[j] * uesf,
            jet_UE_ohcal[j] * uesf,
            (jet_UE_emcal[j] + jet_UE_ihcal[j] + jet_UE_ohcal[j]) * uesf
        };
        fill_one(hs, kCentAll, totalcalo_et_scaled, mbd_charge_sum_scaled, ue, w_event);
        fill_one(hs, ic, totalcalo_et_scaled, mbd_charge_sum_scaled, ue, w_event);
        if (std::isfinite(ue[3])) {
          hs.p_pt[kCentAll]->Fill(smeared_pt, ue[3], w_event);
          hs.h2_pt[kCentAll]->Fill(smeared_pt, ue[3], w_event);
          if (ic >= 0) {
            hs.p_pt[ic]->Fill(smeared_pt, ue[3], w_event);
            hs.h2_pt[ic]->Fill(smeared_pt, ue[3], w_event);
          }
        }
      }
    }

    delete h_vz_ratio;
    f->Close();
  }
}

void make_ue_hists(const char* data_path = "../Skimmer/outree_skimjet_data_trigger_jet12_merged.root",
                   const char* mc_path = "../TTrees/MC/outree_skimjet_inclusive_merged.root",
                   const char* out_path = nullptr,
                   bool applyEmcalFracCut = false,
                   int emcalFracDijetMode = 0,
                   bool applyTimingShiftCorrection = true)
{
  if (applyEmcalFracCut && emcalFracDijetMode != 0 && emcalFracDijetMode != 1) {
    std::cerr << "emcalFracDijetMode must be 0 or 1" << std::endl;
    return;
  }

  const std::string default_out = applyEmcalFracCut
      ? Form("ue_hists_dijet%d_emfraccut.root", emcalFracDijetMode)
      : "ue_hists.root";
  const char* actual_out = (out_path && out_path[0]) ? out_path : default_out.c_str();

  if (!applyEmcalFracCut) {
    HistSet data_dijet0;
    HistSet mc_dijet0;
    HistSet data_dijet1;
    HistSet mc_dijet1;
    book(data_dijet0, "data_dijet0");
    book(mc_dijet0, "mc_dijet0");
    book(data_dijet1, "data_dijet1");
    book(mc_dijet1, "mc_dijet1");

    fill_data(data_path, data_dijet0, false, false, applyTimingShiftCorrection);
    fill_mc(mc_path, mc_dijet0, false);
    fill_data(data_path, data_dijet1, true, false, applyTimingShiftCorrection);
    fill_mc(mc_path, mc_dijet1, true);

    TFile* fout = TFile::Open(actual_out, "RECREATE");
    if (!fout || fout->IsZombie()) {
      std::cerr << "Cannot create output: " << actual_out << std::endl;
      return;
    }
    write(data_dijet0);
    write(mc_dijet0);
    write(data_dijet1);
    write(mc_dijet1);
    fout->Close();
    std::cout << "Wrote " << actual_out << std::endl;
  } else {
    const bool apply_dijet_cut = (emcalFracDijetMode == 1);
    const char* dijet_tag = apply_dijet_cut ? "dijet1" : "dijet0";
    HistSet data_emfraccut;
    HistSet mc_emfraccut;
    const TString data_sample_name = TString::Format("data_%s", dijet_tag);
    const TString mc_sample_name   = TString::Format("mc_%s",   dijet_tag);
    book(data_emfraccut, data_sample_name.Data());
    book(mc_emfraccut,   mc_sample_name.Data());

    fill_data(data_path, data_emfraccut, apply_dijet_cut, true, applyTimingShiftCorrection);
    fill_mc(mc_path, mc_emfraccut, apply_dijet_cut, true);

    TFile* fout = TFile::Open(actual_out, "RECREATE");
    if (!fout || fout->IsZombie()) {
      std::cerr << "Cannot create output: " << actual_out << std::endl;
      return;
    }
    write(data_emfraccut);
    write(mc_emfraccut);
    fout->Close();
    std::cout << "Wrote " << actual_out << std::endl;
  }

  gSystem->Exec("rm -f make_ue_hists_cc.so make_ue_hists_cc.d "
                "make_ue_hists_cc_ACLiC_dict.cxx "
                "make_ue_hists_cc_ACLiC_dict_rdict.pcm make_ue_hists_cc_ACLiC_map "
                "make_ue_hists_cc_ACLiC_linkdef.h");
}
