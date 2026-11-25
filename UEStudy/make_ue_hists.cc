#include <algorithm>
#include <cmath>
#include <iostream>
#include <memory>
#include <string>
#include <vector>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>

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
#include "../Headers/jettreesetup.h"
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
    TH2D* h_total[kNR][kNUELayers][kNCentSel] = {};
    TH2D* h_mbd[kNR][kNUELayers][kNCentSel] = {};
    TH1D* h_totalcalo_qa = nullptr;
    TProfile* p_total[kNR][kNUELayers][kNCentSel] = {};
    TProfile* p_mbd[kNR][kNUELayers][kNCentSel] = {};
    TProfile* p_pt[kNR][kNCentSel] = {};
    TH2D* h2_pt[kNR][kNCentSel] = {};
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

    for (int r = 0; r < kNR; ++r) {
      const char* rs = kJetRSuffix[r];
      for (int il = 0; il < kNUELayers; ++il) {
        for (int ic = 0; ic < kNCentSel; ++ic) {
          const char* lname = layer_name(il);
          const char* cname = cent_name(ic);

          hs.h_total[r][il][ic] = new TH2D(Form("h2_%s_%s_vs_caloet_%s_%s", sample, lname, cname, rs), "",nCaloEtBins, 0, kCaloEtMax, 150, kUEMin, ue_ymax(il));
          hs.h_total[r][il][ic]->GetXaxis()->SetTitle("#Sigma E_{T}^{calo} [GeV]");
          hs.h_total[r][il][ic]->GetYaxis()->SetTitle(Form("UE_{%s} [GeV]", layer_title(il)));
          hs.h_total[r][il][ic]->Sumw2();

          hs.h_mbd[r][il][ic] = new TH2D(Form("h2_%s_%s_vs_mbdcharge_%s_%s", sample, lname, cname, rs), "",nMbdChargeBins, 0, kMbdChargeMax, 150, kUEMin, ue_ymax(il));
          hs.h_mbd[r][il][ic]->GetXaxis()->SetTitle("MBD charge sum");
          hs.h_mbd[r][il][ic]->GetYaxis()->SetTitle(Form("UE_{%s} [GeV]", layer_title(il)));
          hs.h_mbd[r][il][ic]->Sumw2();

          hs.p_total[r][il][ic] = new TProfile(Form("p_%s_%s_vs_caloet_%s_%s", sample, lname, cname, rs), "",nCaloEtBins, 0, kCaloEtMax, kUEMin, ue_ymax(il), "s");
          hs.p_total[r][il][ic]->GetXaxis()->SetTitle("#Sigma E_{T}^{calo} [GeV]");
          hs.p_total[r][il][ic]->GetYaxis()->SetTitle(Form("<UE_{%s}> [GeV]", layer_title(il)));

          hs.p_mbd[r][il][ic] = new TProfile(Form("p_%s_%s_vs_mbdcharge_%s_%s", sample, lname, cname, rs), "",nMbdChargeBins, 0, kMbdChargeMax, kUEMin, ue_ymax(il), "s");
          hs.p_mbd[r][il][ic]->GetXaxis()->SetTitle("MBD charge sum");
          hs.p_mbd[r][il][ic]->GetYaxis()->SetTitle(Form("<UE_{%s}> [GeV]", layer_title(il)));
        }
      }
      for (int ic = 0; ic < kNCentSel; ++ic) {
        const char* cname = cent_name(ic);
        hs.p_pt[r][ic] = new TProfile(Form("p_%s_total_vs_pt_%s_%s", sample, cname, rs), "",
                                       n_ptbinjet_jettrig_calib, ptbinjet_calib_jettrig,
                                       kUEMin, 60., "s");
        hs.p_pt[r][ic]->GetXaxis()->SetTitle("p_{T}^{jet,calib} [GeV]");
        hs.p_pt[r][ic]->GetYaxis()->SetTitle("<UE_{total}> [GeV]");

        hs.h2_pt[r][ic] = new TH2D(Form("h2_%s_total_vs_pt_%s_%s", sample, cname, rs), "",
                                    n_ptbinjet_jettrig_calib, ptbinjet_calib_jettrig,
                                    68, kUEMin, 20.);
        hs.h2_pt[r][ic]->GetXaxis()->SetTitle("p_{T}^{jet,calib} [GeV]");
        hs.h2_pt[r][ic]->GetYaxis()->SetTitle("UE_{total} [GeV]");
        hs.h2_pt[r][ic]->Sumw2();
      }
    }
  }

  std::unique_ptr<TF1> load_timing_shift_fit(bool isMB, const char* rSuffix)
  {
    const char* trigger_str = isMB ? "MB" : "jet12";
    std::unique_ptr<TFile> fin(TFile::Open(Form("../EmfracTimingShift/subjet_emcalfrac_timing_correction_dijet1_%s.root",
                                                trigger_str), "READ"));
    if (!fin || fin->IsZombie()) return nullptr;

    TF1* fit = static_cast<TF1*>(fin->Get(Form("f_timing_shift_dijet1_%s", rSuffix)));
    if (!fit) return nullptr;

    return std::unique_ptr<TF1>(static_cast<TF1*>(fit->Clone(Form("f_timing_shift_dijet1_ue_%s", rSuffix))));
  }

  void fill_one(HistSet& hs, int r, int ic, double totalcalo, double mbd, const double ue[kNUELayers], double weight)
  {
    if (r < 0 || r >= kNR) return;
    if (ic < 0 || ic >= kNCentSel) return;
    for (int il = 0; il < kNUELayers; ++il) {
      if (!std::isfinite(ue[il])) continue;
      hs.h_total[r][il][ic]->Fill(totalcalo, ue[il], weight);
      hs.h_mbd[r][il][ic]->Fill(mbd, ue[il], weight);
      hs.p_total[r][il][ic]->Fill(totalcalo, ue[il], weight);
      hs.p_mbd[r][il][ic]->Fill(mbd, ue[il], weight);
    }
  }

  void write(HistSet& hs)
  {
    hs.h_totalcalo_qa->Write();
    for (int r = 0; r < kNR; ++r) {
      for (int il = 0; il < kNUELayers; ++il) {
        for (int ic = 0; ic < kNCentSel; ++ic) {
          hs.h_total[r][il][ic]->Write();
          hs.h_mbd[r][il][ic]->Write();
          hs.p_total[r][il][ic]->Write();
          hs.p_mbd[r][il][ic]->Write();
        }
      }
      for (int ic = 0; ic < kNCentSel; ++ic) {
        hs.p_pt[r][ic]->Write();
        hs.h2_pt[r][ic]->Write();
      }
    }
  }

  void fill_data(const char* path, HistSet& hs, bool apply_dijet_cut,
                 bool apply_emcal_frac_cut = false,
                 bool apply_timing_shift_correction = true,
                 Long64_t start_entry = 0, Long64_t end_entry = -1)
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

    t->SetBranchStatus("*", 1);
    jettreesetup(t, false);

    std::unique_ptr<TF1> f_timing_shift[kNR];
    if (apply_timing_shift_correction) {
      for (int r = 0; r < kNR; ++r) {
        f_timing_shift[r] = load_timing_shift_fit(false, kJetRSuffix[r]);
        if (!f_timing_shift[r]) {
          std::cerr << "Cannot load timing-shift correction fit for UE data histograms (" << kJetRSuffix[r] << ")." << std::endl;
          f->Close();
          return;
        }
      }
    }

    const Long64_t nentries = t->GetEntries();
    const Long64_t loop_start = std::max<Long64_t>(0, start_entry);
    const Long64_t loop_end = (end_entry < 0 || end_entry > nentries) ? nentries : end_entry;
    for (Long64_t i = loop_start; i < loop_end; ++i) {
      t->GetEntry(i);
      if ((i - loop_start) % 1000000 == 0) std::cout << "data " << (i - loop_start) << " / " << (loop_end - loop_start) << std::endl;
      if (!PassAnalysisEventCut(vz, mbd_nhits_south, mbd_nhits_north, mbd_charge_sum)) continue;
      if (mbd_charge_sum > 200) continue;
      const int ic = FindCentBin(centbin);
      bool has_selected_jet = false;
      for (int r = 0; r < kNR; ++r) {
        if (apply_dijet_cut && !isdijet[r]) continue;
        const int nj = std::min<int>(nJetsSub[r], kMaxJets);
        for (int j = 0; j < nj; ++j) {
          const double jet_sub_calib_pt_corr = ApplyOOInSituJESCorrection(jet_sub_calib_pt[r][j], r);
          if (jet_sub_calib_pt_corr <= 19) continue;
          if (std::abs(jet_sub_eta[r][j]) >= 0.7) continue;
          if (apply_emcal_frac_cut && !PassJetEmcalMinFractionCut(jet_sub_emcalfrac[r][j])) continue;
          if (apply_timing_shift_correction) {
            const double corrected_subjet_mbd_time =
                jet_sub_mbd_time[r][j] - f_timing_shift[r]->Eval(jet_sub_emcalfrac[r][j]);
            if (std::abs(corrected_subjet_mbd_time) >= kSubJetMbdTimeCut) continue;
          }
          if (!has_selected_jet) {
            hs.h_totalcalo_qa->Fill(totalcalo_et, 1.0);
            has_selected_jet = true;
          }
          const double ue[kNUELayers] = {
              jet_sub_UE_emcal[r][j],
              jet_sub_UE_ihcal[r][j],
              jet_sub_UE_ohcal[r][j],
              jet_sub_UE_emcal[r][j] + jet_sub_UE_ihcal[r][j] + jet_sub_UE_ohcal[r][j]
          };
          fill_one(hs, r, kCentAll, totalcalo_et, mbd_charge_sum, ue, 1.0);
          fill_one(hs, r, ic, totalcalo_et, mbd_charge_sum, ue, 1.0);
          if (std::isfinite(ue[3])) {
            hs.p_pt[r][kCentAll]->Fill(jet_sub_calib_pt_corr, ue[3], 1.0);
            hs.h2_pt[r][kCentAll]->Fill(jet_sub_calib_pt_corr, ue[3], 1.0);
            if (ic >= 0) {
              hs.p_pt[r][ic]->Fill(jet_sub_calib_pt_corr, ue[3], 1.0);
              hs.h2_pt[r][ic]->Fill(jet_sub_calib_pt_corr, ue[3], 1.0);
            }
          }
        }
      }
    }

    f->Close();
  }

  void fill_mc(const char* path, HistSet& hs, bool apply_dijet_cut, bool apply_emcal_frac_cut = false,
               Long64_t start_entry = 0, Long64_t end_entry = -1)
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

    t->SetBranchStatus("*", 1);
    jettreesetup(t, true);

    TH1D* h_jer[kNR] = {};
    {
      TFile* fjer = TFile::Open("../JER/jer_lookup.root", "READ");
      if (!fjer || fjer->IsZombie()) {
        std::cerr << "make_ue_hists: cannot open ../JER/jer_lookup.root" << std::endl;
        f->Close();
        return;
      }
      for (int r = 0; r < kNR; ++r) {
        TH1D* htmp = static_cast<TH1D*>(fjer->Get(Form("h_jer_sigma_rel_all_%s", kJetRSuffix[r])));
        if (!htmp) {
          std::cerr << "make_ue_hists: missing h_jer_sigma_rel_all_" << kJetRSuffix[r] << " in jer_lookup.root" << std::endl;
          fjer->Close();
          f->Close();
          return;
        }
        h_jer[r] = static_cast<TH1D*>(htmp->Clone(Form("h_jer_sigma_rel_all_ue_%s", kJetRSuffix[r])));
        h_jer[r]->SetDirectory(nullptr);
      }
      fjer->Close();
    }
    Float_t jet_reco_pt_calib_smeared[kNR][kMaxJets] = {};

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
        TH1D* htmp = static_cast<TH1D*>(fmbd->Get("h_ratio_cent"));   // centbin data/MC ratio
        if (htmp) { h_mbd_ratio = static_cast<TH1D*>(htmp->Clone("h_mbd_ratio_ue")); h_mbd_ratio->SetDirectory(nullptr); }
        fmbd->Close();
      }
      if (!h_mbd_ratio) std::cerr << "WARNING: cannot load h_ratio_cent; centbin weight = 1\n";
    }

    const Long64_t nentries = t->GetEntries();
    const Long64_t loop_start = std::max<Long64_t>(0, start_entry);
    const Long64_t loop_end = (end_entry < 0 || end_entry > nentries) ? nentries : end_entry;
    for (Long64_t i = loop_start; i < loop_end; ++i) {
      t->GetEntry(i);
      if ((i - loop_start) % 1000000 == 0) std::cout << "mc " << (i - loop_start) << " / " << (loop_end - loop_start) << std::endl;
      if (!PassAnalysisEventCutMC(vz, mbd_nhits_south, mbd_nhits_north, mbd_charge_sum)) continue;
      const double totalcalo_et_scaled = totalcalo_et * GetTotalCaloETScaleFactor();
      const double mbd_charge_sum_scaled = ScaledMbdChargeSumMC(mbd_charge_sum);
      const double uesf = GetTotalCaloETScaleFactor();
      const double w_calo = GetTruthSumETSmearWeight(static_cast<double>(totaltruth_et));
      const double w_vz  = h_vz_ratio->GetBinContent(h_vz_ratio->FindBin(vz));
      const double w_mbd = h_mbd_ratio ? h_mbd_ratio->GetBinContent(h_mbd_ratio->FindBin(centbin + 0.5)) : 1.0;   // h_ratio_cent
      const double w_event = weight * w_calo * (w_vz > 0. ? w_vz : 1.) * (w_mbd > 0. ? w_mbd : 1.);
      if (w_event <= 0. || !std::isfinite(w_event)) continue;

      const int ic = FindCentBinMC(centbin);
      bool has_selected_jet = false;
      for (int r = 0; r < kNR; ++r) {
        if (apply_dijet_cut && !isdijet[r]) continue;
        jer_smear_event(nJetsReco[r], jet_reco_pt_calib[r], jet_reco_eta[r], jet_reco_phi[r],
                        nJetsTruth[r], jet_truth_pt[r], jet_truth_eta[r], jet_truth_phi[r],
                        h_jer[r], jet_reco_pt_calib_smeared[r]);

        const int nj = std::min<int>(nJetsReco[r], kMaxJets);
        for (int j = 0; j < nj; ++j) {
          const float smeared_pt = jet_reco_pt_calib_smeared[r][j];
          if (smeared_pt <= 19.0) continue;
          if (std::abs(jet_reco_eta[r][j]) >= 0.7) continue;
          if (apply_emcal_frac_cut && !PassJetEmcalMinFractionCut(jetfrac_emcal[r][j])) continue;
          if (!has_selected_jet) {
            hs.h_totalcalo_qa->Fill(totalcalo_et_scaled, w_event);
            has_selected_jet = true;
          }
          const double ue[kNUELayers] = {
              jet_UE_emcal[r][j] * uesf,
              jet_UE_ihcal[r][j] * uesf,
              jet_UE_ohcal[r][j] * uesf,
              (jet_UE_emcal[r][j] + jet_UE_ihcal[r][j] + jet_UE_ohcal[r][j]) * uesf
          };
          fill_one(hs, r, kCentAll, totalcalo_et_scaled, mbd_charge_sum_scaled, ue, w_event);
          fill_one(hs, r, ic, totalcalo_et_scaled, mbd_charge_sum_scaled, ue, w_event);
          if (std::isfinite(ue[3])) {
            hs.p_pt[r][kCentAll]->Fill(smeared_pt, ue[3], w_event);
            hs.h2_pt[r][kCentAll]->Fill(smeared_pt, ue[3], w_event);
            if (ic >= 0) {
              hs.p_pt[r][ic]->Fill(smeared_pt, ue[3], w_event);
              hs.h2_pt[r][ic]->Fill(smeared_pt, ue[3], w_event);
            }
          }
        }
      }
    }

    delete h_vz_ratio;
    for (int r = 0; r < kNR; ++r) delete h_jer[r];
    f->Close();
  }
}

namespace
{
  Long64_t count_entries(const char* path)
  {
    TFile* f = TFile::Open(path, "READ");
    if (!f || f->IsZombie()) return 0;
    TTree* t = static_cast<TTree*>(f->Get("tree"));
    const Long64_t n = t ? t->GetEntries() : 0;
    f->Close();
    return n;
  }
  void entry_range(Long64_t n, int tid, int nthreads, Long64_t& s, Long64_t& e)
  {
    const Long64_t chunk = (n + nthreads - 1) / nthreads;
    s = tid * chunk;
    e = std::min(s + chunk, n);
  }
}

void make_ue_hists(const char* data_path = "../Skimmer/outree_skimjet_data_trigger_jet12_merged.root",
                   const char* mc_path = "../TTrees/MC/outree_skimjet_inclusive_merged.root",
                   const char* out_path = nullptr,
                   bool applyEmcalFracCut = false,
                   int emcalFracDijetMode = 0,
                   bool applyTimingShiftCorrection = true,
                   int nthreads = 1, int thread_id = -1)
{
  if (applyEmcalFracCut && emcalFracDijetMode != 0 && emcalFracDijetMode != 1) {
    std::cerr << "emcalFracDijetMode must be 0 or 1" << std::endl;
    return;
  }

  const std::string default_out = applyEmcalFracCut
      ? Form("ue_hists_dijet%d_emfraccut.root", emcalFracDijetMode)
      : "ue_hists.root";
  const std::string final_out = (out_path && out_path[0]) ? std::string(out_path) : default_out;

  if (nthreads > 1 && thread_id < 0) {
    std::vector<pid_t> pids;
    std::vector<std::string> partfiles;
    for (int tid = 0; tid < nthreads; ++tid) {
      std::string pf = final_out;
      pf.insert(pf.find(".root"), Form("_thread%d", tid));
      partfiles.push_back(pf);
      const pid_t pid = fork();
      if (pid == 0) {
        make_ue_hists(data_path, mc_path, pf.c_str(), applyEmcalFracCut, emcalFracDijetMode, applyTimingShiftCorrection, nthreads, tid);
        _exit(0);
      }
      if (pid < 0) { std::cerr << "fork failed for tid " << tid << std::endl; return; }
      pids.push_back(pid);
    }
    bool failed = false;
    for (pid_t pid : pids) {
      int st = 0;
      if (waitpid(pid, &st, 0) < 0 || !WIFEXITED(st) || WEXITSTATUS(st) != 0) failed = true;
    }
    if (failed) { std::cerr << "make_ue_hists: a worker failed" << std::endl; return; }
    std::string hadd = "hadd -d $TMPDIR -f " + final_out;
    for (const auto& pf : partfiles) hadd += " " + pf;
    if (gSystem->Exec(hadd.c_str()) != 0) { std::cerr << "hadd failed" << std::endl; return; }
    for (const auto& pf : partfiles) gSystem->Unlink(pf.c_str());
    std::cout << "Wrote " << final_out << std::endl;
    return;
  }

  Long64_t data_s = 0, data_e = -1, mc_s = 0, mc_e = -1;
  if (thread_id >= 0) {
    entry_range(count_entries(data_path), thread_id, nthreads, data_s, data_e);
    entry_range(count_entries(mc_path),   thread_id, nthreads, mc_s,   mc_e);
  }
  const char* actual_out = final_out.c_str();

  if (!applyEmcalFracCut) {
    HistSet data_dijet0;
    HistSet mc_dijet0;
    HistSet data_dijet1;
    HistSet mc_dijet1;
    book(data_dijet0, "data_dijet0");
    book(mc_dijet0, "mc_dijet0");
    book(data_dijet1, "data_dijet1");
    book(mc_dijet1, "mc_dijet1");

    fill_data(data_path, data_dijet0, false, false, applyTimingShiftCorrection, data_s, data_e);
    fill_mc(mc_path, mc_dijet0, false, false, mc_s, mc_e);
    fill_data(data_path, data_dijet1, true, false, applyTimingShiftCorrection, data_s, data_e);
    fill_mc(mc_path, mc_dijet1, true, false, mc_s, mc_e);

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

    fill_data(data_path, data_emfraccut, apply_dijet_cut, true, applyTimingShiftCorrection, data_s, data_e);
    fill_mc(mc_path, mc_emfraccut, apply_dijet_cut, true, mc_s, mc_e);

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
