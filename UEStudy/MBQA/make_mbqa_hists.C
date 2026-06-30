#include <cmath>
#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

#include <sys/wait.h>
#include <unistd.h>

#include "TFile.h"
#include "TH1D.h"
#include "TProfile.h"
#include "TString.h"
#include "TSystem.h"
#include "TTree.h"

#include "../../Headers/analysiscuts.h"
#include "../../Headers/basicplotutils.h"
#include "../../Headers/caloetreweight.h"

namespace
{
  constexpr int kMaxJets = 64;
  constexpr int kNUELayers = 4;
  constexpr double kSubjetPtMin = 4.0;
  constexpr double kJetEtaMax = 0.7;
  constexpr double kCaloEtMax = 500.0;
  constexpr double kMbdMax = 650.0;
  const char* kCaloScaleFile = "../../Corrections/mb_calo_scale_fit.root";
  const char* kMbdScaleFile = "../../Corrections/mb_mbd_scale_fit.root";
  const char* kHistMakerDataFile = "../../HistMaker/histmb_isMC0.root";

  const char* input_path(const bool is_mc)
  {
    return is_mc ? "../../TTrees/MC/outtree_MB_merged.root"
                 : "../../TTrees/Out_Pro001_pcdb001_MBonly_VtxCut150_merged_part1.root";
  }

  const char* sample_name(const bool is_mc)
  {
    return is_mc ? "mc" : "data";
  }

  const char* layer_name(const int il)
  {
    static const char* names[kNUELayers] = {"emcal", "ihcal", "ohcal", "total"};
    return names[il];
  }

  const char* layer_label(const int il)
  {
    static const char* labels[kNUELayers] = {"EMCal", "IHCal", "OHCal", "Total"};
    return labels[il];
  }

  double get_hist_weight(TH1D* h, const double x)
  {
    if (!h) return 1.0;
    const double w = h->GetBinContent(h->FindBin(x));
    return (w > 0.0 && std::isfinite(w)) ? w : 1.0;
  }

  TH1D* load_vz_weight()
  {
    TFile* f = TFile::Open("../../Corrections/weightoutput/out_weights_datamc_vzweight_dijet0.root", "READ");
    if (!f || f->IsZombie()) {
      std::cerr << "ERROR: cannot open ../../Corrections/weightoutput/out_weights_datamc_vzweight_dijet0.root" << std::endl;
      if (f) f->Close();
      std::exit(1);
    }
    TH1D* htmp = static_cast<TH1D*>(f->Get("h_vz_ratio"));
    if (!htmp) {
      std::cerr << "ERROR: missing h_vz_ratio in vz weight file" << std::endl;
      f->Close();
      std::exit(1);
    }
    TH1D* h = static_cast<TH1D*>(htmp->Clone("h_vz_ratio_mbqa"));
    h->SetDirectory(nullptr);
    f->Close();
    return h;
  }

  TH1D* load_mbd_weight()
  {
    TFile* f = TFile::Open("../../Corrections/plots_jet_centrality/ratio_mbd_charge_sum.root", "READ");
    if (!f || f->IsZombie()) {
      std::cerr << "WARNING: cannot open ../../Corrections/plots_jet_centrality/ratio_mbd_charge_sum.root; MBD weight = 1" << std::endl;
      if (f) f->Close();
      return nullptr;
    }
    TH1D* htmp = static_cast<TH1D*>(f->Get("h_ratio_mbd_charge_sum"));
    if (!htmp) {
      std::cerr << "WARNING: missing h_ratio_mbd_charge_sum in MBD weight file; MBD weight = 1" << std::endl;
      f->Close();
      return nullptr;
    }
    TH1D* h = static_cast<TH1D*>(htmp->Clone("h_mbd_ratio_mbqa"));
    h->SetDirectory(nullptr);
    f->Close();
    return h;
  }

  struct Hists
  {
    TH1D* h_nevents = nullptr;
    TH1D* h_nsubjet_selected = nullptr;
    TH1D* h_totalcalo_et = nullptr;
    TH1D* h_totalcalo_et_scaled = nullptr;
    TH1D* h_totalcalo_et_raw = nullptr;
    TProfile* p_ue_calo[kNUELayers] = {};
    TProfile* p_ue_mbd[kNUELayers] = {};
  };

  void book(Hists& h, const bool is_mc)
  {
    const char* s = sample_name(is_mc);
    h.h_nevents = new TH1D(Form("h_%s_nevents", s), ";counter;events", 4, 0, 4);
    h.h_nsubjet_selected = new TH1D(Form("h_%s_nsubjet_selected", s), ";selected subjets/event;events", 10, -0.5, 9.5);
    h.h_nevents->Sumw2();
    h.h_nsubjet_selected->Sumw2();
    if (is_mc) {
      h.h_totalcalo_et = new TH1D(Form("h_%s_totalcalo_et", s),
                                  ";#Sigma E_{T}^{calo} [GeV];events", 100, 0, 500);
      h.h_totalcalo_et_scaled = new TH1D(Form("h_%s_totalcalo_et_scaled", s),
                                         ";#Sigma E_{T}^{calo} [GeV];events", 100, 0, 500);
      h.h_totalcalo_et_raw = new TH1D(Form("h_%s_totalcalo_et_raw", s),
                                      ";#Sigma E_{T}^{calo} [GeV];events", 100, 0, 500);
      h.h_totalcalo_et->Sumw2();
      h.h_totalcalo_et_scaled->Sumw2();
      h.h_totalcalo_et_raw->Sumw2();
    }
    for (int il = 0; il < kNUELayers; ++il) {
      h.p_ue_calo[il] = new TProfile(Form("p_%s_ue_%s_vs_totalcalo_et", s, layer_name(il)),
                                     Form(";#Sigma E_{T}^{calo} [GeV];<UE_{%s}> [GeV]", layer_label(il)),
                                     50, 0, kCaloEtMax, "s");
      h.p_ue_mbd[il] = new TProfile(Form("p_%s_ue_%s_vs_mbd_charge_sum", s, layer_name(il)),
                                    Form(";MBD charge sum;<UE_{%s}> [GeV]", layer_label(il)),
                                    50, 0, kMbdMax, "s");
    }
  }

  void write(Hists& h, const bool /*is_mc*/)
  {
    h.h_nevents->Write();
    h.h_nsubjet_selected->Write();
    if (h.h_totalcalo_et) h.h_totalcalo_et->Write();
    if (h.h_totalcalo_et_scaled) h.h_totalcalo_et_scaled->Write();
    if (h.h_totalcalo_et_raw) h.h_totalcalo_et_raw->Write();
    for (int il = 0; il < kNUELayers; ++il) {
      h.p_ue_calo[il]->Write();
      h.p_ue_mbd[il]->Write();
    }
  }

  void run_one_worker(const bool is_mc, const Long64_t start, const Long64_t end, const int thread)
  {
    TFile* f = TFile::Open(input_path(is_mc), "READ");
    if (!f || f->IsZombie()) {
      std::cerr << "ERROR: thread " << thread << " cannot open " << input_path(is_mc) << std::endl;
      std::exit(1);
    }
    TTree* t = static_cast<TTree*>(f->Get("towerntup"));
    if (!t) {
      std::cerr << "ERROR: missing towerntup in " << input_path(is_mc) << std::endl;
      f->Close();
      std::exit(1);
    }

    Float_t vz = 0;
    Short_t mbd_nhits_south = 0;
    Short_t mbd_nhits_north = 0;
    Float_t mbd_charge_south = 0;
    Float_t mbd_charge_north = 0;
    Float_t totalemcal_et = 0;
    Float_t totalihcal_et = 0;
    Float_t totalohcal_et = 0;
    Bool_t scaled_trigger_bit[64] = {};
    Short_t nJetsSub = 0;
    Float_t jet_sub_calib_pt[kMaxJets] = {};
    Float_t jet_sub_eta[kMaxJets] = {};
    Float_t jet_sub_UE_emcal[kMaxJets] = {};
    Float_t jet_sub_UE_ihcal[kMaxJets] = {};
    Float_t jet_sub_UE_ohcal[kMaxJets] = {};

    t->SetBranchStatus("*", 0);
    t->SetBranchStatus("vz", 1);
    t->SetBranchStatus("mbd_nhits_south", 1);
    t->SetBranchStatus("mbd_nhits_north", 1);
    t->SetBranchStatus("mbd_charge_south", 1);
    t->SetBranchStatus("mbd_charge_north", 1);
    t->SetBranchStatus("totalemcal_et", 1);
    t->SetBranchStatus("totalihcal_et", 1);
    t->SetBranchStatus("totalohcal_et", 1);
    t->SetBranchAddress("vz", &vz);
    t->SetBranchAddress("mbd_nhits_south", &mbd_nhits_south);
    t->SetBranchAddress("mbd_nhits_north", &mbd_nhits_north);
    t->SetBranchAddress("mbd_charge_south", &mbd_charge_south);
    t->SetBranchAddress("mbd_charge_north", &mbd_charge_north);
    t->SetBranchAddress("totalemcal_et", &totalemcal_et);
    t->SetBranchAddress("totalihcal_et", &totalihcal_et);
    t->SetBranchAddress("totalohcal_et", &totalohcal_et);

    if (!is_mc) {
      t->SetBranchStatus("ScaledTriggerBit", 1);
      t->SetBranchAddress("ScaledTriggerBit", scaled_trigger_bit);
    }

    const bool has_ue = t->GetBranch("jet_sub_UE_emcal") && t->GetBranch("jet_sub_calib_pt");
    if (has_ue) {
      t->SetBranchStatus("nJetsSub", 1);
      t->SetBranchStatus("jet_sub_calib_pt", 1);
      t->SetBranchStatus("jet_sub_eta", 1);
      t->SetBranchStatus("jet_sub_UE_emcal", 1);
      t->SetBranchStatus("jet_sub_UE_ihcal", 1);
      t->SetBranchStatus("jet_sub_UE_ohcal", 1);
      t->SetBranchAddress("nJetsSub", &nJetsSub);
      t->SetBranchAddress("jet_sub_calib_pt", jet_sub_calib_pt);
      t->SetBranchAddress("jet_sub_eta", jet_sub_eta);
      t->SetBranchAddress("jet_sub_UE_emcal", jet_sub_UE_emcal);
      t->SetBranchAddress("jet_sub_UE_ihcal", jet_sub_UE_ihcal);
      t->SetBranchAddress("jet_sub_UE_ohcal", jet_sub_UE_ohcal);
    }

    const double uesf = is_mc ? GetTotalCaloETScaleFactor(kCaloScaleFile) : 1.0;

    TH1D* h_vz_ratio = is_mc ? load_vz_weight() : nullptr;
    TH1D* h_mbd_ratio = is_mc ? load_mbd_weight() : nullptr;
    Hists h;
    book(h, is_mc);

    const Long64_t nentries = t->GetEntries();
    const Long64_t stop = std::min(end, nentries);
    for (Long64_t i = start; i < stop; ++i) {
      t->GetEntry(i);
      if ((i - start) % 500000 == 0) {
        std::cout << sample_name(is_mc) << " thread " << thread << " entry " << (i - start)
                  << " / " << (stop - start) << std::endl;
      }

      h.h_nevents->Fill(0.5);
      const double totalcalo_et = totalemcal_et + totalihcal_et + totalohcal_et;
      const double mbd_charge_sum = mbd_charge_south + mbd_charge_north;
      if (!is_mc && scaled_trigger_bit[14] != 1) continue;
      if (!PassAnalysisEventCut(vz, mbd_nhits_south, mbd_nhits_north, mbd_charge_sum)) continue;
      h.h_nevents->Fill(1.5);
      double plot_calo_et = totalcalo_et;
      double plot_mbd = mbd_charge_sum;
      double w = 1.0;
      if (is_mc) {
        plot_calo_et = totalcalo_et * GetTotalCaloETScaleFactor(kCaloScaleFile);
        plot_mbd = mbd_charge_sum * GetMbdChargeSumScaleMC(kMbdScaleFile);
        const double w_vz = get_hist_weight(h_vz_ratio, vz);
        w *= w_vz;
        w *= get_hist_weight(h_mbd_ratio, plot_mbd);
        if (!(w > 0.0) || !std::isfinite(w)) continue;
      }

      if (is_mc) {
        h.h_totalcalo_et->Fill(plot_calo_et, w);
        h.h_totalcalo_et_scaled->Fill(plot_calo_et);
        h.h_totalcalo_et_raw->Fill(totalcalo_et);
      }

      int n_selected = 0;
      if (has_ue) {
        const int nj = std::min<int>(nJetsSub, kMaxJets);
        for (int j = 0; j < nj; ++j) {
          if (ApplyOOInSituJESCorrection(jet_sub_calib_pt[j]) <= kSubjetPtMin) continue;
          if (std::abs(jet_sub_eta[j]) >= kJetEtaMax) continue;
          const double ue[kNUELayers] = {
              jet_sub_UE_emcal[j]*uesf,
              jet_sub_UE_ihcal[j]*uesf,
              jet_sub_UE_ohcal[j]*uesf,
              (jet_sub_UE_emcal[j] + jet_sub_UE_ihcal[j] + jet_sub_UE_ohcal[j])*uesf};
          for (int il = 0; il < kNUELayers; ++il) {
            if (!std::isfinite(ue[il])) continue;
            h.p_ue_calo[il]->Fill(plot_calo_et, ue[il], w);
            h.p_ue_mbd[il]->Fill(plot_mbd, ue[il], w);
          }
          ++n_selected;
        }
      }
      h.h_nsubjet_selected->Fill(n_selected, w);
    }

    TFile* fout = TFile::Open(Form("mbqa_%s_thread%d.root", sample_name(is_mc), thread), "RECREATE");
    write(h, is_mc);
    fout->Close();
    delete h_vz_ratio;
    delete h_mbd_ratio;
    f->Close();
  }

  void run_sample(const bool is_mc, int nthreads)
  {
    TFile* f = TFile::Open(input_path(is_mc), "READ");
    if (!f || f->IsZombie()) {
      std::cerr << "ERROR: cannot open " << input_path(is_mc) << std::endl;
      std::exit(1);
    }
    TTree* t = static_cast<TTree*>(f->Get("towerntup"));
    if (!t) {
      std::cerr << "ERROR: missing towerntup in " << input_path(is_mc) << std::endl;
      f->Close();
      std::exit(1);
    }
    const Long64_t nentries = t->GetEntries();
    f->Close();

    if (nthreads < 1) nthreads = 1;
    if (nthreads > nentries) nthreads = static_cast<int>(nentries);

    std::vector<pid_t> pids;
    std::vector<std::string> parts;
    const Long64_t chunk = (nentries + nthreads - 1) / nthreads;
    for (int ith = 0; ith < nthreads; ++ith) {
      const Long64_t start = ith * chunk;
      const Long64_t end = std::min(start + chunk, nentries);
      if (start >= end) break;
      const pid_t pid = fork();
      if (pid == 0) {
        run_one_worker(is_mc, start, end, ith);
        _exit(0);
      }
      if (pid < 0) {
        std::cerr << "ERROR: fork failed for " << sample_name(is_mc) << " thread " << ith << std::endl;
        std::exit(1);
      }
      pids.push_back(pid);
      parts.push_back(Form("mbqa_%s_thread%d.root", sample_name(is_mc), ith));
    }

    bool failed = false;
    for (pid_t pid : pids) {
      int status = 0;
      if (waitpid(pid, &status, 0) < 0 || !WIFEXITED(status) || WEXITSTATUS(status) != 0) failed = true;
    }
    if (failed) {
      std::cerr << "ERROR: at least one " << sample_name(is_mc) << " worker failed" << std::endl;
      std::exit(1);
    }

    std::string cmd = Form("hadd -f mbqa_%s.root", sample_name(is_mc));
    for (const auto& part : parts) cmd += " " + part;
    if (gSystem->Exec(cmd.c_str()) != 0) {
      std::cerr << "ERROR: hadd failed for " << sample_name(is_mc) << std::endl;
      std::exit(1);
    }
    for (const auto& part : parts) gSystem->Unlink(part.c_str());
  }
}

void make_mbqa_hists(int nthreads = 150)
{
  gSystem->mkdir("plots", true);
  run_sample(false, nthreads);
  run_sample(true, nthreads);
  if (gSystem->Exec("hadd -f mbqa_hists.root mbqa_data.root mbqa_mc.root") != 0) {
    std::cerr << "ERROR: final hadd failed" << std::endl;
    std::exit(1);
  }

  // Read the data totalcalo_et histogram from the HistMaker MB output (same one used
  // to derive the ET scale and weights) and append it to mbqa_hists.root.
  TFile* fhm = TFile::Open(kHistMakerDataFile, "READ");
  if (!fhm || fhm->IsZombie()) {
    std::cerr << "ERROR: cannot open " << kHistMakerDataFile << std::endl;
    if (fhm) fhm->Close();
    std::exit(1);
  }
  TH1D* hd_raw = static_cast<TH1D*>(fhm->Get("h_totalcalo_et"));
  if (!hd_raw) {
    std::cerr << "ERROR: missing h_totalcalo_et in " << kHistMakerDataFile << std::endl;
    fhm->Close();
    std::exit(1);
  }
  TH1D* hd_copy = static_cast<TH1D*>(hd_raw->Clone("h_data_totalcalo_et"));
  hd_copy->SetDirectory(nullptr);
  fhm->Close();

  TFile* fout = TFile::Open("mbqa_hists.root", "UPDATE");
  if (!fout || fout->IsZombie()) {
    std::cerr << "ERROR: cannot reopen mbqa_hists.root for UPDATE" << std::endl;
    std::exit(1);
  }
  hd_copy->Write();
  fout->Close();
  delete hd_copy;
}
