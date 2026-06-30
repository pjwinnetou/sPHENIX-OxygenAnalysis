#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <string>

#include "TFile.h"
#include "TF1.h"
#include "TH1D.h"
#include "TParameter.h"
#include "TTree.h"

#include "../Headers/analysiscuts.h"
#include "../Headers/basicplotutils.h"
#include "../Headers/jettreesetup.h"

// Background-systematic data input producer.
//
// Writes ONLY the bkgpuritysys data hists (h_sub_jet_pt_calib_bkgpuritysys_cent_*)
// to a dedicated output file. The nominal HistMaker file (inputdatarecohist_jet_isMB0_dijet0.root)
// is never touched. Re-running this macro never affects nominal Unfolding/FinalSpectra.
//
// Uses:
//   - tighter |t| < kSubJetMbdTimeCutBkgSys (= 1 ns) window
//   - bkgsys-window timing efficiency h_efficiency_corrected_bkgsys_dijet1
//   - bkgpuritysys purity h_purity_window_cent_*_bkgpuritysys (from BkgPurity)
//
// dijet0 only, isMB=0, applyTimeShiftCorrection=1 (forced, since the BG sys is only
// defined under the timing-shift-corrected window).

namespace
{
    double reduced_chi2(const TF1* fit)
    {
        if (!fit || fit->GetNDF() <= 0) return std::numeric_limits<double>::infinity();
        return fit->GetChisquare() / fit->GetNDF();
    }

    TF1* load_best_mbd_eff_fit(TFile* ffit, const char* label)
    {
        if (!ffit) return nullptr;
        TF1* linear = static_cast<TF1*>(ffit->Get(Form("f_linear_heffall_%s", label)));
        TF1* expo   = static_cast<TF1*>(ffit->Get(Form("f_expo_heffall_%s",   label)));
        const double chi2_linear = reduced_chi2(linear);
        const double chi2_expo   = reduced_chi2(expo);
        TF1* best = nullptr;
        if (std::isfinite(chi2_linear) || std::isfinite(chi2_expo)) {
            best = (chi2_expo < chi2_linear) ? expo : linear;
            if (!std::isfinite(chi2_linear)) best = expo;
            if (!std::isfinite(chi2_expo))   best = linear;
        }
        if (!best) return nullptr;
        return static_cast<TF1*>(best->Clone(Form("%s_selected", best->GetName())));
    }

    double get_mbd_eff_weight(TF1* fit, const double jet_e)
    {
        if (!fit) return 1.0;
        const double x = std::clamp(jet_e, fit->GetXmin(), fit->GetXmax());
        const double eff = fit->Eval(x);
        if (!std::isfinite(eff) || eff <= 0.0) return 1.0;
        return 1.0 / eff;
    }

    std::unique_ptr<TF1> load_timing_shift_fit()
    {
        std::unique_ptr<TFile> fin(TFile::Open("../EmfracTimingShift/subjet_emcalfrac_timing_correction_dijet1_jet12.root", "READ"));
        if (!fin || fin->IsZombie()) return nullptr;
        TF1* fit = static_cast<TF1*>(fin->Get("f_timing_shift_dijet1"));
        if (!fit) return nullptr;
        return std::unique_ptr<TF1>(static_cast<TF1*>(fit->Clone("f_timing_shift_dijet1_inputdata")));
    }

    std::unique_ptr<TH1D> load_timing_efficiency_bkgsys()
    {
        std::unique_ptr<TFile> fin(TFile::Open("../EmfracTimingShift/subjet_emcalfrac_timing_correction_dijet1_jet12.root", "READ"));
        if (!fin || fin->IsZombie()) return nullptr;
        TH1D* hist = static_cast<TH1D*>(fin->Get("h_efficiency_corrected_bkgsys_dijet1"));
        if (!hist) return nullptr;
        std::unique_ptr<TH1D> clone(static_cast<TH1D*>(hist->Clone("h_efficiency_corrected_bkgsys_dijet1_inputdata")));
        clone->SetDirectory(nullptr);
        return clone;
    }

    double get_timing_efficiency_weight(TH1D* hist, const double jet_pt)
    {
        if (!hist) return 1.0;
        const int bin = hist->FindBin(jet_pt);
        const double eff = hist->GetBinContent(bin);
        if (!std::isfinite(eff) || eff <= 0.0) return 1.0;
        return 1.0 / eff;
    }
}

void MakeInputDataRecoHistJet_bkgsys(bool applyEmcalFracCut = false,
                                     bool applyEmcalFracCutNoUpper = false,
                                     const char* output_path_override = "")
{
    const bool isMB           = false;  // dijet0 only — BG sys is dijet0-only by design
    const bool applyDijetCut  = false;
    const bool applyTimeShiftCorrection = true;  // forced; BG sys requires the corrected window

    const std::string trigger_str = "jet12";
    const float jet_lead_pt_cut = jet_lead_pt_cut_jettrig;
    double* ptbinjet_calib = ptbinjet_calib_jettrig;
    int n_ptbinjet_calib   = n_ptbinjet_jettrig_calib;

    TFile* f = TFile::Open(Form("../Skimmer/outree_skimjet_data_trigger_%s_merged.root", trigger_str.c_str()), "READ");
    if (!f || f->IsZombie()) {
        std::cerr << "Failed to open input tree file for " << trigger_str << std::endl;
        return;
    }
    TTree* t = static_cast<TTree*>(f->Get("tree"));
    if (!t) {
        std::cerr << "Failed to get tree from input file" << std::endl;
        f->Close();
        return;
    }

    t->SetBranchStatus("*", 0);
    t->SetBranchStatus("vz", 1);
    t->SetBranchStatus("mbd_charge_sum", 1);
    t->SetBranchStatus("mbd_nhits_south", 1);
    t->SetBranchStatus("mbd_nhits_north", 1);
    t->SetBranchStatus("mbd_mean_time", 1);
    t->SetBranchStatus("nJetsSub", 1);
    t->SetBranchStatus("jet_sub_e", 1);
    t->SetBranchStatus("jet_sub_pt", 1);
    t->SetBranchStatus("jet_sub_eta", 1);
    t->SetBranchStatus("jet_sub_phi", 1);
    t->SetBranchStatus("jet_sub_time", 1);
    t->SetBranchStatus("jet_sub_mbd_time", 1);
    t->SetBranchStatus("jet_sub_calib_pt", 1);
    t->SetBranchStatus("isdijet", 1);
    t->SetBranchStatus("jet_sub_emcalfrac", 1);

    t->SetBranchAddress("vz", &vz);
    t->SetBranchAddress("mbd_charge_sum", &mbd_charge_sum);
    t->SetBranchAddress("mbd_nhits_south", &mbd_nhits_south);
    t->SetBranchAddress("mbd_nhits_north", &mbd_nhits_north);
    t->SetBranchAddress("mbd_mean_time", &mbd_mean_time);
    t->SetBranchAddress("nJetsSub", &nJetsSub);
    t->SetBranchAddress("jet_sub_e", jet_sub_e);
    t->SetBranchAddress("jet_sub_pt", jet_sub_pt);
    t->SetBranchAddress("jet_sub_eta", jet_sub_eta);
    t->SetBranchAddress("jet_sub_phi", jet_sub_phi);
    t->SetBranchAddress("jet_sub_time", jet_sub_time);
    t->SetBranchAddress("jet_sub_mbd_time", jet_sub_mbd_time);
    t->SetBranchAddress("jet_sub_calib_pt", jet_sub_calib_pt);
    t->SetBranchAddress("isdijet", &isdijet);
    t->SetBranchAddress("jet_sub_emcalfrac", jet_sub_emcalfrac);

    // MBD-eff weights (NOMINAL MC fit — same as nominal HistMaker)
    const std::string mbdeff_path = Form("../Corrections/mbdeff_effall_fits_mc_dijet%d.root",
                                          static_cast<int>(applyDijetCut));
    TFile* fmbdeff = TFile::Open(mbdeff_path.c_str(), "READ");
    if (!fmbdeff || fmbdeff->IsZombie()) {
        std::cerr << "Failed to open " << mbdeff_path << std::endl;
        f->Close();
        return;
    }
    TF1* f_mbd_eff_all = load_best_mbd_eff_fit(fmbdeff, "all");
    TF1* f_mbd_eff_cent[nCentBins] = {nullptr};
    for (int ic = 0; ic < nCentBins; ++ic) {
        f_mbd_eff_cent[ic] = load_best_mbd_eff_fit(fmbdeff, Form("cent%d", ic));
    }
    fmbdeff->Close();

    std::unique_ptr<TF1> f_timing_shift = load_timing_shift_fit();
    std::unique_ptr<TH1D> h_timing_efficiency_bkgsys = load_timing_efficiency_bkgsys();
    if (!f_timing_shift || !h_timing_efficiency_bkgsys) {
        std::cerr << "Failed to load timing-shift correction objects (bkgsys) for jet12" << std::endl;
        f->Close();
        return;
    }

    const char* emfrac_suffix = applyEmcalFracCutNoUpper ? "_emfracgt015"
                                                         : (applyEmcalFracCut ? "_emfraccut" : "");
    const std::string output_path =
        (output_path_override && output_path_override[0] != '\0')
            ? std::string(output_path_override)
            : Form("inputdatarecohist_bkgpuritysys_jet_isMB%d_dijet%d%s.root",
                   static_cast<int>(isMB), static_cast<int>(applyDijetCut), emfrac_suffix);
    TFile* wf = new TFile(output_path.c_str(), "RECREATE");

    TH1D* h_sub_jet_pt_calib_bkgpuritysys_cent_all =
        new TH1D("h_sub_jet_pt_calib_bkgpuritysys_cent_all", "", n_ptbinjet_calib, ptbinjet_calib);
    h_sub_jet_pt_calib_bkgpuritysys_cent_all->Sumw2();
    TH1D* h_sub_jet_pt_calib_bkgpuritysys_cent[nCentBins];
    for (int ic = 0; ic < nCentBins; ++ic) {
        h_sub_jet_pt_calib_bkgpuritysys_cent[ic] =
            new TH1D(Form("h_sub_jet_pt_calib_bkgpuritysys_cent_%d", ic), "", n_ptbinjet_calib, ptbinjet_calib);
        h_sub_jet_pt_calib_bkgpuritysys_cent[ic]->Sumw2();
    }

    Long64_t nentries = t->GetEntries();
    for (Long64_t i = 0; i < nentries; ++i) {
        t->GetEntry(i);
        if (i % 100000 == 0) {
            std::cout << "Processing entry: " << i << " / " << nentries
                      << " (" << Form("%.3f", static_cast<double>(i) / nentries * 100.0) << "%)" << std::endl;
        }

        if (!PassAnalysisEventCut(vz, mbd_nhits_south, mbd_nhits_north, mbd_charge_sum)) continue;
        const bool IsDijet = isdijet;
        int thiscentbin = FindCentBin(mbd_charge_sum);

        for (int j = 0; j < nJetsSub; ++j) {
            if (applyDijetCut && !IsDijet) continue;
            if (jet_sub_pt[j] < jet_lead_pt_cut) continue;
            if (std::abs(jet_sub_eta[j]) >= jet_eta_cut) continue;
            if (applyEmcalFracCut && !PassJetEmcalMinFractionCut(jet_sub_emcalfrac[j])) continue;
            if (applyEmcalFracCutNoUpper && !PassJetEmcalMinOnlyCut(jet_sub_emcalfrac[j])) continue;

            const double jet_sub_calib_pt_corr = ApplyOOInSituJESCorrection(jet_sub_calib_pt[j]);
            double timing_for_cut = jet_sub_mbd_time[j];
            if (f_timing_shift) timing_for_cut -= f_timing_shift->Eval(jet_sub_emcalfrac[j]);

            const bool pass_bkgsys_window = std::abs(timing_for_cut) < kSubJetMbdTimeCutBkgSys;
            if (!pass_bkgsys_window) continue;

            const double timing_eff_weight =
                get_timing_efficiency_weight(h_timing_efficiency_bkgsys.get(), jet_sub_calib_pt_corr);

            const double w_all = get_mbd_eff_weight(f_mbd_eff_all, jet_sub_e[j]) * timing_eff_weight;
            h_sub_jet_pt_calib_bkgpuritysys_cent_all->Fill(jet_sub_calib_pt_corr, w_all);
            if (thiscentbin != -1) {
                const double w_cent = get_mbd_eff_weight(f_mbd_eff_cent[thiscentbin], jet_sub_e[j]) * timing_eff_weight;
                h_sub_jet_pt_calib_bkgpuritysys_cent[thiscentbin]->Fill(jet_sub_calib_pt_corr, w_cent);
            }
        }
    }

    // Multiply in BkgPurity bkgpuritysys variant (dijet0 only).
    const std::string bkgpur_path = Form("../BkgPurity/bkgpurity_fit_isMB%d%s.root",
                                          static_cast<int>(isMB), emfrac_suffix);
    TFile* fpur = TFile::Open(bkgpur_path.c_str(), "READ");
    if (!fpur || fpur->IsZombie()) {
        std::cerr << "WARNING: failed to open " << bkgpur_path
                  << "; bkgpuritysys hists will not be purity-multiplied" << std::endl;
    } else {
        wf->cd();
        TH1D* hp_all_sys = static_cast<TH1D*>(fpur->Get("h_purity_window_cent_all_bkgpuritysys"));
        if (hp_all_sys) {
            h_sub_jet_pt_calib_bkgpuritysys_cent_all->Multiply(hp_all_sys);
        } else {
            std::cerr << "Missing h_purity_window_cent_all_bkgpuritysys in " << bkgpur_path << std::endl;
        }
        for (int ic = 0; ic < nCentBins; ++ic) {
            TH1D* hp_sys = static_cast<TH1D*>(fpur->Get(Form("h_purity_window_cent_%d_bkgpuritysys", ic)));
            if (hp_sys) {
                h_sub_jet_pt_calib_bkgpuritysys_cent[ic]->Multiply(hp_sys);
            } else {
                std::cerr << "Missing h_purity_window_cent_" << ic
                          << "_bkgpuritysys in " << bkgpur_path << std::endl;
            }
        }
        fpur->Close();
    }

    wf->cd();
    h_sub_jet_pt_calib_bkgpuritysys_cent_all->Write();
    for (int ic = 0; ic < nCentBins; ++ic) {
        h_sub_jet_pt_calib_bkgpuritysys_cent[ic]->Write();
    }
    TParameter<int>("has_mbd_efficiency_correction", 1).Write();
    TParameter<int>("has_timing_shift_correction", 1).Write();
    TParameter<int>("has_timing_efficiency_correction", 1).Write();

    wf->Close();
    f->Close();
    std::cout << "MakeInputDataRecoHistJet_bkgsys: wrote " << output_path << std::endl;
}
