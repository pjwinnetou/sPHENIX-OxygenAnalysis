#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <string>
#include <vector>
#include <cstdlib>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>

#include "TFile.h"
#include "TSystem.h"
#include "TF1.h"
#include "TH1D.h"
#include "TParameter.h"
#include "TTree.h"

#include "../Headers/analysiscuts.h"
#include "../Headers/basicplotutils.h"
#include "../Headers/jettreesetup.h"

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

    std::unique_ptr<TF1> load_timing_shift_fit(const char* rSuffix)
    {
        std::unique_ptr<TFile> fin(TFile::Open("../EmfracTimingShift/subjet_emcalfrac_timing_correction_dijet1_jet12.root", "READ"));
        if (!fin || fin->IsZombie()) return nullptr;
        TF1* fit = static_cast<TF1*>(fin->Get(Form("f_timing_shift_dijet1_%s", rSuffix)));
        if (!fit) return nullptr;
        return std::unique_ptr<TF1>(static_cast<TF1*>(fit->Clone(Form("f_timing_shift_dijet1_%s_inputdata", rSuffix))));
    }

    std::unique_ptr<TH1D> load_timing_efficiency_bkgsys(const char* rSuffix)
    {
        std::unique_ptr<TFile> fin(TFile::Open("../EmfracTimingShift/subjet_emcalfrac_timing_correction_dijet1_jet12.root", "READ"));
        if (!fin || fin->IsZombie()) return nullptr;
        TH1D* hist = static_cast<TH1D*>(fin->Get(Form("h_efficiency_corrected_bkgsys_dijet1_%s", rSuffix)));
        if (!hist) return nullptr;
        std::unique_ptr<TH1D> clone(static_cast<TH1D*>(hist->Clone(Form("h_efficiency_corrected_bkgsys_dijet1_%s_inputdata", rSuffix))));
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
                                     const char* output_path_override = "",
                                     int nthreads = 1, int thread_id = -1,
                                     Long64_t start_entry = 0, Long64_t end_entry = -1)
{
    const bool isMB           = false;
    const bool applyDijetCut  = false;
    const bool applyTimeShiftCorrection = true;

    const std::string trigger_str = "jet12";
    const float jet_lead_pt_cut = jet_lead_pt_cut_jettrig;
    double* ptbinjet_calib = ptbinjet_calib_jettrig;
    int n_ptbinjet_calib   = n_ptbinjet_jettrig_calib;

    const char* emfrac_suffix_top = applyEmcalFracCutNoUpper ? "_emfracgt015"
                                                             : (applyEmcalFracCut ? "_emfraccut" : "");
    const std::string final_output_path =
        (output_path_override && output_path_override[0] != '\0')
            ? std::string(output_path_override)
            : Form("inputdatarecohist_bkgpuritysys_jet_isMB%d_dijet%d%s.root",
                   static_cast<int>(isMB), static_cast<int>(applyDijetCut), emfrac_suffix_top);

    if (nthreads > 1 && thread_id < 0) {
        TFile* fpeek = TFile::Open(Form("../Skimmer/outree_skimjet_data_trigger_%s_merged.root", trigger_str.c_str()), "READ");
        if (!fpeek || fpeek->IsZombie()) { std::cerr << "orchestrator: failed to open input for peek\n"; return; }
        TTree* tpeek = static_cast<TTree*>(fpeek->Get("tree"));
        Long64_t nentries_total = tpeek ? tpeek->GetEntries() : 0;
        fpeek->Close();
        if (nentries_total <= 0) { std::cerr << "orchestrator: no entries\n"; return; }
        if (static_cast<Long64_t>(nthreads) > nentries_total) nthreads = static_cast<int>(nentries_total);
        const Long64_t chunk = (nentries_total + nthreads - 1) / nthreads;
        std::vector<pid_t> pids;
        std::vector<std::string> partfiles;
        for (int tid = 0; tid < nthreads; ++tid) {
            const Long64_t s = tid * chunk;
            const Long64_t e = std::min(s + chunk, nentries_total);
            if (s >= e) break;
            std::string pf = final_output_path;
            pf.insert(pf.find(".root"), Form("_thread%d", tid));
            partfiles.push_back(pf);
            const pid_t pid = fork();
            if (pid == 0) {
                MakeInputDataRecoHistJet_bkgsys(applyEmcalFracCut, applyEmcalFracCutNoUpper, output_path_override, 1, tid, s, e);
                _exit(0);
            }
            if (pid < 0) { std::cerr << "fork failed for tid " << tid << "\n"; return; }
            pids.push_back(pid);
        }
        bool failed = false;
        for (pid_t pid : pids) {
            int st = 0;
            if (waitpid(pid, &st, 0) < 0 || !WIFEXITED(st) || WEXITSTATUS(st) != 0) failed = true;
        }
        if (failed) { std::cerr << "orchestrator: a worker failed\n"; return; }
        std::string hadd = "hadd -d $TMPDIR -f " + final_output_path;
        for (const auto& pf : partfiles) hadd += " " + pf;
        if (gSystem->Exec(hadd.c_str()) != 0) { std::cerr << "hadd failed\n"; return; }
        for (const auto& pf : partfiles) gSystem->Unlink(pf.c_str());
        std::cout << "MakeInputDataRecoHistJet_bkgsys: wrote " << final_output_path << std::endl;
        return;
    }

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
    t->SetBranchStatus("centbin", 1);
    t->SetBranchStatus("mbd_nhits_south", 1);
    t->SetBranchStatus("mbd_nhits_north", 1);
    t->SetBranchStatus("mbd_mean_time", 1);
    t->SetBranchStatus("isdijet", 1);
    for (int r = 0; r < kNR; ++r) {
        const char* rs = kJetRSuffix[r];
        t->SetBranchStatus(Form("nJetsSub_%s", rs), 1);
        t->SetBranchStatus(Form("jet_sub_%s_e", rs), 1);
        t->SetBranchStatus(Form("jet_sub_%s_pt", rs), 1);
        t->SetBranchStatus(Form("jet_sub_%s_eta", rs), 1);
        t->SetBranchStatus(Form("jet_sub_%s_phi", rs), 1);
        t->SetBranchStatus(Form("jet_sub_%s_time", rs), 1);
        t->SetBranchStatus(Form("jet_sub_%s_mbd_time", rs), 1);
        t->SetBranchStatus(Form("jet_sub_%s_calib_pt", rs), 1);
        t->SetBranchStatus(Form("jet_sub_%s_emcalfrac", rs), 1);
    }

    t->SetBranchAddress("vz", &vz);
    t->SetBranchAddress("mbd_charge_sum", &mbd_charge_sum);
    t->SetBranchAddress("centbin", &centbin);   // Int_t centbin from jettreesetup.h
    t->SetBranchAddress("mbd_nhits_south", &mbd_nhits_south);
    t->SetBranchAddress("mbd_nhits_north", &mbd_nhits_north);
    t->SetBranchAddress("mbd_mean_time", &mbd_mean_time);
    t->SetBranchAddress("isdijet", isdijet);
    for (int r = 0; r < kNR; ++r) {
        const char* rs = kJetRSuffix[r];
        t->SetBranchAddress(Form("nJetsSub_%s", rs),         &nJetsSub[r]);
        t->SetBranchAddress(Form("jet_sub_%s_e", rs),         jet_sub_e[r]);
        t->SetBranchAddress(Form("jet_sub_%s_pt", rs),        jet_sub_pt[r]);
        t->SetBranchAddress(Form("jet_sub_%s_eta", rs),       jet_sub_eta[r]);
        t->SetBranchAddress(Form("jet_sub_%s_phi", rs),       jet_sub_phi[r]);
        t->SetBranchAddress(Form("jet_sub_%s_time", rs),      jet_sub_time[r]);
        t->SetBranchAddress(Form("jet_sub_%s_mbd_time", rs),  jet_sub_mbd_time[r]);
        t->SetBranchAddress(Form("jet_sub_%s_calib_pt", rs),  jet_sub_calib_pt[r]);
        t->SetBranchAddress(Form("jet_sub_%s_emcalfrac", rs), jet_sub_emcalfrac[r]);
    }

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

    std::unique_ptr<TF1>  f_timing_shift[kNR];
    std::unique_ptr<TH1D> h_timing_efficiency_bkgsys[kNR];
    for (int r = 0; r < kNR; ++r) {
        f_timing_shift[r]           = load_timing_shift_fit(kJetRSuffix[r]);
        h_timing_efficiency_bkgsys[r] = load_timing_efficiency_bkgsys(kJetRSuffix[r]);
        if (!f_timing_shift[r] || !h_timing_efficiency_bkgsys[r]) {
            std::cerr << "Failed to load timing-shift correction objects (bkgsys) for jet12 "
                      << kJetRSuffix[r] << std::endl;
            f->Close();
            return;
        }
    }

    TF1* f_trig_eff[kNR] = {nullptr};
    {
        const char* trig_path = "../TriggerEfficiency/trigger_efficiency_curves.root";
        TFile* ftrig = TFile::Open(trig_path, "READ");
        if (!ftrig || ftrig->IsZombie()) { std::cerr << "Failed to open " << trig_path << std::endl; f->Close(); return; }
        for (int r = 0; r < kNR; ++r) {
            TF1* ft = static_cast<TF1*>(ftrig->Get(Form("f_trigeff_data_live_sub_all_%s", kJetRSuffix[r])));
            if (!ft) { std::cerr << "Missing f_trigeff_data_live_sub_all_" << kJetRSuffix[r] << " in " << trig_path << std::endl; ftrig->Close(); f->Close(); return; }
            f_trig_eff[r] = static_cast<TF1*>(ft->Clone(Form("f_trig_eff_%s", kJetRSuffix[r])));
        }
        ftrig->Close();
    }

    const char* emfrac_suffix = emfrac_suffix_top;
    std::string output_path = final_output_path;
    if (thread_id >= 0) output_path.insert(output_path.find(".root"), Form("_thread%d", thread_id));
    TFile* wf = new TFile(output_path.c_str(), "RECREATE");

    TH1D* h_sub_jet_pt_calib_bkgpuritysys_cent_all[kNR];
    TH1D* h_sub_jet_pt_calib_bkgpuritysys_cent[kNR][nCentBins];
    for (int r = 0; r < kNR; ++r) {
        const char* rs = kJetRSuffix[r];
        h_sub_jet_pt_calib_bkgpuritysys_cent_all[r] =
            new TH1D(Form("h_sub_jet_pt_calib_bkgpuritysys_cent_all_%s", rs), "", n_ptbinjet_calib, ptbinjet_calib);
        h_sub_jet_pt_calib_bkgpuritysys_cent_all[r]->Sumw2();
        for (int ic = 0; ic < nCentBins; ++ic) {
            h_sub_jet_pt_calib_bkgpuritysys_cent[r][ic] =
                new TH1D(Form("h_sub_jet_pt_calib_bkgpuritysys_cent_%d_%s", ic, rs), "", n_ptbinjet_calib, ptbinjet_calib);
            h_sub_jet_pt_calib_bkgpuritysys_cent[r][ic]->Sumw2();
        }
    }

    const Long64_t nentries = t->GetEntries();
    const Long64_t loop_start = std::max<Long64_t>(0, start_entry);
    const Long64_t loop_end = (end_entry < 0 || end_entry > nentries) ? nentries : end_entry;
    for (Long64_t i = loop_start; i < loop_end; ++i) {
        t->GetEntry(i);
        if ((i - loop_start) % 1000000 == 0) {
            std::cout << "[t" << thread_id << "] Processing entry: " << i << " / " << nentries
                      << " (" << Form("%.3f", static_cast<double>(i - loop_start) / std::max<Long64_t>(1, loop_end - loop_start) * 100.0) << "% of chunk)" << std::endl;
        }

        if (!PassAnalysisEventCut(vz, mbd_nhits_south, mbd_nhits_north, mbd_charge_sum)) continue;
        int thiscentbin = FindCentBin(centbin);

        for (int r = 0; r < kNR; ++r) {
            const bool IsDijet = isdijet[r];
            double lead_sub_calib_pt = -1.0;
            for (int j = 0; j < nJetsSub[r]; ++j) {
                if (jet_sub_e[r][j] < 0) continue;
                if (jet_sub_calib_pt[r][j] > lead_sub_calib_pt) lead_sub_calib_pt = jet_sub_calib_pt[r][j];
            }
            const double trig_eff = (lead_sub_calib_pt > 0.0) ? f_trig_eff[r]->Eval(lead_sub_calib_pt) : 1.0;
            const double w_trig = (trig_eff > 0.0) ? 1.0 / trig_eff : 1.0;
            for (int j = 0; j < nJetsSub[r]; ++j) {
                if (applyDijetCut && !IsDijet) continue;
                if (jet_sub_pt[r][j] < jet_lead_pt_cut) continue;
                if (std::abs(jet_sub_eta[r][j]) >= jet_eta_cut_r[r]) continue;
                if (applyEmcalFracCut && !PassJetEmcalMinFractionCut(jet_sub_emcalfrac[r][j])) continue;
                if (applyEmcalFracCutNoUpper && !PassJetEmcalMinOnlyCut(jet_sub_emcalfrac[r][j])) continue;

                const double jet_sub_calib_pt_corr = ApplyOOInSituJESCorrection(jet_sub_calib_pt[r][j], r);
                double timing_for_cut = jet_sub_mbd_time[r][j];
                if (f_timing_shift[r]) timing_for_cut -= f_timing_shift[r]->Eval(jet_sub_emcalfrac[r][j]);

                const bool pass_bkgsys_window = std::abs(timing_for_cut) < kSubJetMbdTimeCutBkgSys;
                if (!pass_bkgsys_window) continue;

                const double timing_eff_weight =
                    get_timing_efficiency_weight(h_timing_efficiency_bkgsys[r].get(), jet_sub_calib_pt_corr);

                const double w_all = get_mbd_eff_weight(f_mbd_eff_all, jet_sub_e[r][j]) * timing_eff_weight * w_trig;
                h_sub_jet_pt_calib_bkgpuritysys_cent_all[r]->Fill(jet_sub_calib_pt_corr, w_all);
                if (thiscentbin != -1) {
                    const double w_cent = get_mbd_eff_weight(f_mbd_eff_cent[thiscentbin], jet_sub_e[r][j]) * timing_eff_weight * w_trig;
                    h_sub_jet_pt_calib_bkgpuritysys_cent[r][thiscentbin]->Fill(jet_sub_calib_pt_corr, w_cent);
                }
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
        for (int r = 0; r < kNR; ++r) {
            const char* rs = kJetRSuffix[r];
            TH1D* hp_all_sys = static_cast<TH1D*>(fpur->Get(Form("h_purity_window_cent_all_bkgpuritysys_%s", rs)));
            if (hp_all_sys) {
                h_sub_jet_pt_calib_bkgpuritysys_cent_all[r]->Multiply(hp_all_sys);
            } else {
                std::cerr << "Missing h_purity_window_cent_all_bkgpuritysys_" << rs
                          << " in " << bkgpur_path << std::endl;
            }
            for (int ic = 0; ic < nCentBins; ++ic) {
                TH1D* hp_sys = static_cast<TH1D*>(fpur->Get(Form("h_purity_window_cent_%d_bkgpuritysys_%s", ic, rs)));
                if (hp_sys) {
                    h_sub_jet_pt_calib_bkgpuritysys_cent[r][ic]->Multiply(hp_sys);
                } else {
                    std::cerr << "Missing h_purity_window_cent_" << ic
                              << "_bkgpuritysys_" << rs << " in " << bkgpur_path << std::endl;
                }
            }
        }
        fpur->Close();
    }

    wf->cd();
    for (int r = 0; r < kNR; ++r) {
        h_sub_jet_pt_calib_bkgpuritysys_cent_all[r]->Write();
        for (int ic = 0; ic < nCentBins; ++ic) {
            h_sub_jet_pt_calib_bkgpuritysys_cent[r][ic]->Write();
        }
    }
    TParameter<int>("has_mbd_efficiency_correction", 1).Write();
    TParameter<int>("has_timing_shift_correction", 1).Write();
    TParameter<int>("has_timing_efficiency_correction", 1).Write();
    TParameter<int>("kNR", kNR).Write();

    wf->Close();
    f->Close();
    std::cout << "[t" << thread_id << "] MakeInputDataRecoHistJet_bkgsys: wrote " << output_path << std::endl;
}
