#include <iostream>
#include <string>
#include <cmath>

#include "TF1.h"
#include "TFile.h"
#include "TH1D.h"
#include "TTree.h"
#include "TSystem.h"
#include <vector>
#include <sys/wait.h>
#include <unistd.h>

#include "../Headers/jettreesetup.h"
#include "../Headers/analysiscuts.h"
#include "../Headers/basicplotutils.h"

namespace {
    TF1* load_timing_shift_fit(const bool isMB, const char* rSuffix)
    {
        const char* trigger_str = isMB ? "MB" : "jet12";
        TFile* fin = TFile::Open(Form("../EmfracTimingShift/subjet_emcalfrac_timing_correction_dijet1_%s.root", trigger_str), "READ");
        if (!fin || fin->IsZombie()) return nullptr;
        TF1* fit = static_cast<TF1*>(fin->Get(Form("f_timing_shift_dijet1_%s", rSuffix)));
        if (!fit) { fin->Close(); return nullptr; }
        TF1* clone = static_cast<TF1*>(fit->Clone(Form("f_timing_shift_bkgpurity_%s", rSuffix)));
        fin->Close();
        return clone;
    }
}

static bool MakeBkgPurity_worker(bool isMB, bool applyEmcalFracCut, bool applyTimeShiftCorrection,
                                 Long64_t start, Long64_t end, int thread, const std::string& partial)
{
    const std::string trigger_str = isMB ? "MB" : "jet12";
    const float jet_lead_pt_cut = isMB ? jet_lead_pt_cut_MBtrig : jet_lead_pt_cut_jettrig;
    const std::string emfrac_tag = applyEmcalFracCut ? "_emfraccut" : "";
    const std::string timeshift_tag = applyTimeShiftCorrection ? "" : "_notimeshift";

    // Input data tree
    TFile *f = TFile::Open(Form("../Skimmer/outree_skimjet_data_trigger_%s_merged.root", trigger_str.c_str()));
    if (!f || f->IsZombie()) { std::cerr << "Cannot open input file\n"; return false; }
    TTree *t = (TTree*)f->Get("tree");
    if (!t) { std::cerr << "Cannot get tree\n"; return false; }
    jettreesetup(t, false);

    t->SetBranchStatus("*", 0);
    const char* needed_common[] = {
        "vz", "mbd_nhits_south", "mbd_nhits_north",
        "mbd_charge_sum", "centbin", "mbd_mean_time", "isdijet"
    };
    for (const char* b : needed_common)
        if (t->GetBranch(b)) t->SetBranchStatus(b, 1);
    for (int r = 0; r < kNR; ++r) {
        const char* rs = kJetRSuffix[r];
        for (const char* stem : {"nJetsSub_%s", "jet_sub_%s_e", "jet_sub_%s_pt", "jet_sub_%s_calib_pt",
                                  "jet_sub_%s_eta", "jet_sub_%s_phi", "jet_sub_%s_mbd_time", "jet_sub_%s_emcalfrac"}) {
            const char* bn = Form(stem, rs);
            if (t->GetBranch(bn)) t->SetBranchStatus(bn, 1);
        }
    }

    // Timing shift correction (per-R)
    TF1* f_timing_shift[kNR] = {nullptr};
    if (applyTimeShiftCorrection) {
        for (int r = 0; r < kNR; ++r) {
            f_timing_shift[r] = load_timing_shift_fit(isMB, kJetRSuffix[r]);
            if (!f_timing_shift[r]) {
                std::cerr << "Cannot load timing shift fit for " << trigger_str << " " << kJetRSuffix[r] << "\n";
                return false;
            }
        }
    }

    // Histogram binning for jet_sub_mbd_time
    const int ntimebins = 400;
    const double tlow = -90, thigh = 115;

    const int nptbins = n_ptbinjet_jettrig_calib;
    const int ncent_total = nCentBins + 1;

    auto cent_tag = [&](int ic) -> std::string {
        return (ic == nCentBins) ? "all" : Form("cent%d", ic);
    };

    TH1D* h_nodijet[kNR][nptbins][nCentBins + 1];
    TH1D* h_dijet  [kNR][nptbins][nCentBins + 1];

    for (int r = 0; r < kNR; ++r) {
        const char* rs = kJetRSuffix[r];
        for (int ipt = 0; ipt < nptbins; ipt++) {
            for (int ic = 0; ic < ncent_total; ic++) {
                std::string tag = Form("pt%d_%s_%s", ipt, cent_tag(ic).c_str(), rs);
                h_nodijet[r][ipt][ic] = new TH1D(Form("h_nodijet_%s", tag.c_str()), "", ntimebins, tlow, thigh);
                h_dijet  [r][ipt][ic] = new TH1D(Form("h_dijet_%s",   tag.c_str()), "", ntimebins, tlow, thigh);
                h_nodijet[r][ipt][ic]->Sumw2();
                h_dijet  [r][ipt][ic]->Sumw2();
            }
        }
    }

    TH1D* h_nodijet_ptall[kNR][nCentBins + 1];
    TH1D* h_dijet_ptall  [kNR][nCentBins + 1];
    for (int r = 0; r < kNR; ++r) {
        const char* rs = kJetRSuffix[r];
        for (int ic = 0; ic < ncent_total; ic++) {
            std::string tag = Form("ptall_%s_%s", cent_tag(ic).c_str(), rs);
            h_nodijet_ptall[r][ic] = new TH1D(Form("h_nodijet_%s", tag.c_str()), "", ntimebins, tlow, thigh);
            h_dijet_ptall  [r][ic] = new TH1D(Form("h_dijet_%s",   tag.c_str()), "", ntimebins, tlow, thigh);
            h_nodijet_ptall[r][ic]->Sumw2();
            h_dijet_ptall  [r][ic]->Sumw2();
        }
    }

    // Event loop
    for (Long64_t i = start; i < end; i++) {
        t->GetEntry(i);
        if ((i - start) % 1000000 == 0)
            std::cout << "Thread " << thread << " entry " << (i - start) << " / " << (end - start)
                      << Form(" (%.1f%%)\n", 100.0 * (i - start) / (end - start));

        if (!PassAnalysisEventCut(vz, mbd_nhits_south, mbd_nhits_north, mbd_charge_sum)) continue;

        int thiscentbin = FindCentBin(centbin);

        for (int r = 0; r < kNR; ++r) {
            const bool IsDijet = isdijet[r];
            for (int j = 0; j < nJetsSub[r]; j++) {
                if (jet_sub_pt[r][j] < jet_lead_pt_cut) continue;
                if (std::abs(jet_sub_eta[r][j]) >= jet_eta_cut_r[r]) continue;
                if (applyEmcalFracCut && !PassJetEmcalMinFractionCut(jet_sub_emcalfrac[r][j])) continue;

                // Find calibrated pT bin
                int ipt = -1;
                for (int k = 0; k < nptbins; k++) {
                    if (jet_sub_calib_pt[r][j] >= ptbinjet_calib_jettrig[k] &&
                        jet_sub_calib_pt[r][j] <  ptbinjet_calib_jettrig[k + 1]) {
                        ipt = k;
                        break;
                    }
                }
                if (ipt < 0) continue;

                double t_mbd = jet_sub_mbd_time[r][j];
                if (applyTimeShiftCorrection && f_timing_shift[r])
                    t_mbd -= f_timing_shift[r]->Eval(jet_sub_emcalfrac[r][j]);

                // Fill no-dijet (always)
                h_nodijet[r][ipt][nCentBins]->Fill(t_mbd); // inclusive
                h_nodijet_ptall[r][nCentBins]->Fill(t_mbd);
                if (thiscentbin >= 0 && thiscentbin < nCentBins) {
                    h_nodijet[r][ipt][thiscentbin]->Fill(t_mbd);
                    h_nodijet_ptall[r][thiscentbin]->Fill(t_mbd);
                }

                // Fill dijet
                if (IsDijet) {
                    h_dijet[r][ipt][nCentBins]->Fill(t_mbd); // inclusive
                    h_dijet_ptall[r][nCentBins]->Fill(t_mbd);
                    if (thiscentbin >= 0 && thiscentbin < nCentBins) {
                        h_dijet[r][ipt][thiscentbin]->Fill(t_mbd);
                        h_dijet_ptall[r][thiscentbin]->Fill(t_mbd);
                    }
                }
            }
        }
    }

    TFile* fpart = new TFile(partial.c_str(), "RECREATE");
    fpart->cd();
    for (int r = 0; r < kNR; ++r) {
        for (int ipt = 0; ipt < nptbins; ipt++)
            for (int ic = 0; ic < ncent_total; ic++) { h_nodijet[r][ipt][ic]->Write(); h_dijet[r][ipt][ic]->Write(); }
        for (int ic = 0; ic < ncent_total; ic++) { h_nodijet_ptall[r][ic]->Write(); h_dijet_ptall[r][ic]->Write(); }
    }
    fpart->Close();
    f->Close();
    return true;
}
void MakeBkgPurity(bool isMB = false, bool applyEmcalFracCut = false, bool applyTimeShiftCorrection = true, int nthreads = 1)
{
    const std::string emfrac_tag = applyEmcalFracCut ? "_emfraccut" : "";
    const std::string timeshift_tag = applyTimeShiftCorrection ? "" : "_notimeshift";
    if (nthreads < 1) nthreads = 1;

    // Entry count for the split
    const std::string trigger_str = isMB ? "MB" : "jet12";
    Long64_t nentries = 0;
    {
        TFile* fprobe = TFile::Open(Form("../Skimmer/outree_skimjet_data_trigger_%s_merged.root", trigger_str.c_str()));
        if (!fprobe || fprobe->IsZombie()) { std::cerr << "Cannot open input file\n"; return; }
        TTree* tprobe = (TTree*)fprobe->Get("tree");
        if (!tprobe) { std::cerr << "Cannot get tree\n"; return; }
        nentries = tprobe->GetEntries();
        fprobe->Close();
    }

    // Fork the workers
    const std::string prefix = Form("tmp_bkgpurity_isMB%d%s%s", isMB, emfrac_tag.c_str(), timeshift_tag.c_str());
    const std::string merged = prefix + "_merged.root";
    std::vector<pid_t> pids;
    for (int i = 0; i < nthreads; ++i) {
        const Long64_t per = nentries / nthreads;
        const Long64_t start = i * per;
        const Long64_t end = (i == nthreads - 1) ? nentries : (i + 1) * per;
        const pid_t pid = fork();
        if (pid == 0) {
            const bool ok = MakeBkgPurity_worker(isMB, applyEmcalFracCut, applyTimeShiftCorrection,
                                                 start, end, i, Form("%s_thread%d.root", prefix.c_str(), i));
            _exit(ok ? 0 : 1);
        } else if (pid < 0) {
            std::cerr << "Fork failed!" << std::endl; return;
        }
        pids.push_back(pid);
    }
    bool all_success = true;
    for (pid_t pid : pids) {
        int status = 0;
        if (waitpid(pid, &status, 0) == -1 || !WIFEXITED(status) || WEXITSTATUS(status) != 0) {
            std::cerr << "Process " << pid << " exited with error!" << std::endl;
            all_success = false;
        }
    }
    if (!all_success) { std::cerr << "One or more threads failed..." << std::endl; return; }
    const std::string merge_cmd = Form("hadd -d $TMPDIR -f %s %s_thread*.root", merged.c_str(), prefix.c_str());
    std::cout << "Merging output files with command: " << merge_cmd << std::endl;
    if (system(merge_cmd.c_str()) != 0) { std::cerr << "Error merging files!" << std::endl; return; }
    system(Form("rm %s_thread*.root", prefix.c_str()));

    // Efficiency ratio histograms (per-R)
    TFile *feff = TFile::Open(Form("../Corrections/comparison_dijet_eff_ratios%s.root", emfrac_tag.c_str()), "READ");
    if (!feff || feff->IsZombie()) {
        std::cerr << "Cannot open efficiency file "
                  << Form("../Corrections/comparison_dijet_eff_ratios%s.root", emfrac_tag.c_str())
                  << "\n";
        return;
    }
    TH1D *h_ratio_incl[kNR] = {nullptr};
    TH1D *h_ratio_cent[kNR][nCentBins] = {{nullptr}};
    for (int r = 0; r < kNR; ++r) {
        const char* rs = kJetRSuffix[r];
        h_ratio_incl[r] = (TH1D*)feff->Get(Form("h_efficiency_reco_ratio_%s", rs));
        for (int ic = 0; ic < nCentBins; ic++)
            h_ratio_cent[r][ic] = (TH1D*)feff->Get(Form("h_efficiency_reco_ratio_cent%d_%s", ic, rs));
    }

    // Output file
    TFile *wf = new TFile(Form("bkgpurity_timing_isMB%d%s%s.root", isMB, emfrac_tag.c_str(), timeshift_tag.c_str()), "RECREATE");

    // Histogram binning for jet_sub_mbd_time
    const int ntimebins = 400;
    const double tlow = -90, thigh = 115;

    const int nptbins = n_ptbinjet_jettrig_calib;
    const int ncent_total = nCentBins + 1;

    auto cent_tag = [&](int ic) -> std::string {
        return (ic == nCentBins) ? "all" : Form("cent%d", ic);
    };

    // Read back the merged raw histograms
    TFile* fmerged = TFile::Open(merged.c_str(), "READ");
    if (!fmerged || fmerged->IsZombie()) { std::cerr << "Cannot open merged file\n"; return; }
    auto get_merged = [&](const char* name) -> TH1D* {
        TH1D* h = (TH1D*)fmerged->Get(name);
        if (!h) { std::cerr << "Missing " << name << " in merged file\n"; return nullptr; }
        h = (TH1D*)h->Clone(name);
        h->SetDirectory(nullptr);
        return h;
    };
    TH1D* h_nodijet[kNR][nptbins][nCentBins + 1];
    TH1D* h_dijet  [kNR][nptbins][nCentBins + 1];
    TH1D* h_nodijet_ptall[kNR][nCentBins + 1];
    TH1D* h_dijet_ptall  [kNR][nCentBins + 1];
    for (int r = 0; r < kNR; ++r) {
        const char* rs = kJetRSuffix[r];
        for (int ipt = 0; ipt < nptbins; ipt++) {
            for (int ic = 0; ic < ncent_total; ic++) {
                std::string tag = Form("pt%d_%s_%s", ipt, cent_tag(ic).c_str(), rs);
                h_nodijet[r][ipt][ic] = get_merged(Form("h_nodijet_%s", tag.c_str()));
                h_dijet  [r][ipt][ic] = get_merged(Form("h_dijet_%s",   tag.c_str()));
                if (!h_nodijet[r][ipt][ic] || !h_dijet[r][ipt][ic]) return;
            }
        }
        for (int ic = 0; ic < ncent_total; ic++) {
            std::string tag = Form("ptall_%s_%s", cent_tag(ic).c_str(), rs);
            h_nodijet_ptall[r][ic] = get_merged(Form("h_nodijet_%s", tag.c_str()));
            h_dijet_ptall  [r][ic] = get_merged(Form("h_dijet_%s",   tag.c_str()));
            if (!h_nodijet_ptall[r][ic] || !h_dijet_ptall[r][ic]) return;
        }
    }
    fmerged->Close();
    gSystem->Unlink(merged.c_str());

    // Write raw histograms and compute differences (per-R)
    wf->cd();
    for (int r = 0; r < kNR; ++r) {
        const char* rs = kJetRSuffix[r];
        for (int ipt = 0; ipt < nptbins; ipt++) {
            double pt_center = 0.5 * (ptbinjet_calib_jettrig[ipt] + ptbinjet_calib_jettrig[ipt + 1]);

            for (int ic = 0; ic < ncent_total; ic++) {
                h_nodijet[r][ipt][ic]->Write();
                h_dijet  [r][ipt][ic]->Write();

                // Get efficiency ratio for this pT bin and centrality
                TH1D* h_ratio = (ic == nCentBins) ? h_ratio_incl[r] : h_ratio_cent[r][ic];
                double ratio = 0.0;
                if (h_ratio) {
                    int ratio_bin = h_ratio->FindBin(pt_center);
                    ratio = h_ratio->GetBinContent(ratio_bin);
                }

                std::string tag = Form("pt%d_%s_%s", ipt, cent_tag(ic).c_str(), rs);

                // Simple difference: no_dijet - dijet
                TH1D* h_diff = (TH1D*)h_nodijet[r][ipt][ic]->Clone(Form("h_diff_%s", tag.c_str()));
                h_diff->Add(h_dijet[r][ipt][ic], -1.0);
                h_diff->Write();

                // Corrected difference: no_dijet - (1/ratio) * dijet
                TH1D* h_diff_corr = (TH1D*)h_nodijet[r][ipt][ic]->Clone(Form("h_diff_corr_%s", tag.c_str()));
                double scale = (ratio > 0) ? 1.0 / ratio : 0.0;
                h_diff_corr->Add(h_dijet[r][ipt][ic], -scale);
                h_diff_corr->Write();
            }
        }

        for (int ic = 0; ic < ncent_total; ic++) {
            std::string tag = Form("ptall_%s_%s", cent_tag(ic).c_str(), rs);
            h_nodijet_ptall[r][ic]->Write();
            h_dijet_ptall  [r][ic]->Write();

            // Simple difference (sum of per-pT simple diffs)
            TH1D* h_diff_ptall = (TH1D*)h_nodijet_ptall[r][ic]->Clone(Form("h_diff_%s", tag.c_str()));
            h_diff_ptall->Add(h_dijet_ptall[r][ic], -1.0);
            h_diff_ptall->Write();

            TH1D* h_diff_corr_ptall = new TH1D(Form("h_diff_corr_%s", tag.c_str()), "", ntimebins, tlow, thigh);
            h_diff_corr_ptall->Sumw2();
            for (int ipt = 0; ipt < nptbins; ipt++) {
                double pt_center = 0.5 * (ptbinjet_calib_jettrig[ipt] + ptbinjet_calib_jettrig[ipt + 1]);
                TH1D* h_ratio = (ic == nCentBins) ? h_ratio_incl[r] : h_ratio_cent[r][ic];
                double ratio = 0.0;
                if (h_ratio) {
                    int ratio_bin = h_ratio->FindBin(pt_center);
                    ratio = h_ratio->GetBinContent(ratio_bin);
                }
                double scale = (ratio > 0) ? 1.0 / ratio : 0.0;
                h_diff_corr_ptall->Add(h_nodijet[r][ipt][ic],  1.0);
                h_diff_corr_ptall->Add(h_dijet  [r][ipt][ic], -scale);
            }
            h_diff_corr_ptall->Write();
        }
    }

    wf->Close();
    feff->Close();

    std::cout << "Done. Output: bkgpurity_timing_isMB" << isMB << emfrac_tag << timeshift_tag << ".root\n";
}
