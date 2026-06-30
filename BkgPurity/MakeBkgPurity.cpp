#include <iostream>
#include <string>
#include <cmath>

#include "TF1.h"
#include "TFile.h"
#include "TH1D.h"
#include "TTree.h"

#include "../Headers/jettreesetup.h"
#include "../Headers/analysiscuts.h"
#include "../Headers/basicplotutils.h"

namespace {
    TF1* load_timing_shift_fit(const bool isMB)
    {
        const char* trigger_str = isMB ? "MB" : "jet12";
        TFile* fin = TFile::Open(Form("../EmfracTimingShift/subjet_emcalfrac_timing_correction_dijet1_%s.root", trigger_str), "READ");
        if (!fin || fin->IsZombie()) return nullptr;
        TF1* fit = static_cast<TF1*>(fin->Get("f_timing_shift_dijet1"));
        if (!fit) return nullptr;
        return static_cast<TF1*>(fit->Clone("f_timing_shift_bkgpurity"));
    }
}

void MakeBkgPurity(bool isMB = false, bool applyEmcalFracCut = false, bool applyTimeShiftCorrection = true)
{
    const std::string trigger_str = isMB ? "MB" : "jet12";
    const float jet_lead_pt_cut = isMB ? jet_lead_pt_cut_MBtrig : jet_lead_pt_cut_jettrig;
    const std::string emfrac_tag = applyEmcalFracCut ? "_emfraccut" : "";
    const std::string timeshift_tag = applyTimeShiftCorrection ? "" : "_notimeshift";

    // Input data tree
    TFile *f = TFile::Open(Form("../Skimmer/outree_skimjet_data_trigger_%s_merged.root", trigger_str.c_str()));
    if (!f || f->IsZombie()) { std::cerr << "Cannot open input file\n"; return; }
    TTree *t = (TTree*)f->Get("tree");
    if (!t) { std::cerr << "Cannot get tree\n"; return; }
    jettreesetup(t, false);

    t->SetBranchStatus("*", 0);
    const char* needed[] = {
        "vz", "mbd_nhits_south", "mbd_nhits_north",
        "mbd_charge_sum", "mbd_mean_time",
        "nJetsSub", "jet_sub_e", "jet_sub_pt", "jet_sub_calib_pt",
        "jet_sub_eta", "jet_sub_phi", "jet_sub_mbd_time", "jet_sub_emcalfrac", "isdijet"
    };
    for (const char* b : needed)
        if (t->GetBranch(b)) t->SetBranchStatus(b, 1);

    // Timing shift correction
    TF1* f_timing_shift = applyTimeShiftCorrection ? load_timing_shift_fit(isMB) : nullptr;
    if (applyTimeShiftCorrection && !f_timing_shift) {
        std::cerr << "Cannot load timing shift fit for " << trigger_str << "\n";
        return;
    }

    // Efficiency ratio histograms
    TFile *feff = TFile::Open(Form("../Corrections/comparison_dijet_eff_ratios%s.root", emfrac_tag.c_str()), "READ");
    if (!feff || feff->IsZombie()) {
        std::cerr << "Cannot open efficiency file "
                  << Form("../Corrections/comparison_dijet_eff_ratios%s.root", emfrac_tag.c_str())
                  << "\n";
        return;
    }
    TH1D *h_ratio_incl = (TH1D*)feff->Get("h_efficiency_reco_ratio");
    TH1D *h_ratio_cent[nCentBins];
    for (int ic = 0; ic < nCentBins; ic++)
        h_ratio_cent[ic] = (TH1D*)feff->Get(Form("h_efficiency_reco_ratio_cent%d", ic));

    // Output file
    TFile *wf = new TFile(Form("bkgpurity_timing_isMB%d%s%s.root", isMB, emfrac_tag.c_str(), timeshift_tag.c_str()), "RECREATE");

    // Histogram binning for jet_sub_mbd_time
    const int ntimebins = 400;
    const double tlow = -90, thigh = 115;

    // Booking: [pT bin][cent bin], cent bin nCentBins = inclusive
    // h_nodijet, h_dijet, h_diff, h_diff_corr
    const int nptbins = n_ptbinjet_jettrig_calib;
    const int ncent_total = nCentBins + 1; // 0..nCentBins-1 = per cent, nCentBins = inclusive

    auto cent_tag = [&](int ic) -> std::string {
        return (ic == nCentBins) ? "all" : Form("cent%d", ic);
    };

    TH1D* h_nodijet[nptbins][nCentBins + 1];
    TH1D* h_dijet  [nptbins][nCentBins + 1];

    for (int ipt = 0; ipt < nptbins; ipt++) {
        for (int ic = 0; ic < ncent_total; ic++) {
            std::string tag = Form("pt%d_%s", ipt, cent_tag(ic).c_str());
            h_nodijet[ipt][ic] = new TH1D(Form("h_nodijet_%s", tag.c_str()), "", ntimebins, tlow, thigh);
            h_dijet  [ipt][ic] = new TH1D(Form("h_dijet_%s",   tag.c_str()), "", ntimebins, tlow, thigh);
            h_nodijet[ipt][ic]->Sumw2();
            h_dijet  [ipt][ic]->Sumw2();
        }
    }

    // pT-integrated histograms (summed over all pT bins, per cent + inclusive)
    TH1D* h_nodijet_ptall[nCentBins + 1];
    TH1D* h_dijet_ptall  [nCentBins + 1];
    for (int ic = 0; ic < ncent_total; ic++) {
        std::string tag = Form("ptall_%s", cent_tag(ic).c_str());
        h_nodijet_ptall[ic] = new TH1D(Form("h_nodijet_%s", tag.c_str()), "", ntimebins, tlow, thigh);
        h_dijet_ptall  [ic] = new TH1D(Form("h_dijet_%s",   tag.c_str()), "", ntimebins, tlow, thigh);
        h_nodijet_ptall[ic]->Sumw2();
        h_dijet_ptall  [ic]->Sumw2();
    }

    // Event loop
    Long64_t nentries = t->GetEntries();
    for (Long64_t i = 0; i < nentries; i++) {
        t->GetEntry(i);
        if (i % 100000 == 0)
            std::cout << "Entry " << i << " / " << nentries
                      << Form(" (%.1f%%)\n", 100.0 * i / nentries);

        if (!PassAnalysisEventCut(vz, mbd_nhits_south, mbd_nhits_north, mbd_charge_sum)) continue;

        int thiscentbin = FindCentBin(mbd_charge_sum);
        const bool IsDijet = isdijet;

        for (int j = 0; j < nJetsSub; j++) {
            if (jet_sub_pt[j] < jet_lead_pt_cut) continue;
            if (std::abs(jet_sub_eta[j]) >= jet_eta_cut) continue;
            if (applyEmcalFracCut && !PassJetEmcalMinFractionCut(jet_sub_emcalfrac[j])) continue;

            // Find calibrated pT bin
            int ipt = -1;
            for (int k = 0; k < nptbins; k++) {
                if (jet_sub_calib_pt[j] >= ptbinjet_calib_jettrig[k] &&
                    jet_sub_calib_pt[j] <  ptbinjet_calib_jettrig[k + 1]) {
                    ipt = k;
                    break;
                }
            }
            if (ipt < 0) continue;

            double t_mbd = jet_sub_mbd_time[j];
            if (applyTimeShiftCorrection && f_timing_shift)
                t_mbd -= f_timing_shift->Eval(jet_sub_emcalfrac[j]);

            // Fill no-dijet (always)
            h_nodijet[ipt][nCentBins]->Fill(t_mbd); // inclusive
            h_nodijet_ptall[nCentBins]->Fill(t_mbd);
            if (thiscentbin >= 0 && thiscentbin < nCentBins) {
                h_nodijet[ipt][thiscentbin]->Fill(t_mbd);
                h_nodijet_ptall[thiscentbin]->Fill(t_mbd);
            }

            // Fill dijet
            if (IsDijet) {
                h_dijet[ipt][nCentBins]->Fill(t_mbd); // inclusive
                h_dijet_ptall[nCentBins]->Fill(t_mbd);
                if (thiscentbin >= 0 && thiscentbin < nCentBins) {
                    h_dijet[ipt][thiscentbin]->Fill(t_mbd);
                    h_dijet_ptall[thiscentbin]->Fill(t_mbd);
                }
            }
        }
    }

    // Write raw histograms and compute differences
    wf->cd();
    for (int ipt = 0; ipt < nptbins; ipt++) {
        double pt_center = 0.5 * (ptbinjet_calib_jettrig[ipt] + ptbinjet_calib_jettrig[ipt + 1]);

        for (int ic = 0; ic < ncent_total; ic++) {
            h_nodijet[ipt][ic]->Write();
            h_dijet  [ipt][ic]->Write();

            // Get efficiency ratio for this pT bin and centrality
            TH1D* h_ratio = (ic == nCentBins) ? h_ratio_incl : h_ratio_cent[ic];
            int ratio_bin = h_ratio->FindBin(pt_center);
            double ratio = h_ratio->GetBinContent(ratio_bin);

            std::string tag = Form("pt%d_%s", ipt, cent_tag(ic).c_str());

            // Simple difference: no_dijet - dijet
            TH1D* h_diff = (TH1D*)h_nodijet[ipt][ic]->Clone(Form("h_diff_%s", tag.c_str()));
            h_diff->Add(h_dijet[ipt][ic], -1.0);
            h_diff->Write();

            // Corrected difference: no_dijet - (1/ratio) * dijet
            TH1D* h_diff_corr = (TH1D*)h_nodijet[ipt][ic]->Clone(Form("h_diff_corr_%s", tag.c_str()));
            double scale = (ratio > 0) ? 1.0 / ratio : 0.0;
            h_diff_corr->Add(h_dijet[ipt][ic], -scale);
            h_diff_corr->Write();
        }
    }

    // pT-integrated: diff and diff_corr are built by summing per-pT corrected histograms
    // so the per-pT ratio correction is already baked in per bin
    for (int ic = 0; ic < ncent_total; ic++) {
        std::string tag = Form("ptall_%s", cent_tag(ic).c_str());
        h_nodijet_ptall[ic]->Write();
        h_dijet_ptall  [ic]->Write();

        // Simple difference (sum of per-pT simple diffs)
        TH1D* h_diff_ptall = (TH1D*)h_nodijet_ptall[ic]->Clone(Form("h_diff_%s", tag.c_str()));
        h_diff_ptall->Add(h_dijet_ptall[ic], -1.0);
        h_diff_ptall->Write();

        // Corrected difference: sum the already-corrected per-pT h_diff_corr
        TH1D* h_diff_corr_ptall = new TH1D(Form("h_diff_corr_%s", tag.c_str()), "", ntimebins, tlow, thigh);
        h_diff_corr_ptall->Sumw2();
        for (int ipt = 0; ipt < nptbins; ipt++) {
            double pt_center = 0.5 * (ptbinjet_calib_jettrig[ipt] + ptbinjet_calib_jettrig[ipt + 1]);
            TH1D* h_ratio = (ic == nCentBins) ? h_ratio_incl : h_ratio_cent[ic];
            int ratio_bin = h_ratio->FindBin(pt_center);
            double ratio = h_ratio->GetBinContent(ratio_bin);
            double scale = (ratio > 0) ? 1.0 / ratio : 0.0;
            h_diff_corr_ptall->Add(h_nodijet[ipt][ic],  1.0);
            h_diff_corr_ptall->Add(h_dijet  [ipt][ic], -scale);
        }
        h_diff_corr_ptall->Write();
    }

    wf->Close();
    f->Close();
    feff->Close();

    std::cout << "Done. Output: bkgpurity_timing_isMB" << isMB << emfrac_tag << timeshift_tag << ".root\n";
}
