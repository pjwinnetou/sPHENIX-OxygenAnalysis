// Fill MB calo sumET histograms for:
//   (1) data vs MC (reco)        — for the data-vs-MC sumET ratio
//   (2) MC reco vs MC truth      — for the truth -> reco sumET response
//
// Selection (both data and MC): PassAnalysisEventCut + (data only) ScaledTriggerBit[14]
// MC weights: none (no vz reweighting); h_calo_et_mc_truthprop uses only the
// data/MC ratio at the truth-propagated reco prediction.
//
// Branches and binning follow Corrections/HistMaker/MakeBasicHistsMB.cpp.
//
// Run from TruthETWeight/:
//   root -l -b -q 'process_truth_et_weight.cc+'

#include "TFile.h"
#include "TF1.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TParameter.h"
#include "TTree.h"
#include "TSystem.h"
#include <iomanip>
#include <iostream>
#include <string>
#include <sys/wait.h>
#include <unistd.h>
#include <vector>

#include "../Headers/analysiscuts.h"
#include "../Headers/mbtreesetup.h"

namespace {
struct ThreadRange {
    Long64_t start = 0;
    Long64_t end = 0;
};

ThreadRange get_thread_range(Long64_t nentries, int ithread, int nthreads)
{
    if (nthreads < 1) nthreads = 1;
    const Long64_t per_thread = nentries / nthreads;
    const Long64_t start = ithread * per_thread;
    const Long64_t end = (ithread == nthreads - 1) ? nentries : (ithread + 1) * per_thread;
    return {start, end};
}

double get_ratio_weight(TH1D *h, double v)
{
    if (!h) return 1.;
    const int bin = h->GetXaxis()->FindBin(v);
    const double w = h->GetBinContent(bin);
    return (w > 0.) ? w : 1.;
}

TF1 *load_truth_response_fit()
{
    TFile *f = TFile::Open("truth_et_response_fit.root", "READ");
    if (!f || f->IsZombie()) {
        std::cerr << "Warning: cannot open truth_et_response_fit.root" << std::endl;
        if (f) f->Close();
        return nullptr;
    }
    TF1 *tmp = dynamic_cast<TF1 *>(f->Get("f_calo_sumet_vs_truth_pol2"));
    TF1 *out = nullptr;
    if (tmp) {
        out = static_cast<TF1 *>(tmp->Clone("f_calo_sumet_vs_truth_pol2_clone"));
    } else {
        std::cerr << "Warning: missing f_calo_sumet_vs_truth_pol2 in truth_et_response_fit.root" << std::endl;
    }
    f->Close();
    return out;
}

TH1D *load_best_calo_ratio()
{
    TFile *f = TFile::Open("../Corrections/mb_calo_scale_fit.root", "READ");
    if (!f || f->IsZombie()) {
        std::cerr << "Warning: cannot open ../Corrections/mb_calo_scale_fit.root" << std::endl;
        if (f) f->Close();
        return nullptr;
    }
    TH1D *tmp = dynamic_cast<TH1D *>(f->Get("r_best_calo"));
    TH1D *out = nullptr;
    if (tmp) {
        out = static_cast<TH1D *>(tmp->Clone("r_best_calo_clone"));
        out->SetDirectory(nullptr);
    } else {
        std::cerr << "Warning: missing r_best_calo in ../Corrections/mb_calo_scale_fit.root" << std::endl;
    }
    f->Close();
    return out;
}

double load_best_calo_scale()
{
    TFile *f = TFile::Open("../Corrections/mb_calo_scale_fit.root", "READ");
    if (!f || f->IsZombie()) {
        std::cerr << "Warning: cannot open ../Corrections/mb_calo_scale_fit.root, using scale=1" << std::endl;
        if (f) f->Close();
        return 1.;
    }
    TParameter<double> *p = dynamic_cast<TParameter<double> *>(f->Get("best_scale_value"));
    const double out = p ? p->GetVal() : 1.;
    if (!p) std::cerr << "Warning: missing best_scale_value in ../Corrections/mb_calo_scale_fit.root, using scale=1" << std::endl;
    f->Close();
    return out;
}

void fill_truth_sumet_hist(const char *label, const char *mc_path, TH1D *h,
                           int ithread, int nthreads)
{
    TFile *fm = TFile::Open(mc_path, "READ");
    if (!fm || fm->IsZombie()) {
        std::cerr << "Cannot open " << mc_path << std::endl;
        return;
    }

    TTree *tm = (TTree*)fm->Get("towerntup");
    if (!tm) {
        std::cerr << "No towerntup in " << mc_path << std::endl;
        fm->Close();
        return;
    }

    mbtreesetup(tm);
    Float_t truth_sumet = 0.;
    if (tm->GetBranch("truth_sumet"))
        tm->SetBranchAddress("truth_sumet", &truth_sumet);
    else {
        std::cerr << "No truth_sumet branch in " << mc_path << std::endl;
        fm->Close();
        return;
    }

    Long64_t n = tm->GetEntries();
    const ThreadRange range = get_thread_range(n, ithread, nthreads);
    std::cout << label << " entries: " << n
              << "  thread " << ithread << " range [" << range.start << ", " << range.end << ")"
              << std::endl;

    const Long64_t nlocal = range.end - range.start;
    for (Long64_t i = range.start; i < range.end; ++i) {
        tm->GetEntry(i);
        if (i % 1000000 == 0) {
            const Long64_t done = i - range.start;
            const double pct = nlocal > 0 ? 100. * done / nlocal : 0.;
            std::cout << "  [thread " << ithread << "] " << label
                      << " " << done << " / " << nlocal
                      << " (" << std::fixed << std::setprecision(1) << pct << "%)" << std::endl;
        }

        h->Fill(truth_sumet);
    }

    fm->Close();
    std::cout << label << ": filled " << h->GetEntries() << std::endl;
}

bool process_truth_et_weight_worker(const char *outfile, int ithread, int nthreads)
{
    // ── Output ───────────────────────────────────────────────────────────────
    TFile *fout = new TFile(outfile, "RECREATE");

    // Reco calo E_T can go negative (pedestal/noise) — extend lower edge to -50 GeV
    // while keeping 2.5 GeV bin width (220 bins). Truth axis stays >= 0.
    TH1D *h_calo_et_data = new TH1D("h_calo_et_data", ";Total calo E_{T} [GeV];Events", 220, -50, 500);
    TH1D *h_calo_et_mc   = new TH1D("h_calo_et_mc",   ";Total calo E_{T} [GeV];Events", 220, -50, 500);
    TH1D *h_truth_et_mc  = new TH1D("h_truth_et_mc",  ";Truth #SigmaE_{T} [GeV];Events", 200, 0, 500);
    TH1D *h_truth_et_mb_compare    = new TH1D("h_truth_et_mb_compare",    ";Truth #SigmaE_{T} [GeV];Events", 200, 0, 500);
    TH1D *h_truth_et_jet5_compare  = new TH1D("h_truth_et_jet5_compare",  ";Truth #SigmaE_{T} [GeV];Events", 200, 0, 500);
    TH1D *h_truth_et_jet50_compare = new TH1D("h_truth_et_jet50_compare", ";Truth #SigmaE_{T} [GeV];Events", 200, 0, 500);
    TH2D *h_calo_vs_truth_mc = new TH2D("h_calo_vs_truth_mc",
                                        ";Truth #SigmaE_{T} [GeV];Reco calo E_{T} [GeV]",
                                        200, 0, 500, 220, -50, 500);
    TH2D *h_ratio_vs_truth_mc = new TH2D("h_ratio_vs_truth_mc",
                                         ";Truth #SigmaE_{T} [GeV];Reco / Truth",
                                         200, 0, 500, 6000, -50., 100.);

    // Closure-test inputs: same 200/0-500 binning as Corrections histmb_isMC1.root
    // so the ratios vs Corrections' hm_best_calo divide cleanly.
    TH1D *h_calo_et_mc_bestscale = new TH1D("h_calo_et_mc_bestscale",
        ";Best-scaled total Calo E_{T} [GeV];Events", 200, 0, 500);
    TH1D *h_truth_pol2_bestscale = new TH1D("h_truth_pol2_bestscale",
        ";Best-scaled pol2(truth #SigmaE_{T}) [GeV];Events", 200, 0, 500);

    TH1D *h_vz_data   = new TH1D("h_vz_data",   ";v_{z} [cm];Events", 160, -200, 200);
    TH1D *h_vz_mc_raw = new TH1D("h_vz_mc_raw", ";v_{z} [cm];Events", 160, -200, 200);

    for (TH1 *h : {(TH1*)h_calo_et_data,(TH1*)h_calo_et_mc,(TH1*)h_truth_et_mc,
                   (TH1*)h_truth_et_mb_compare,(TH1*)h_truth_et_jet5_compare,(TH1*)h_truth_et_jet50_compare,
                   (TH1*)h_calo_vs_truth_mc,(TH1*)h_ratio_vs_truth_mc,
                   (TH1*)h_calo_et_mc_bestscale,(TH1*)h_truth_pol2_bestscale,
                   (TH1*)h_vz_data,(TH1*)h_vz_mc_raw}) h->Sumw2();

    // ── DATA loop ─────────────────────────────────────────────────────────────
    {
        const char *data_path = "../TTrees/Out_Pro001_pcdb001_MBonly_VtxCut150_merged_part1.root";
        TFile *fd = TFile::Open(data_path, "READ");
        if (!fd || fd->IsZombie()) { std::cerr << "Cannot open " << data_path << std::endl; return false; }
        TTree *td = (TTree*)fd->Get("towerntup");
        if (!td) { std::cerr << "No towerntup in " << data_path << std::endl; fd->Close(); return false; }
        mbtreesetup(td);

        Long64_t nd = td->GetEntries();
        const ThreadRange range = get_thread_range(nd, ithread, nthreads);
        std::cout << "DATA entries: " << nd
                  << "  thread " << ithread << " range [" << range.start << ", " << range.end << ")"
                  << std::endl;

        const Long64_t nlocal = range.end - range.start;
        for (Long64_t i = range.start; i < range.end; ++i) {
            td->GetEntry(i);
            if (i % 1000000 == 0) {
                const Long64_t done = i - range.start;
                const double pct = nlocal > 0 ? 100. * done / nlocal : 0.;
                std::cout << "  [thread " << ithread << "] data "
                          << done << " / " << nlocal
                          << " (" << std::fixed << std::setprecision(1) << pct << "%)" << std::endl;
            }

            if (b_ScaledTriggerBit && ScaledTriggerBit[14] != 1) continue;
            const double mbd_charge_sum = mbd_charge_south + mbd_charge_north;
            if (!PassAnalysisEventCut(vz, mbd_nhits_south, mbd_nhits_north, mbd_charge_sum)) continue;

            const double calo_et = totalemcal_et + totalihcal_et + totalohcal_et;
            h_calo_et_data->Fill(calo_et);
            h_vz_data->Fill(vz);
        }
        fd->Close();
        std::cout << "DATA: filled " << h_calo_et_data->GetEntries() << std::endl;
    }

    // ── MC loop ───────────────────────────────────────────────────────────────
    {
        const char *mc_path = "../TTrees/MC/outtree_MB_merged.root";
        TFile *fm = TFile::Open(mc_path, "READ");
        if (!fm || fm->IsZombie()) { std::cerr << "Cannot open " << mc_path << std::endl; return false; }
        TTree *tm = (TTree*)fm->Get("towerntup");
        if (!tm) { std::cerr << "No towerntup in " << mc_path << std::endl; fm->Close(); return false; }
        mbtreesetup(tm);
        Float_t truth_sumet = 0.;
        if (tm->GetBranch("truth_sumet"))
            tm->SetBranchAddress("truth_sumet", &truth_sumet);

        TF1 *f_truth_response = load_truth_response_fit();
        TH1D *h_ratio_best_calo = load_best_calo_ratio();
        const double best_calo_scale = load_best_calo_scale();
        std::cout << "Truth-propagation test: best calo scale = " << best_calo_scale << std::endl;

        Long64_t nm = tm->GetEntries();
        const ThreadRange range = get_thread_range(nm, ithread, nthreads);
        std::cout << "MC entries: " << nm
                  << "  thread " << ithread << " range [" << range.start << ", " << range.end << ")"
                  << std::endl;

        const Long64_t nlocal = range.end - range.start;
        for (Long64_t i = range.start; i < range.end; ++i) {
            tm->GetEntry(i);
            if (i % 1000000 == 0) {
                const Long64_t done = i - range.start;
                const double pct = nlocal > 0 ? 100. * done / nlocal : 0.;
                std::cout << "  [thread " << ithread << "] mc "
                          << done << " / " << nlocal
                          << " (" << std::fixed << std::setprecision(1) << pct << "%)" << std::endl;
            }

            const double mbd_charge_sum = mbd_charge_south + mbd_charge_north;
            if (!PassAnalysisEventCut(vz, mbd_nhits_south, mbd_nhits_north, mbd_charge_sum)) continue;

            const double calo_et = totalemcal_et + totalihcal_et + totalohcal_et;

            h_calo_et_mc->Fill(calo_et);
            h_truth_et_mc->Fill(truth_sumet);
            h_calo_vs_truth_mc->Fill(truth_sumet, calo_et);
            if (truth_sumet > 0.) h_ratio_vs_truth_mc->Fill(truth_sumet, calo_et / truth_sumet);

            const double calo_et_scaled = best_calo_scale * calo_et;
            h_calo_et_mc_bestscale->Fill(calo_et_scaled);

            if (f_truth_response) {
                const double reco_pred = f_truth_response->Eval(truth_sumet);
                const double reco_pred_scaled = best_calo_scale * reco_pred;
                h_truth_pol2_bestscale->Fill(reco_pred_scaled);
            }

            h_vz_mc_raw->Fill(vz);
        }
        fm->Close();
        if (f_truth_response) delete f_truth_response;
        if (h_ratio_best_calo) delete h_ratio_best_calo;
        std::cout << "MC: filled " << h_calo_et_mc->GetEntries() << std::endl;
    }

    // ── MC truth-sumET comparison loops (no cuts, no weights) ───────────────
    fill_truth_sumet_hist("MC MB compare",    "../TTrees/MC/outtree_MB_merged.root",    h_truth_et_mb_compare,    ithread, nthreads);
    fill_truth_sumet_hist("MC jet5 compare",  "../TTrees/MC/outtree_jet5_merged.root",  h_truth_et_jet5_compare,  ithread, nthreads);
    fill_truth_sumet_hist("MC jet50 compare", "../TTrees/MC/outtree_jet50_merged.root", h_truth_et_jet50_compare, ithread, nthreads);

    fout->cd();
    h_calo_et_data->Write();
    h_calo_et_mc->Write();
    h_truth_et_mc->Write();
    h_truth_et_mb_compare->Write();
    h_truth_et_jet5_compare->Write();
    h_truth_et_jet50_compare->Write();
    h_calo_vs_truth_mc->Write();
    h_ratio_vs_truth_mc->Write();
    h_calo_et_mc_bestscale->Write();
    h_truth_pol2_bestscale->Write();
    h_vz_data->Write();
    h_vz_mc_raw->Write();
    fout->Close();
    std::cout << "Wrote " << outfile << std::endl;
    return true;
}
}

void process_truth_et_weight(int nthreads = 1)
{
    if (nthreads < 1) nthreads = 1;
    const std::string out_base = "histograms_truth_et_weight.root";
    if (nthreads == 1) {
        process_truth_et_weight_worker(out_base.c_str(), 0, 1);
        return;
    }

    std::cout << "process_truth_et_weight: running with " << nthreads << " process(es)" << std::endl;
    const auto dot = out_base.find_last_of('.');
    const std::string stem = (dot == std::string::npos) ? out_base : out_base.substr(0, dot);
    const std::string ext  = (dot == std::string::npos) ? std::string(".root") : out_base.substr(dot);

    std::vector<pid_t> pids;
    for (int i = 0; i < nthreads; ++i) {
        const std::string thread_out = Form("%s_thread%d%s", stem.c_str(), i, ext.c_str());
        pid_t pid = fork();
        if (pid == 0) {
            _exit(process_truth_et_weight_worker(thread_out.c_str(), i, nthreads) ? 0 : 1);
        } else if (pid < 0) {
            std::cerr << "fork failed" << std::endl;
            break;
        }
        pids.push_back(pid);
    }

    bool all_ok = true;
    int status = 0;
    for (pid_t pid : pids) {
        if (waitpid(pid, &status, 0) == -1) {
            std::cerr << "waitpid error for pid " << pid << std::endl;
            all_ok = false;
        } else if (!WIFEXITED(status) || WEXITSTATUS(status) != 0) {
            std::cerr << "child " << pid << " failed" << std::endl;
            all_ok = false;
        }
    }
    if (!all_ok) {
        std::cerr << "One or more workers failed; not merging" << std::endl;
        return;
    }

    const std::string thread_glob = stem + "_thread*" + ext;
    const std::string merge_cmd = Form("hadd -f %s %s", out_base.c_str(), thread_glob.c_str());
    std::cout << "Merging: " << merge_cmd << std::endl;
    if (system(merge_cmd.c_str()) != 0) {
        std::cerr << "hadd failed" << std::endl;
        return;
    }

    const std::string cleanup_cmd = Form("rm -f %s", thread_glob.c_str());
    std::cout << "Cleanup: " << cleanup_cmd << std::endl;
    system(cleanup_cmd.c_str());
    std::cout << "process_truth_et_weight: wrote " << out_base << std::endl;
}
