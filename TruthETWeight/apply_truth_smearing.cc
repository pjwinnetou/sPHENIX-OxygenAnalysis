// Apply fitted response + resolution TF1s to MC truth ΣE_T to produce a
// Gaussian-smeared "reco" prediction per event.
//
// Per event:
//   mu  = f_sumet_response_logE_pol2E(truth_sumet)         <-- <reco/truth>
//   res = f_sumet_resolution_calo  (truth_sumet)           <-- sigma_R / mu
//   sig = res * mu                                         <-- sigma of reco/truth
//   r   = gRandom->Gaus(mu, sig)
//   reco_smear = truth_sumet * r
//
// Selection: PassAnalysisEventCut (same as the fit derivation).
// Tree:      MB only (../TTrees/MC/outtree_MB_merged.root).
// TF1s are evaluated freely (no clamping) per user request — values outside
// the [5, 180] fit window are extrapolations of the fitted formulas.
//
// Run from TruthETWeight/:
//   root -l -b -q 'apply_truth_smearing.cc+'        // single thread
//   root -l -b -q 'apply_truth_smearing.cc+(20)'    // 20 forked workers

#include "TFile.h"
#include "TF1.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TParameter.h"
#include "TRandom3.h"
#include "TSystem.h"
#include "TTree.h"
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
        std::cerr << "Warning: missing r_best_calo in mb_calo_scale_fit.root" << std::endl;
    }
    f->Close();
    return out;
}

double load_best_calo_scale()
{
    TFile *f = TFile::Open("../Corrections/mb_calo_scale_fit.root", "READ");
    if (!f || f->IsZombie()) {
        std::cerr << "Warning: cannot open mb_calo_scale_fit.root, using scale=1" << std::endl;
        if (f) f->Close();
        return 1.;
    }
    TParameter<double> *p = dynamic_cast<TParameter<double> *>(f->Get("best_scale_value"));
    const double out = p ? p->GetVal() : 1.;
    if (!p) std::cerr << "Warning: missing best_scale_value, using scale=1" << std::endl;
    f->Close();
    return out;
}

bool apply_truth_smearing_worker(const char *outfile, int ithread, int nthreads)
{
    // ── Load fitted TF1s ────────────────────────────────────────────────────
    TFile *ff = TFile::Open("truth_et_response_fit.root", "READ");
    if (!ff || ff->IsZombie()) {
        std::cerr << "Cannot open truth_et_response_fit.root" << std::endl;
        if (ff) ff->Close();
        return false;
    }
    TF1 *f_resp_in = (TF1 *)ff->Get("f_sumet_response");
    TF1 *f_res_in  = (TF1 *)ff->Get("f_sumet_resolution_calo");
    if (!f_resp_in || !f_res_in) {
        std::cerr << "Missing fitted TF1s in truth_et_response_fit.root" << std::endl;
        ff->Close();
        return false;
    }
    TF1 *f_resp = (TF1 *)f_resp_in->Clone("f_resp_local");
    TF1 *f_res  = (TF1 *)f_res_in->Clone("f_res_local");
    ff->Close();

    // ── Output histograms ───────────────────────────────────────────────────
    TFile *fout = new TFile(outfile, "RECREATE");

    TH1D *h_truth_used    = new TH1D("h_truth_used",
        ";Truth #SigmaE_{T} [GeV];Events", 200, 0, 500);
    TH1D *h_reco_smear    = new TH1D("h_reco_smear",
        ";Smeared reco calo E_{T} [GeV];Events", 220, -50, 500);
    TH1D *h_reco_mc_real  = new TH1D("h_reco_mc_real",
        ";Reco calo E_{T} [GeV];Events", 220, -50, 500);
    // Binnings chosen to match the partners they're divided against in
    // draw_truth_smearing.cc: h_calo_et_mc_bestscale uses (200, 0, 500) and
    // h_calo_et_data uses (220, -50, 500).
    TH1D *h_reco_smear_bestscale = new TH1D("h_reco_smear_bestscale",
        ";Best-scaled smeared reco [GeV];Events", 200, 0, 500);
    TH1D *h_reco_smear_bestscale_weighted = new TH1D("h_reco_smear_bestscale_weighted",
        ";Weighted best-scaled smeared reco [GeV];Events", 220, -50, 500);
    TH2D *h_smear_vs_truth = new TH2D("h_smear_vs_truth",
        ";Truth #SigmaE_{T} [GeV];Smeared reco calo E_{T} [GeV]",
        200, 0, 500, 220, -50, 500);
    TH2D *h_ratio_smear_vs_truth = new TH2D("h_ratio_smear_vs_truth",
        ";Truth #SigmaE_{T} [GeV];(Smeared reco) / Truth",
        200, 0, 500, 6000, -50., 100.);
    for (TH1 *h : {(TH1*)h_truth_used,(TH1*)h_reco_smear,(TH1*)h_reco_mc_real,
                   (TH1*)h_reco_smear_bestscale,(TH1*)h_reco_smear_bestscale_weighted,
                   (TH1*)h_smear_vs_truth,(TH1*)h_ratio_smear_vs_truth}) h->Sumw2();

    // Best calo scale + data/MC ratio at best-scaled reco (for the weighted variant).
    const double best_calo_scale = load_best_calo_scale();
    TH1D *h_ratio_best_calo = load_best_calo_ratio();
    std::cout << "best calo scale = " << best_calo_scale
              << "  r_best_calo loaded: " << (h_ratio_best_calo ? "yes" : "no") << std::endl;

    // ── MC loop ─────────────────────────────────────────────────────────────
    const char *mc_path = "../TTrees/MC/outtree_MB_merged.root";
    TFile *fm = TFile::Open(mc_path, "READ");
    if (!fm || fm->IsZombie()) {
        std::cerr << "Cannot open " << mc_path << std::endl;
        return false;
    }
    TTree *tm = (TTree *)fm->Get("towerntup");
    if (!tm) {
        std::cerr << "No towerntup in " << mc_path << std::endl;
        fm->Close();
        return false;
    }
    mbtreesetup(tm);
    Float_t truth_sumet = 0.;
    if (tm->GetBranch("truth_sumet"))
        tm->SetBranchAddress("truth_sumet", &truth_sumet);
    else {
        std::cerr << "No truth_sumet branch in " << mc_path << std::endl;
        fm->Close();
        return false;
    }

    // Per-thread independent RNG seed: mix in pid so parallel workers don't
    // produce identical smearings.
    TRandom3 rnd(20260526u + 1009u * ithread + 7u * static_cast<unsigned>(getpid()));

    Long64_t n = tm->GetEntries();
    const ThreadRange range = get_thread_range(n, ithread, nthreads);
    const Long64_t nlocal = range.end - range.start;
    std::cout << "MC entries: " << n
              << "  thread " << ithread << " range [" << range.start
              << ", " << range.end << ")" << std::endl;

    for (Long64_t i = range.start; i < range.end; ++i) {
        tm->GetEntry(i);
        if (i % 1000000 == 0) {
            const Long64_t done = i - range.start;
            const double pct = nlocal > 0 ? 100. * done / nlocal : 0.;
            std::cout << "  [thread " << ithread << "] mc "
                      << done << " / " << nlocal
                      << " (" << std::fixed << std::setprecision(1) << pct << "%)"
                      << std::endl;
        }

        const double mbd_charge_sum = mbd_charge_south + mbd_charge_north;
        if (!PassAnalysisEventCut(vz, mbd_nhits_south, mbd_nhits_north, mbd_charge_sum)) continue;

        const double tE = static_cast<double>(truth_sumet);
        const double calo_et = totalemcal_et + totalihcal_et + totalohcal_et;

        const double mu  = f_resp->Eval(tE);
        const double res = f_res->Eval(tE);
        const double sig = res * mu;                  // sigma of reco/truth
        const double r   = rnd.Gaus(mu, sig);
        const double reco_smear = tE * r;

        const double reco_smear_scaled = best_calo_scale * reco_smear;
        const double w_smear = get_ratio_weight(h_ratio_best_calo, reco_smear_scaled);

        h_truth_used->Fill(tE);
        h_reco_smear->Fill(reco_smear);
        h_reco_mc_real->Fill(calo_et);
        h_reco_smear_bestscale->Fill(reco_smear_scaled);
        h_reco_smear_bestscale_weighted->Fill(reco_smear_scaled, w_smear);
        h_smear_vs_truth->Fill(tE, reco_smear);
        if (tE > 0.) h_ratio_smear_vs_truth->Fill(tE, reco_smear / tE);
    }
    fm->Close();
    delete f_resp;
    delete f_res;
    if (h_ratio_best_calo) delete h_ratio_best_calo;

    fout->cd();
    h_truth_used->Write();
    h_reco_smear->Write();
    h_reco_mc_real->Write();
    h_reco_smear_bestscale->Write();
    h_reco_smear_bestscale_weighted->Write();
    h_smear_vs_truth->Write();
    h_ratio_smear_vs_truth->Write();
    fout->Close();
    std::cout << "Wrote " << outfile << std::endl;
    return true;
}
}  // namespace

void apply_truth_smearing(int nthreads = 1)
{
    if (nthreads < 1) nthreads = 1;
    const std::string out_base = "histograms_truth_smearing.root";
    if (nthreads == 1) {
        apply_truth_smearing_worker(out_base.c_str(), 0, 1);
        return;
    }

    std::cout << "apply_truth_smearing: running with " << nthreads << " process(es)" << std::endl;
    const auto dot = out_base.find_last_of('.');
    const std::string stem = (dot == std::string::npos) ? out_base : out_base.substr(0, dot);
    const std::string ext  = (dot == std::string::npos) ? std::string(".root") : out_base.substr(dot);

    std::vector<pid_t> pids;
    for (int i = 0; i < nthreads; ++i) {
        const std::string thread_out = Form("%s_thread%d%s", stem.c_str(), i, ext.c_str());
        pid_t pid = fork();
        if (pid == 0) {
            _exit(apply_truth_smearing_worker(thread_out.c_str(), i, nthreads) ? 0 : 1);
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
    std::cout << "apply_truth_smearing: wrote " << out_base << std::endl;
}
