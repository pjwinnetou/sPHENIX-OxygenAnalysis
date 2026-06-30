#include <iostream>
#include <string>
#include <cmath>

#include "TFile.h"
#include "TH1D.h"
#include "TObjArray.h"
#include "TFractionFitter.h"
#include "TFitResult.h"
#include "TTree.h"
#include "TString.h"

#include "../Headers/basicplotutils.h"

// ---------------------------------------------------------------------------
// Helpers
// ---------------------------------------------------------------------------
static const int ntimebins = 400;
static const double tlow = -90, thigh = 115;

// Purity: fraction of h_nodijet integral in [tlow_win, thigh_win]
// that is accounted for by the signal template scaled by its fitted fraction.
struct PurityResult {
    double purity;
    double purity_err;
    double sig_frac;   // fitted signal fraction
    double sig_frac_err;
    double bkg_frac;
    double bkg_frac_err;
    bool   fit_ok;
};

// Window-integral purity estimator from the corrected residual:
// h_diff_corr = h_data - h_sig_scaled
// => h_sig_scaled(window) = h_data(window) - h_diff_corr(window)
// purity(window) = h_sig_scaled(window) / h_data(window)
PurityResult run_window_purity(TH1D* h_data, TH1D* h_bkg, double twin_lo, double twin_hi)
{
    PurityResult res{0, 0, 0, 0, 0, 0, false};
    if (!h_data || !h_bkg) return res;

    const int b1 = h_data->FindBin(twin_lo + 1e-6);
    const int b2 = h_data->FindBin(twin_hi - 1e-6);
    const double n_data_win = h_data->Integral(b1, b2);
    const double n_bkg_win  = h_bkg->Integral(b1, b2);
    if (n_data_win <= 0) return res;

    const double n_sig_win = n_data_win - n_bkg_win;
    res.sig_frac = n_sig_win / n_data_win;
    res.bkg_frac = n_bkg_win / n_data_win;
    res.purity = res.sig_frac;
    res.purity_err = 0.0;
    res.sig_frac_err = 0.0;
    res.bkg_frac_err = 0.0;
    res.fit_ok = true;
    return res;
}

// Integrate histogram between two values (using bin edges)
double integral_window(TH1D* h, double lo, double hi)
{
    int b1 = h->FindBin(lo + 1e-6);
    int b2 = h->FindBin(hi - 1e-6);
    return h->Integral(b1, b2);
}

// Chi2 template fit: h_data = f*h_sig_scaled + (1-f)*h_bkg_scaled
// Analytical solution, 1 free parameter (signal fraction f).
PurityResult run_fit_chi2(TH1D* h_data, TH1D* h_sig, TH1D* h_bkg,
                          double twin_lo, double twin_hi)
{
    PurityResult res{0, 0, 0, 0, 0, 0, false};

    double n_data = h_data->Integral();
    double n_sig  = h_sig->Integral();
    double n_bkg  = h_bkg->Integral();
    if (n_data <= 0 || n_sig <= 0 || n_bkg <= 0) return res;

    // Scale templates to same total as data
    int nbins = h_data->GetNbinsX();
    double num = 0, den = 0;
    for (int ib = 1; ib <= nbins; ib++) {
        double d  = h_data->GetBinContent(ib);
        double s  = h_sig ->GetBinContent(ib) * (n_data / n_sig);
        double b  = h_bkg ->GetBinContent(ib) * (n_data / n_bkg);
        double w  = std::max(d, 1.0); // Poisson weight
        num += (d - b) * (s - b) / w;
        den += (s - b) * (s - b) / w;
    }
    if (den <= 0) return res;

    double f = num / den;
    f = std::max(0.0, std::min(1.0, f)); // clamp to [0,1]

    // Chi2 at solution (for error estimation)
    double chi2 = 0;
    for (int ib = 1; ib <= nbins; ib++) {
        double d = h_data->GetBinContent(ib);
        double s = h_sig ->GetBinContent(ib) * (n_data / n_sig);
        double b = h_bkg ->GetBinContent(ib) * (n_data / n_bkg);
        double w = std::max(d, 1.0);
        double diff = d - f * s - (1 - f) * b;
        chi2 += diff * diff / w;
    }
    // Error on f from delta-chi2 = 1
    double f_err = (den > 0) ? 1.0 / std::sqrt(den) : 0.0;

    res.sig_frac     = f;
    res.sig_frac_err = f_err;
    res.bkg_frac     = 1.0 - f;
    res.bkg_frac_err = f_err;
    res.fit_ok       = true;

    // Purity in timing window
    double n_data_win = integral_window(h_data, twin_lo, twin_hi);
    if (n_data_win > 0) {
        double sig_template_frac = integral_window(h_sig, twin_lo, twin_hi) / n_sig;
        double n_sig_win = f * n_data * sig_template_frac;
        res.purity     = n_sig_win / n_data_win;
        res.purity_err = (f > 0) ? (f_err / f) * res.purity : 0.0;
    }

    return res;
}

// Run TFractionFitter on h_data = f_sig*h_sig + f_bkg*h_bkg.
// Returns fitted fractions and purity in the timing window.
PurityResult run_fit(TH1D* h_data, TH1D* h_sig, TH1D* h_bkg,
                     double twin_lo, double twin_hi)
{
    PurityResult res{0, 0, 0, 0, 0, 0, false};

    // TFractionFitter requires all bins >= 0 in templates
    // Clone to avoid modifying originals; floor negative bins to 0
    TH1D* hs = (TH1D*)h_sig->Clone("_hs_tmp");
    TH1D* hb = (TH1D*)h_bkg->Clone("_hb_tmp");
    for (int ib = 1; ib <= hs->GetNbinsX(); ib++) {
        if (hs->GetBinContent(ib) < 0) { hs->SetBinContent(ib, 0); hs->SetBinError(ib, 0); }
        if (hb->GetBinContent(ib) < 0) { hb->SetBinContent(ib, 0); hb->SetBinError(ib, 0); }
    }

    // Skip fit if templates or data are empty
    if (h_data->Integral() <= 0 || hs->Integral() <= 0 || hb->Integral() <= 0) {
        delete hs; delete hb;
        return res;
    }

    TObjArray* mc = new TObjArray(2);
    mc->Add(hs);
    mc->Add(hb);

    TFractionFitter* fitter = new TFractionFitter(h_data, mc, "Q");
    fitter->Constrain(0, 0.0, 1.0);
    fitter->Constrain(1, 0.0, 1.0);

    int status = fitter->Fit();
    if (status != 0) {
        delete fitter; delete mc; delete hs; delete hb;
        return res;
    }

    double f_sig, f_sig_err, f_bkg, f_bkg_err;
    fitter->GetResult(0, f_sig, f_sig_err);
    fitter->GetResult(1, f_bkg, f_bkg_err);

    res.sig_frac     = f_sig;
    res.sig_frac_err = f_sig_err;
    res.bkg_frac     = f_bkg;
    res.bkg_frac_err = f_bkg_err;
    res.fit_ok       = true;

    // Purity in timing window: (f_sig * N_sig_window) / N_data_window
    // where N_sig_window is the fraction of the signal template inside the window
    double n_data_win = integral_window(h_data, twin_lo, twin_hi);
    if (n_data_win > 0) {
        // predicted signal counts in window = f_sig * total_data * (sig_template fraction in window)
        double sig_template_frac = integral_window(hs, twin_lo, twin_hi) / hs->Integral();
        double n_sig_win = f_sig * h_data->Integral() * sig_template_frac;
        res.purity = n_sig_win / n_data_win;
        // Propagate f_sig uncertainty only (dominant)
        res.purity_err = (f_sig_err / f_sig) * res.purity;
    }

    delete fitter; delete mc; delete hs; delete hb;
    return res;
}

// ---------------------------------------------------------------------------
void FitBkgPurity(bool isMB = false, bool applyEmcalFracCut = false,
                  bool disableHybrid = false)
{
    const double twin_lo = -kSubJetMbdTimeCut;
    const double twin_hi =  kSubJetMbdTimeCut;
    const double twin_lo_sys = -kSubJetMbdTimeCutBkgSys;
    const double twin_hi_sys =  kSubJetMbdTimeCutBkgSys;
    const std::string emfrac_tag = applyEmcalFracCut ? "_emfraccut" : "";
    const std::string hybrid_tag = disableHybrid ? "_nohybrid" : "";

    TFile *fin = TFile::Open(Form("bkgpurity_timing_isMB%d%s.root", isMB, emfrac_tag.c_str()), "READ");
    if (!fin || fin->IsZombie()) { std::cerr << "Cannot open input file\n"; return; }

    TFile *wf = new TFile(Form("bkgpurity_fit_isMB%d%s%s.root", isMB, emfrac_tag.c_str(), hybrid_tag.c_str()), "RECREATE");

    const int nptbins     = n_ptbinjet_jettrig_calib;
    const int ncent_total = nCentBins + 1; // nCentBins = inclusive
    const int nptcoarse   = 4;

    auto cent_tag = [&](int ic) -> std::string {
        return (ic == nCentBins) ? "all" : Form("cent%d", ic);
    };
    auto coarse_pt_bin = [&](int ipt) -> int {
        if (ipt <= 1) return 0;
        if (ipt <= 3) return 1;
        if (ipt <= 5) return 2;
        return 3;
    };

    // Output TTrees for purity results
    // One branch layout for both methods
    struct FitVars {
        int   ipt, icent;
        float pt_lo, pt_hi;
        float sig_frac, sig_frac_err;
        float bkg_frac, bkg_frac_err;
        float purity, purity_err;
        int   fit_ok;
    };
    FitVars v1, v2, v2b, vw;

    auto make_tree = [&](const char* name, FitVars& v) -> TTree* {
        TTree* tr = new TTree(name, name);
        tr->Branch("ipt",          &v.ipt,          "ipt/I");
        tr->Branch("icent",        &v.icent,         "icent/I");
        tr->Branch("pt_lo",        &v.pt_lo,         "pt_lo/F");
        tr->Branch("pt_hi",        &v.pt_hi,         "pt_hi/F");
        tr->Branch("sig_frac",     &v.sig_frac,      "sig_frac/F");
        tr->Branch("sig_frac_err", &v.sig_frac_err,  "sig_frac_err/F");
        tr->Branch("bkg_frac",     &v.bkg_frac,      "bkg_frac/F");
        tr->Branch("bkg_frac_err", &v.bkg_frac_err,  "bkg_frac_err/F");
        tr->Branch("purity",       &v.purity,        "purity/F");
        tr->Branch("purity_err",   &v.purity_err,    "purity_err/F");
        tr->Branch("fit_ok",       &v.fit_ok,        "fit_ok/I");
        return tr;
    };

    TTree* t_method1 = make_tree("t_method1", v1);
    TTree* t_method2 = make_tree("t_method2", v2);
    TTree* t_method2b = make_tree("t_method2b", v2b);
    TTree* t_method_window = make_tree("t_method_window", vw);

    // Window-method purity stored as TH1Ds on the same binning HistMaker uses for
    // h_sub_jet_pt_calib_cent_* (jet-trig case). HistMaker dijet0 multiplies its
    // canonical data hists by these to apply the bkg-purity correction.
    auto purity_th1_name = [&](int ic) -> std::string {
        return (ic == nCentBins) ? "h_purity_window_cent_all"
                                 : Form("h_purity_window_cent_%d", ic);
    };
    TH1D* h_purity_window[ncent_total] = {nullptr};
    for (int ic = 0; ic < ncent_total; ++ic) {
        h_purity_window[ic] = new TH1D(purity_th1_name(ic).c_str(), "",
                                        nptbins, ptbinjet_calib_jettrig);
        h_purity_window[ic]->SetDirectory(nullptr);
        // default = 1.0 so unset bins do not zero out the data
        for (int ib = 1; ib <= nptbins; ++ib) {
            h_purity_window[ic]->SetBinContent(ib, 1.0);
            h_purity_window[ic]->SetBinError(ib,   0.0);
        }
    }

    // Background systematic: same window-method purity evaluated with the wider
    // +/-3 ns window (kSubJetMbdTimeCutBkgSys). HistMaker dijet0 multiplies its
    // h_sub_jet_pt_calib_bkgpuritysys_cent_* hists by these.
    auto purity_th1_name_sys = [&](int ic) -> std::string {
        return (ic == nCentBins) ? "h_purity_window_cent_all_bkgpuritysys"
                                 : Form("h_purity_window_cent_%d_bkgpuritysys", ic);
    };
    TH1D* h_purity_window_bkgpuritysys[ncent_total] = {nullptr};
    for (int ic = 0; ic < ncent_total; ++ic) {
        h_purity_window_bkgpuritysys[ic] = new TH1D(purity_th1_name_sys(ic).c_str(), "",
                                                    nptbins, ptbinjet_calib_jettrig);
        h_purity_window_bkgpuritysys[ic]->SetDirectory(nullptr);
        for (int ib = 1; ib <= nptbins; ++ib) {
            h_purity_window_bkgpuritysys[ic]->SetBinContent(ib, 1.0);
            h_purity_window_bkgpuritysys[ic]->SetBinError(ib,   0.0);
        }
    }

    // Load global (pT+cent integrated) templates for method 2
    TH1D* h_sig_global = (TH1D*)fin->Get("h_dijet_ptall_all");
    TH1D* h_bkg_global = (TH1D*)fin->Get("h_diff_corr_ptall_all");
    if (!h_sig_global || !h_bkg_global) {
        std::cerr << "Cannot load global templates\n"; return;
    }

    // Build coarse-pT, per-centrality templates for method 2b.
    TH1D* h_sig_coarse[nptcoarse][ncent_total];
    TH1D* h_bkg_coarse[nptcoarse][ncent_total];
    for (int ig = 0; ig < nptcoarse; ig++) {
        for (int ic = 0; ic < ncent_total; ic++) {
            h_sig_coarse[ig][ic] = nullptr;
            h_bkg_coarse[ig][ic] = nullptr;
        }
    }

    for (int ipt = 0; ipt < nptbins; ipt++) {
        const int ig = coarse_pt_bin(ipt);
        for (int ic = 0; ic < ncent_total; ic++) {
            std::string tag = Form("pt%d_%s", ipt, cent_tag(ic).c_str());
            TH1D* h_sig = (TH1D*)fin->Get(Form("h_dijet_%s", tag.c_str()));
            TH1D* h_bkg = (TH1D*)fin->Get(Form("h_diff_corr_%s", tag.c_str()));
            if (!h_sig || !h_bkg) continue;

            if (!h_sig_coarse[ig][ic]) {
                h_sig_coarse[ig][ic] = (TH1D*)h_sig->Clone(Form("h_sig_coarse_ptg%d_%s", ig, cent_tag(ic).c_str()));
                h_sig_coarse[ig][ic]->SetDirectory(nullptr);
                h_bkg_coarse[ig][ic] = (TH1D*)h_bkg->Clone(Form("h_bkg_coarse_ptg%d_%s", ig, cent_tag(ic).c_str()));
                h_bkg_coarse[ig][ic]->SetDirectory(nullptr);
            } else {
                h_sig_coarse[ig][ic]->Add(h_sig);
                h_bkg_coarse[ig][ic]->Add(h_bkg);
            }
        }
    }

    // Loop over all (pT, cent) cells
    for (int ipt = 0; ipt < nptbins; ipt++) {
        for (int ic = 0; ic < ncent_total; ic++) {
            std::string tag = Form("pt%d_%s", ipt, cent_tag(ic).c_str());

            TH1D* h_data = (TH1D*)fin->Get(Form("h_nodijet_%s",   tag.c_str()));
            TH1D* h_sig  = (TH1D*)fin->Get(Form("h_dijet_%s",     tag.c_str()));
            TH1D* h_bkg  = (TH1D*)fin->Get(Form("h_diff_corr_%s", tag.c_str()));

            if (!h_data || !h_sig || !h_bkg) {
                std::cerr << "Missing histograms for " << tag << "\n";
                continue;
            }

            float pt_lo = ptbinjet_calib_jettrig[ipt];
            float pt_hi = ptbinjet_calib_jettrig[ipt + 1];

            // --- Method 1: per-(pT, cent) templates ---
            PurityResult r1 = run_fit(h_data, h_sig, h_bkg, twin_lo, twin_hi);
            v1 = {ipt, ic, pt_lo, pt_hi,
                  (float)r1.sig_frac, (float)r1.sig_frac_err,
                  (float)r1.bkg_frac, (float)r1.bkg_frac_err,
                  (float)r1.purity,   (float)r1.purity_err,
                  (int)r1.fit_ok};
            t_method1->Fill();

            // --- Method 2: global (pT+cent integrated) templates, chi2 fit ---
            PurityResult r2 = run_fit_chi2(h_data, h_sig_global, h_bkg_global, twin_lo, twin_hi);
            v2 = {ipt, ic, pt_lo, pt_hi,
                  (float)r2.sig_frac, (float)r2.sig_frac_err,
                  (float)r2.bkg_frac, (float)r2.bkg_frac_err,
                  (float)r2.purity,   (float)r2.purity_err,
                  (int)r2.fit_ok};
            t_method2->Fill();

            // --- Method 2b: coarse-pT and per-centrality templates, TFractionFitter ---
            const int ig = coarse_pt_bin(ipt);
            TH1D* h_sig_2b = h_sig_coarse[ig][ic];
            TH1D* h_bkg_2b = h_bkg_coarse[ig][ic];
            PurityResult r2b = run_fit(h_data, h_sig_2b, h_bkg_2b, twin_lo, twin_hi);
            v2b = {ipt, ic, pt_lo, pt_hi,
                   (float)r2b.sig_frac, (float)r2b.sig_frac_err,
                   (float)r2b.bkg_frac, (float)r2b.bkg_frac_err,
                   (float)r2b.purity,   (float)r2b.purity_err,
                   (int)r2b.fit_ok};
            t_method2b->Fill();

            // --- Window method: direct +/- time-cut purity from corrected residual ---
            PurityResult rw = run_window_purity(h_data, h_bkg, twin_lo, twin_hi);
            vw = {ipt, ic, pt_lo, pt_hi,
                  (float)rw.sig_frac, (float)rw.sig_frac_err,
                  (float)rw.bkg_frac, (float)rw.bkg_frac_err,
                  (float)rw.purity,   (float)rw.purity_err,
                  (int)rw.fit_ok};
            t_method_window->Fill();

            if (rw.fit_ok && ipt >= 0 && ipt < nptbins) {
                h_purity_window[ic]->SetBinContent(ipt + 1, rw.purity);
                h_purity_window[ic]->SetBinError  (ipt + 1, rw.purity_err);
            }

            // --- Background systematic: window method with the wider +/-3 ns window ---
            PurityResult rw_sys = run_window_purity(h_data, h_bkg, twin_lo_sys, twin_hi_sys);
            if (rw_sys.fit_ok && ipt >= 0 && ipt < nptbins) {
                h_purity_window_bkgpuritysys[ic]->SetBinContent(ipt + 1, rw_sys.purity);
                h_purity_window_bkgpuritysys[ic]->SetBinError  (ipt + 1, rw_sys.purity_err);
            }

            // Save fitted histograms for method 1
            if (r1.fit_ok) {
                // Store a copy of data and templates for visual inspection
                TH1D* hd_out = (TH1D*)h_data->Clone(Form("h_data_m1_%s",    tag.c_str()));
                TH1D* hs_out = (TH1D*)h_sig ->Clone(Form("h_sig_m1_%s",     tag.c_str()));
                TH1D* hb_out = (TH1D*)h_bkg ->Clone(Form("h_bkg_m1_%s",     tag.c_str()));
                wf->cd();
                hd_out->Write(); hs_out->Write(); hb_out->Write();
            }

            std::cout << Form("[M1] %s  sig=%.3f±%.3f  bkg=%.3f±%.3f  purity=%.3f  ok=%d\n",
                              tag.c_str(), r1.sig_frac, r1.sig_frac_err,
                              r1.bkg_frac, r1.bkg_frac_err, r1.purity, r1.fit_ok);
            std::cout << Form("[M2] %s  sig=%.3f±%.3f  bkg=%.3f±%.3f  purity=%.3f  ok=%d\n",
                              tag.c_str(), r2.sig_frac, r2.sig_frac_err,
                              r2.bkg_frac, r2.bkg_frac_err, r2.purity, r2.fit_ok);
            std::cout << Form("[M2b] %s  sig=%.3f±%.3f  bkg=%.3f±%.3f  purity=%.3f  ok=%d\n",
                              tag.c_str(), r2b.sig_frac, r2b.sig_frac_err,
                              r2b.bkg_frac, r2b.bkg_frac_err, r2b.purity, r2b.fit_ok);
            std::cout << Form("[MW] %s  sig=%.3f  bkg=%.3f  purity=%.3f  ok=%d\n",
                              tag.c_str(), rw.sig_frac,
                              rw.bkg_frac, rw.purity, rw.fit_ok);
        }
    }

    // ── Nominal hybrid (v2): for pT >= 30 GeV (bin index >= 4), replace each
    // per-centrality window purity with the inclusive (cent_all) value.
    // Centrality dependence of background remains at low pT (bins 1-3), but at
    // high pT statistics in peripheral bins collapse and per-cent purity is noisy,
    // so inclusive is used to smooth the correction.
    if (!disableHybrid) {
        const int kHybridStartBin = 4; // pT >= 30 GeV
        const int kCentAllIdx     = nCentBins; // = ncent_total - 1
        TH1D* h_all     = h_purity_window[kCentAllIdx];
        TH1D* h_all_sys = h_purity_window_bkgpuritysys[kCentAllIdx];
        if (h_all) {
            for (int ic = 0; ic < nCentBins; ++ic) {
                if (!h_purity_window[ic]) continue;
                for (int b = kHybridStartBin; b <= h_purity_window[ic]->GetNbinsX(); ++b) {
                    h_purity_window[ic]->SetBinContent(b, h_all->GetBinContent(b));
                    h_purity_window[ic]->SetBinError  (b, h_all->GetBinError(b));
                }
                if (h_all_sys && h_purity_window_bkgpuritysys[ic]) {
                    for (int b = kHybridStartBin; b <= h_purity_window_bkgpuritysys[ic]->GetNbinsX(); ++b) {
                        h_purity_window_bkgpuritysys[ic]->SetBinContent(b, h_all_sys->GetBinContent(b));
                        h_purity_window_bkgpuritysys[ic]->SetBinError  (b, h_all_sys->GetBinError(b));
                    }
                }
            }
            std::cout << "FitBkgPurity: hybrid v2 applied — per-cent purity replaced by cent_all "
                      << "for pT >= 30 GeV (bins " << kHybridStartBin << "+) in cent0..cent"
                      << nCentBins - 1 << std::endl;
        }
    }

    wf->cd();
    for (int ig = 0; ig < nptcoarse; ig++) {
        for (int ic = 0; ic < ncent_total; ic++) {
            if (h_sig_coarse[ig][ic]) h_sig_coarse[ig][ic]->Write();
            if (h_bkg_coarse[ig][ic]) h_bkg_coarse[ig][ic]->Write();
        }
    }
    t_method1->Write();
    t_method2->Write();
    t_method2b->Write();
    t_method_window->Write();
    for (int ic = 0; ic < ncent_total; ++ic) {
        if (h_purity_window[ic]) h_purity_window[ic]->Write();
        if (h_purity_window_bkgpuritysys[ic]) h_purity_window_bkgpuritysys[ic]->Write();
    }
    wf->Close();
    fin->Close();

    std::cout << "Done. Output: bkgpurity_fit_isMB" << isMB << emfrac_tag << hybrid_tag << ".root\n";
}
