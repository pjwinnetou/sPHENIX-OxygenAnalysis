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
#include "../Headers/jettreesetup.h"

static const int ntimebins = 400;
static const double tlow = -90, thigh = 115;

struct PurityResult {
    double purity;
    double purity_err;
    double sig_frac;   // fitted signal fraction
    double sig_frac_err;
    double bkg_frac;
    double bkg_frac_err;
    bool   fit_ok;
};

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

PurityResult run_fit(TH1D* h_data, TH1D* h_sig, TH1D* h_bkg,
                     double twin_lo, double twin_hi)
{
    PurityResult res{0, 0, 0, 0, 0, 0, false};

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

    double n_data_win = integral_window(h_data, twin_lo, twin_hi);
    if (n_data_win > 0) {
        double sig_template_frac = integral_window(hs, twin_lo, twin_hi) / hs->Integral();
        double n_sig_win = f_sig * h_data->Integral() * sig_template_frac;
        res.purity = n_sig_win / n_data_win;
        // Propagate f_sig uncertainty only (dominant)
        res.purity_err = (f_sig_err / f_sig) * res.purity;
    }

    delete fitter; delete mc; delete hs; delete hb;
    return res;
}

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

    // Per-R output trees
    TTree* t_method1[kNR];
    TTree* t_method2[kNR];
    TTree* t_method2b[kNR];
    TTree* t_method_window[kNR];
    for (int r = 0; r < kNR; ++r) {
        const char* rs = kJetRSuffix[r];
        t_method1[r]       = make_tree(Form("t_method1_%s", rs),        v1);
        t_method2[r]       = make_tree(Form("t_method2_%s", rs),        v2);
        t_method2b[r]      = make_tree(Form("t_method2b_%s", rs),       v2b);
        t_method_window[r] = make_tree(Form("t_method_window_%s", rs),  vw);
    }

    auto purity_th1_name = [&](int ic, const char* rs) -> std::string {
        return (ic == nCentBins) ? Form("h_purity_window_cent_all_%s", rs)
                                 : Form("h_purity_window_cent_%d_%s", ic, rs);
    };
    TH1D* h_purity_window[kNR][ncent_total] = {{nullptr}};
    for (int r = 0; r < kNR; ++r) {
        const char* rs = kJetRSuffix[r];
        for (int ic = 0; ic < ncent_total; ++ic) {
            h_purity_window[r][ic] = new TH1D(purity_th1_name(ic, rs).c_str(), "",
                                              nptbins, ptbinjet_calib_jettrig);
            h_purity_window[r][ic]->SetDirectory(nullptr);
            for (int ib = 1; ib <= nptbins; ++ib) {
                h_purity_window[r][ic]->SetBinContent(ib, 1.0);
                h_purity_window[r][ic]->SetBinError(ib,   0.0);
            }
        }
    }

    auto purity_th1_name_sys = [&](int ic, const char* rs) -> std::string {
        return (ic == nCentBins) ? Form("h_purity_window_cent_all_bkgpuritysys_%s", rs)
                                 : Form("h_purity_window_cent_%d_bkgpuritysys_%s", ic, rs);
    };
    TH1D* h_purity_window_bkgpuritysys[kNR][ncent_total] = {{nullptr}};
    for (int r = 0; r < kNR; ++r) {
        const char* rs = kJetRSuffix[r];
        for (int ic = 0; ic < ncent_total; ++ic) {
            h_purity_window_bkgpuritysys[r][ic] = new TH1D(purity_th1_name_sys(ic, rs).c_str(), "",
                                                          nptbins, ptbinjet_calib_jettrig);
            h_purity_window_bkgpuritysys[r][ic]->SetDirectory(nullptr);
            for (int ib = 1; ib <= nptbins; ++ib) {
                h_purity_window_bkgpuritysys[r][ic]->SetBinContent(ib, 1.0);
                h_purity_window_bkgpuritysys[r][ic]->SetBinError(ib,   0.0);
            }
        }
    }

    // Coarse-pT + centrality templates for method 2b (per-R)
    TH1D* h_sig_coarse[kNR][nptcoarse][ncent_total] = {{{nullptr}}};
    TH1D* h_bkg_coarse[kNR][nptcoarse][ncent_total] = {{{nullptr}}};

    for (int r = 0; r < kNR; ++r) {
        const char* rs = kJetRSuffix[r];

        // Load global (pT+cent integrated) templates for method 2
        TH1D* h_sig_global = (TH1D*)fin->Get(Form("h_dijet_ptall_all_%s", rs));
        TH1D* h_bkg_global = (TH1D*)fin->Get(Form("h_diff_corr_ptall_all_%s", rs));
        if (!h_sig_global || !h_bkg_global) {
            std::cerr << "Cannot load global templates for " << rs << "\n";
            continue;
        }

        for (int ipt = 0; ipt < nptbins; ipt++) {
            const int ig = coarse_pt_bin(ipt);
            for (int ic = 0; ic < ncent_total; ic++) {
                std::string tag = Form("pt%d_%s_%s", ipt, cent_tag(ic).c_str(), rs);
                TH1D* h_sig = (TH1D*)fin->Get(Form("h_dijet_%s", tag.c_str()));
                TH1D* h_bkg = (TH1D*)fin->Get(Form("h_diff_corr_%s", tag.c_str()));
                if (!h_sig || !h_bkg) continue;

                if (!h_sig_coarse[r][ig][ic]) {
                    h_sig_coarse[r][ig][ic] = (TH1D*)h_sig->Clone(Form("h_sig_coarse_ptg%d_%s_%s", ig, cent_tag(ic).c_str(), rs));
                    h_sig_coarse[r][ig][ic]->SetDirectory(nullptr);
                    h_bkg_coarse[r][ig][ic] = (TH1D*)h_bkg->Clone(Form("h_bkg_coarse_ptg%d_%s_%s", ig, cent_tag(ic).c_str(), rs));
                    h_bkg_coarse[r][ig][ic]->SetDirectory(nullptr);
                } else {
                    h_sig_coarse[r][ig][ic]->Add(h_sig);
                    h_bkg_coarse[r][ig][ic]->Add(h_bkg);
                }
            }
        }

        // Loop over all (pT, cent) cells
        for (int ipt = 0; ipt < nptbins; ipt++) {
            for (int ic = 0; ic < ncent_total; ic++) {
                std::string tag = Form("pt%d_%s_%s", ipt, cent_tag(ic).c_str(), rs);

                TH1D* h_data = (TH1D*)fin->Get(Form("h_nodijet_%s",   tag.c_str()));
                TH1D* h_sig  = (TH1D*)fin->Get(Form("h_dijet_%s",     tag.c_str()));
                TH1D* h_bkg  = (TH1D*)fin->Get(Form("h_diff_corr_%s", tag.c_str()));

                if (!h_data || !h_sig || !h_bkg) {
                    std::cerr << "Missing histograms for " << tag << "\n";
                    continue;
                }

                float pt_lo = ptbinjet_calib_jettrig[ipt];
                float pt_hi = ptbinjet_calib_jettrig[ipt + 1];

                PurityResult r1 = run_fit(h_data, h_sig, h_bkg, twin_lo, twin_hi);
                v1 = {ipt, ic, pt_lo, pt_hi,
                      (float)r1.sig_frac, (float)r1.sig_frac_err,
                      (float)r1.bkg_frac, (float)r1.bkg_frac_err,
                      (float)r1.purity,   (float)r1.purity_err,
                      (int)r1.fit_ok};
                t_method1[r]->Fill();

                PurityResult r2 = run_fit_chi2(h_data, h_sig_global, h_bkg_global, twin_lo, twin_hi);
                v2 = {ipt, ic, pt_lo, pt_hi,
                      (float)r2.sig_frac, (float)r2.sig_frac_err,
                      (float)r2.bkg_frac, (float)r2.bkg_frac_err,
                      (float)r2.purity,   (float)r2.purity_err,
                      (int)r2.fit_ok};
                t_method2[r]->Fill();

                const int ig = coarse_pt_bin(ipt);
                TH1D* h_sig_2b = h_sig_coarse[r][ig][ic];
                TH1D* h_bkg_2b = h_bkg_coarse[r][ig][ic];
                PurityResult r2b = run_fit(h_data, h_sig_2b, h_bkg_2b, twin_lo, twin_hi);
                v2b = {ipt, ic, pt_lo, pt_hi,
                       (float)r2b.sig_frac, (float)r2b.sig_frac_err,
                       (float)r2b.bkg_frac, (float)r2b.bkg_frac_err,
                       (float)r2b.purity,   (float)r2b.purity_err,
                       (int)r2b.fit_ok};
                t_method2b[r]->Fill();

                PurityResult rw = run_window_purity(h_data, h_bkg, twin_lo, twin_hi);
                vw = {ipt, ic, pt_lo, pt_hi,
                      (float)rw.sig_frac, (float)rw.sig_frac_err,
                      (float)rw.bkg_frac, (float)rw.bkg_frac_err,
                      (float)rw.purity,   (float)rw.purity_err,
                      (int)rw.fit_ok};
                t_method_window[r]->Fill();

                if (rw.fit_ok && ipt >= 0 && ipt < nptbins) {
                    h_purity_window[r][ic]->SetBinContent(ipt + 1, rw.purity);
                    h_purity_window[r][ic]->SetBinError  (ipt + 1, rw.purity_err);
                }

                PurityResult rw_sys = run_window_purity(h_data, h_bkg, twin_lo_sys, twin_hi_sys);
                if (rw_sys.fit_ok && ipt >= 0 && ipt < nptbins) {
                    h_purity_window_bkgpuritysys[r][ic]->SetBinContent(ipt + 1, rw_sys.purity);
                    h_purity_window_bkgpuritysys[r][ic]->SetBinError  (ipt + 1, rw_sys.purity_err);
                }

                if (r1.fit_ok) {
                    TH1D* hd_out = (TH1D*)h_data->Clone(Form("h_data_m1_%s",    tag.c_str()));
                    TH1D* hs_out = (TH1D*)h_sig ->Clone(Form("h_sig_m1_%s",     tag.c_str()));
                    TH1D* hb_out = (TH1D*)h_bkg ->Clone(Form("h_bkg_m1_%s",     tag.c_str()));
                    wf->cd();
                    hd_out->Write(); hs_out->Write(); hb_out->Write();
                }

                std::cout << Form("[M1 %s] %s  sig=%.3f±%.3f  bkg=%.3f±%.3f  purity=%.3f  ok=%d\n",
                                  rs, tag.c_str(), r1.sig_frac, r1.sig_frac_err,
                                  r1.bkg_frac, r1.bkg_frac_err, r1.purity, r1.fit_ok);
            }
        }

        // Nominal hybrid (v2)
        if (!disableHybrid) {
            const int kHybridStartBin = 4;
            const int kCentAllIdx     = nCentBins;
            TH1D* h_all     = h_purity_window[r][kCentAllIdx];
            TH1D* h_all_sys = h_purity_window_bkgpuritysys[r][kCentAllIdx];
            if (h_all) {
                for (int ic = 0; ic < nCentBins; ++ic) {
                    if (!h_purity_window[r][ic]) continue;
                    for (int b = kHybridStartBin; b <= h_purity_window[r][ic]->GetNbinsX(); ++b) {
                        h_purity_window[r][ic]->SetBinContent(b, h_all->GetBinContent(b));
                        h_purity_window[r][ic]->SetBinError  (b, h_all->GetBinError(b));
                    }
                    if (h_all_sys && h_purity_window_bkgpuritysys[r][ic]) {
                        for (int b = kHybridStartBin; b <= h_purity_window_bkgpuritysys[r][ic]->GetNbinsX(); ++b) {
                            h_purity_window_bkgpuritysys[r][ic]->SetBinContent(b, h_all_sys->GetBinContent(b));
                            h_purity_window_bkgpuritysys[r][ic]->SetBinError  (b, h_all_sys->GetBinError(b));
                        }
                    }
                }
                std::cout << "FitBkgPurity: hybrid v2 applied for " << rs << std::endl;
            }
        }
    }

    wf->cd();
    for (int r = 0; r < kNR; ++r) {
        for (int ig = 0; ig < nptcoarse; ig++) {
            for (int ic = 0; ic < ncent_total; ic++) {
                if (h_sig_coarse[r][ig][ic]) h_sig_coarse[r][ig][ic]->Write();
                if (h_bkg_coarse[r][ig][ic]) h_bkg_coarse[r][ig][ic]->Write();
            }
        }
        t_method1[r]->Write();
        t_method2[r]->Write();
        t_method2b[r]->Write();
        t_method_window[r]->Write();
        for (int ic = 0; ic < ncent_total; ++ic) {
            if (h_purity_window[r][ic]) h_purity_window[r][ic]->Write();
            if (h_purity_window_bkgpuritysys[r][ic]) h_purity_window_bkgpuritysys[r][ic]->Write();
        }
    }
    wf->Close();
    fin->Close();

    std::cout << "Done. Output: bkgpurity_fit_isMB" << isMB << emfrac_tag << hybrid_tag << ".root\n";
}
