#include "TFile.h"
#include "TH1D.h"
#include <iostream>
#include "/sphenix/user/jpark4/sPHENIX_software/BootstrapGenerator/install/include/BootstrapGenerator/TH1Bootstrap.h"

void compare_bs_vs_th1d()
{
    TFile* fold = TFile::Open("inputdatarecohist_jet_isMB0_dijet0_preBS.root", "READ");
    TFile* fnew = TFile::Open("inputdatarecohist_jet_isMB0_dijet0.root",       "READ");
    if (!fold || fold->IsZombie() || !fnew || fnew->IsZombie()) {
        std::cerr << "Failed to open one of the files\n"; return;
    }

    const char* names[]    = {"h_sub_jet_pt_calib_cent_all",
                              "h_sub_jet_pt_calib_cent_0",
                              "h_sub_jet_pt_calib_cent_1",
                              "h_sub_jet_pt_calib_cent_2",
                              "h_sub_jet_pt_calib_cent_3"};
    const char* names_bs[] = {"h_sub_jet_pt_calib_cent_all_bs",
                              "h_sub_jet_pt_calib_cent_0_bs",
                              "h_sub_jet_pt_calib_cent_1_bs",
                              "h_sub_jet_pt_calib_cent_2_bs",
                              "h_sub_jet_pt_calib_cent_3_bs"};

    int nfail = 0, nbin_total = 0;
    for (int k = 0; k < 5; ++k) {
        TH1D* hold = dynamic_cast<TH1D*>(fold->Get(names[k]));
        TH1Bootstrap* hbs = dynamic_cast<TH1Bootstrap*>(fnew->Get(names_bs[k]));
        if (!hold) { std::cerr << "missing in old: " << names[k] << "\n"; ++nfail; continue; }
        if (!hbs)  { std::cerr << "missing in new: " << names_bs[k] << "\n"; ++nfail; continue; }
        TH1D* hnom = dynamic_cast<TH1D*>(hbs->GetNominal());
        if (!hnom) { std::cerr << "GetNominal cast failed for " << names_bs[k] << "\n"; ++nfail; continue; }

        int nb = hold->GetNbinsX();
        if (nb != hnom->GetNbinsX()) {
            std::cerr << names[k] << ": bin count mismatch " << nb << " vs " << hnom->GetNbinsX() << "\n";
            ++nfail; continue;
        }

        int diff_c = 0, diff_e = 0;
        double maxd_c = 0, maxd_e = 0;
        for (int b = 0; b <= nb + 1; ++b) {  // include under/overflow
            double co = hold->GetBinContent(b), cn = hnom->GetBinContent(b);
            double eo = hold->GetBinError(b),   en = hnom->GetBinError(b);
            if (co != cn) { ++diff_c; maxd_c = std::max(maxd_c, std::abs(co - cn)); }
            if (eo != en) { ++diff_e; maxd_e = std::max(maxd_e, std::abs(eo - en)); }
            ++nbin_total;
        }
        std::cout << names[k]
                  << "  nbins=" << nb
                  << "  content_diff_bins=" << diff_c << " (max|Δ|=" << maxd_c << ")"
                  << "  error_diff_bins=" << diff_e   << " (max|Δ|=" << maxd_e << ")"
                  << std::endl;
        if (diff_c || diff_e) ++nfail;
    }

    std::cout << "----\n";
    std::cout << (nfail == 0 ? "ALL IDENTICAL (bit-exact)" : "FAIL: mismatches present") << std::endl;

    fold->Close();
    fnew->Close();
}
