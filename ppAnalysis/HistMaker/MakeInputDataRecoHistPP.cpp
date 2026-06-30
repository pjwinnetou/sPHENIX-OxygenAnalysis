#include <algorithm>
#include <cmath>
#include <iostream>
#include <memory>
#include <string>

#include "TFile.h"
#include "TF1.h"
#include "TGraphAsymmErrors.h"
#include "TH1D.h"
#include "TStyle.h"
#include "TTree.h"

#include "../Headers/basicplotutils.h"

namespace
{
constexpr int kMaxJets = 10000;
constexpr double kGlobalDataEff = 0.95;
const char *kInputTreePath = "../Skimmer/outtree_skimjetpp_data_trigger_jet10_merged.root";
const char *kEffFilePath = "output_jetefficiency.root";
const char *kEffFuncName = "jettrig_04_pt_nominal";
const char *kMbdEffFilePath = "../Corrections/mbdeff_effall_fits_mc_pp.root";
const char *kMbdEffGraphName = "g_heffall_reco";
constexpr double kMbdEffEmin = 5.0;
constexpr double kMbdEffEmax = 70.0;
const char *kOutputPath = "inputdatarecohist_pp.root";

double eval_trigger_eff(TF1 *f, const double pt)
{
    if (!f || !std::isfinite(pt)) return 1.0;
    const double x = std::clamp(pt, f->GetXmin(), f->GetXmax());
    const double eff = f->Eval(x);
    if (!std::isfinite(eff) || eff <= 0.0) return 1.0;
    return eff;
}

// Per-event MBD efficiency lookup, keyed on leading reco-sub jet ENERGY
// (the same variable the eff curve was derived against). E is clipped to
// the fit-supported range [5, 70] GeV.
double eval_mbdeff(TGraphAsymmErrors *g, const double E)
{
    const double x = std::clamp(E, kMbdEffEmin, kMbdEffEmax);
    return g->Eval(x);
}

TF1 *load_jes_var_tf1(const char *func_name)
{
    std::unique_ptr<TFile> fin(TFile::Open(OOInSituJESFile(), "READ"));
    if (!fin || fin->IsZombie()) return nullptr;
    TF1 *f = dynamic_cast<TF1 *>(fin->Get(func_name));
    if (!f) return nullptr;
    return static_cast<TF1 *>(f->Clone(Form("%s_pp_clone", func_name)));
}

double apply_jes_var(TF1 *f, const double pt)
{
    if (!f || !(pt > 0.0) || !std::isfinite(pt)) return pt;
    const double eval_pt = std::max(f->GetXmin(), std::min(pt, f->GetXmax()));
    const double response = f->Eval(eval_pt);
    if (!(response > 0.0) || !std::isfinite(response)) return pt;
    const double corrected = pt / response;
    return (corrected > 0.0 && std::isfinite(corrected)) ? corrected : pt;
}
}

void MakeInputDataRecoHistPP()
{
    gStyle->SetOptStat(0);

    TFile *fin = TFile::Open(kInputTreePath, "READ");
    if (!fin || fin->IsZombie()) {
        std::cerr << "ERROR: cannot open " << kInputTreePath << std::endl;
        return;
    }
    TTree *t = static_cast<TTree *>(fin->Get("tree"));
    if (!t) {
        std::cerr << "ERROR: tree not found in " << kInputTreePath << std::endl;
        fin->Close();
        return;
    }

    TFile *feff = TFile::Open(kEffFilePath, "READ");
    if (!feff || feff->IsZombie()) {
        std::cerr << "ERROR: cannot open " << kEffFilePath << std::endl;
        fin->Close();
        return;
    }
    TF1 *ftrig = static_cast<TF1 *>(feff->Get(kEffFuncName));
    if (!ftrig) {
        std::cerr << "ERROR: missing " << kEffFuncName << " in " << kEffFilePath << std::endl;
        feff->Close();
        fin->Close();
        return;
    }
    ftrig = static_cast<TF1 *>(ftrig->Clone("jettrig_04_pt_nominal_clone"));

    TF1 *f_jes_up   = load_jes_var_tf1("insitu_high_error_R04");
    TF1 *f_jes_down = load_jes_var_tf1("insitu_low_error_R04");
    if (!f_jes_up || !f_jes_down) {
        std::cerr << "WARNING: JES variation TF1s not found in " << OOInSituJESFile()
                  << "; jes_up/jes_down histograms will use nominal correction" << std::endl;
    }

    TFile *fmbdeff = TFile::Open(kMbdEffFilePath, "READ");
    TGraphAsymmErrors *gmbdeff = static_cast<TGraphAsymmErrors *>(
        static_cast<TGraphAsymmErrors *>(fmbdeff->Get(kMbdEffGraphName))->Clone("g_heffall_reco_clone"));
    fmbdeff->Close();

    Float_t vz = 0;
    Short_t nJetsSub = 0;
    Float_t leading_jet_pt_noetacut = 0;
    Float_t leading_jet_e_noetacut = 0;
    Float_t jet_sub_eta[kMaxJets] = {0};
    Float_t jet_sub_e[kMaxJets] = {0};
    Float_t jet_sub_calib_pt[kMaxJets] = {0};

    t->SetBranchStatus("*", 0);
    t->SetBranchStatus("vz", 1);
    t->SetBranchStatus("nJetsSub", 1);
    t->SetBranchStatus("leading_jet_pt_noetacut", 1);
    t->SetBranchStatus("leading_jet_e_noetacut", 1);
    t->SetBranchStatus("jet_sub_eta", 1);
    t->SetBranchStatus("jet_sub_e", 1);
    t->SetBranchStatus("jet_sub_calib_pt", 1);

    t->SetBranchAddress("vz", &vz);
    t->SetBranchAddress("nJetsSub", &nJetsSub);
    t->SetBranchAddress("leading_jet_pt_noetacut", &leading_jet_pt_noetacut);
    t->SetBranchAddress("leading_jet_e_noetacut", &leading_jet_e_noetacut);
    t->SetBranchAddress("jet_sub_eta", jet_sub_eta);
    t->SetBranchAddress("jet_sub_e", jet_sub_e);
    t->SetBranchAddress("jet_sub_calib_pt", jet_sub_calib_pt);

    TFile *fout = TFile::Open(kOutputPath, "RECREATE");
    TH1D *h_sub_jet_pt_calib =
        new TH1D("h_sub_jet_pt_calib", ";p_{T}^{reco, calib} [GeV];Weighted jets",
                 n_ptbinjet_jettrig_calib, ptbinjet_calib_jettrig);
    TH1D *h_sub_jet_pt_calib_fine =
        new TH1D("h_sub_jet_pt_calib_fine", ";p_{T}^{reco, calib} [GeV];Weighted jets",
                 n_ptbinjet_calib_fine, ptbinjet_calib_fine);
    TH1D *h_sub_jet_pt_calib_raw =
        new TH1D("h_sub_jet_pt_calib_raw", ";p_{T}^{reco, calib} [GeV];Jets",
                 n_ptbinjet_jettrig_calib, ptbinjet_calib_jettrig);
    TH1D *h_sub_jet_pt_calib_fine_raw =
        new TH1D("h_sub_jet_pt_calib_fine_raw", ";p_{T}^{reco, calib} [GeV];Jets",
                 n_ptbinjet_calib_fine, ptbinjet_calib_fine);
    TH1D *h_sub_jet_pt_calib_jes_up =
        new TH1D("h_sub_jet_pt_calib_jes_up", ";p_{T}^{reco, calib} [GeV];Weighted jets",
                 n_ptbinjet_jettrig_calib, ptbinjet_calib_jettrig);
    TH1D *h_sub_jet_pt_calib_jes_down =
        new TH1D("h_sub_jet_pt_calib_jes_down", ";p_{T}^{reco, calib} [GeV];Weighted jets",
                 n_ptbinjet_jettrig_calib, ptbinjet_calib_jettrig);
    h_sub_jet_pt_calib->Sumw2();
    h_sub_jet_pt_calib_fine->Sumw2();
    h_sub_jet_pt_calib_raw->Sumw2();
    h_sub_jet_pt_calib_fine_raw->Sumw2();
    h_sub_jet_pt_calib_jes_up->Sumw2();
    h_sub_jet_pt_calib_jes_down->Sumw2();

    Long64_t nentries = t->GetEntries();
    Long64_t nselected = 0;
    Long64_t nweighted_jets = 0;
    for (Long64_t i = 0; i < nentries; ++i) {
        t->GetEntry(i);
        if (i % 100000 == 0) {
            std::cout << "Processing entry: " << i << " / " << nentries
                      << " (" << Form("%.3f", 100.0 * static_cast<double>(i) / nentries) << "%)" << std::endl;
        }

        if (std::abs(vz) >= vzcut) continue;
        ++nselected;

        const double trig_eff = eval_trigger_eff(ftrig, leading_jet_pt_noetacut);

        double e_lead_sub = 0.0;
        for (int j = 0; j < nJetsSub; ++j) {
            if (std::abs(jet_sub_eta[j]) >= jet_eta_cut) continue;
            if (jet_sub_e[j] > e_lead_sub) e_lead_sub = jet_sub_e[j];
        }
        const double mbd_eff = eval_mbdeff(gmbdeff, e_lead_sub);

        const double event_weight = 1.0 / (trig_eff * mbd_eff);

        for (int j = 0; j < nJetsSub; ++j) {
            if (std::abs(jet_sub_eta[j]) >= jet_eta_cut) continue;
            const double pt_corr = ApplyOOInSituJESCorrection(jet_sub_calib_pt[j]);
            const double pt_corr_jes_up   = apply_jes_var(f_jes_up,   jet_sub_calib_pt[j]);
            const double pt_corr_jes_down = apply_jes_var(f_jes_down, jet_sub_calib_pt[j]);
            h_sub_jet_pt_calib_raw->Fill(jet_sub_calib_pt[j]);
            h_sub_jet_pt_calib_fine_raw->Fill(jet_sub_calib_pt[j]);
            h_sub_jet_pt_calib->Fill(pt_corr, event_weight);
            h_sub_jet_pt_calib_fine->Fill(pt_corr, event_weight);
            h_sub_jet_pt_calib_jes_up  ->Fill(pt_corr_jes_up,   event_weight);
            h_sub_jet_pt_calib_jes_down->Fill(pt_corr_jes_down, event_weight);
            ++nweighted_jets;
        }
    }

    const double global_scale = 1.0 / kGlobalDataEff;
    h_sub_jet_pt_calib->Scale(global_scale);
    h_sub_jet_pt_calib_fine->Scale(global_scale);
    h_sub_jet_pt_calib_jes_up->Scale(global_scale);
    h_sub_jet_pt_calib_jes_down->Scale(global_scale);

    fout->cd();
    h_sub_jet_pt_calib->Write();
    h_sub_jet_pt_calib_fine->Write();
    h_sub_jet_pt_calib_raw->Write();
    h_sub_jet_pt_calib_fine_raw->Write();
    h_sub_jet_pt_calib_jes_up->Write();
    h_sub_jet_pt_calib_jes_down->Write();
    fout->Close();

    std::cout << "Selected events: " << nselected << std::endl;
    std::cout << "Weighted jets filled: " << nweighted_jets << std::endl;
    std::cout << "Applied global scale: " << global_scale << std::endl;
    std::cout << "Wrote " << kOutputPath << std::endl;

    delete ftrig;
    delete gmbdeff;
    delete f_jes_up;
    delete f_jes_down;
    feff->Close();
    fin->Close();
}
