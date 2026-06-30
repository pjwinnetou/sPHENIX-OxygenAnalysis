#include <cstdlib>
#include <iostream>
#include <vector>

// Scale factors to test for MC total calo ET and MBD charge sum calibration
static const std::vector<double> calo_scale_factors = {
    1.00, 1.02, 1.04, 1.06, 1.08, 1.10, 1.12, 1.14, 1.16, 1.18,
    1.20, 1.22, 1.24, 1.26, 1.28, 1.30, 1.35, 1.40, 1.45, 1.50,
    1.55, 1.60, 1.65, 1.70, 1.80, 1.90, 2.00
};
static const std::vector<double> mbd_scale_factors = {
    1.00, 1.02, 1.04, 1.06, 1.08, 1.10, 1.12, 1.14, 1.16, 1.18,
    1.20, 1.22, 1.24, 1.26, 1.28, 1.30, 1.35, 1.40, 1.45, 1.50,
    1.55, 1.60, 1.65, 1.70, 1.80, 1.90, 2.00
};

#include <sys/wait.h>
#include <unistd.h>

#include "TFile.h"
#include "TChain.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TNtuple.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TTree.h"

#include "../Headers/analysiscuts.h"
#include "../Headers/basicplotutils.h"
#include "../Headers/mbtreesetup.h"

using namespace std;

namespace {
struct CentralityChargeBin {
    int centrality = -1;
    double charge_low = 0.0;
    double charge_high = 0.0;
};

std::vector<CentralityChargeBin> LoadCentralityChargeBins()
{
    std::vector<CentralityChargeBin> bins;
    TFile *fcent = TFile::Open("../globalmaterial/mbdana_npart_82400.root", "READ");
    if (!fcent || fcent->IsZombie()) {
        std::cerr << "Warning: could not open ../globalmaterial/mbdana_npart_82400.root" << std::endl;
        if (fcent) fcent->Close();
        return bins;
    }

    TNtuple *tn = static_cast<TNtuple *>(fcent->Get("tn_npart"));
    if (!tn) {
        std::cerr << "Warning: tn_npart missing in ../globalmaterial/mbdana_npart_82400.root" << std::endl;
        fcent->Close();
        return bins;
    }

    Float_t bin = 0.f;
    Float_t cent_low = 0.f;
    Float_t cent_high = 0.f;
    tn->SetBranchAddress("bin", &bin);
    tn->SetBranchAddress("cent_low", &cent_low);
    tn->SetBranchAddress("cent_high", &cent_high);

    const Long64_t nentries = tn->GetEntries();
    for (Long64_t i = 0; i < nentries; ++i) {
        tn->GetEntry(i);
        if (cent_low == 0.f && cent_high == 0.f) continue;
        if (cent_high <= cent_low) continue;
        const int cent_bin = static_cast<int>(bin) - 1;
        if (cent_bin < 0) continue;
        if (cent_bin == 0) {
            bins.push_back({0, static_cast<double>(cent_low), 1.0e9});
        } else {
            bins.push_back({cent_bin, cent_low, cent_high});
        }
    }

    fcent->Close();
    return bins;
}

int FindCentralityBinFromMbdChargeSum(double mbd_charge_sum,
                                      const std::vector<CentralityChargeBin> &bins)
{
    for (const auto &bin : bins) {
        if (mbd_charge_sum >= bin.charge_low && mbd_charge_sum < bin.charge_high) {
            return bin.centrality;
        }
    }
    return -1.0;
}
}

static TChain* make_mb_input_chain(bool isMC)
{
    TChain *t = new TChain("towerntup");
    if (isMC) {
        t->Add("../TTrees/MC/outtree_MB_merged.root");
    } else {
        t->Add("../TTrees/Out_Pro001_pcdb001_MBonly_VtxCut150_merged_part1.root");
        t->Add("../TTrees/Out_Pro001_pcdb001_MBonly_VtxCut150_merged_part2.root");
        t->Add("../TTrees/Out_Pro001_pcdb001_MBonly_VtxCut150_merged_part3.root");
    }
    return t;
}

static void MakeBasicHistsMB_thread(bool isMC, Long64_t start, Long64_t end, int thread)
{
    TChain *t = make_mb_input_chain(isMC);
    if (!t || t->GetEntries() <= 0) {
        cerr << "Thread id " << thread << " failed to build input chain (isMC=" << isMC << ")" << endl;
        std::exit(1);
    }
    mbtreesetup(t);
    const std::vector<CentralityChargeBin> centrality_charge_bins = LoadCentralityChargeBins();

    // Disable all branches, then enable only what this macro uses
    t->SetBranchStatus("*", 0);
    for (const char *br : {"vz", "mbd_nhits_south", "mbd_nhits_north",
                           "mbd_charge_south", "mbd_charge_north",
                           "mbd_time_south", "mbd_time_north",
                           "totalemcal_et", "totalihcal_et", "totalohcal_et",
                           "zdc_energy_south", "zdc_energy_north",
                           "ScaledTriggerBit"})
        t->SetBranchStatus(br, 1);
    if (isMC) {
        for (const char *br : {"truth_vz", "bimp", "ncoll", "npart"})
            t->SetBranchStatus(br, 1);
    }

    // No weights applied here: MakeBasicHistsMB outputs feed the weight-derivation
    // chain (vz weight, MBD weight, calo & MBD scale factors), so applying any of
    // those weights to its own histograms would be circular.

    TFile *wf = new TFile(Form("histmb_isMC%d_thread%d.root", isMC, thread), "recreate");
    TH1D *h_mbd_charge_sum = new TH1D("h_mbd_charge_sum", ";MBD charge sum;Events", 200, 0, 650);
    TH1D *h_vz = new TH1D("h_vz", "MBD z-vertex;vz [cm];Events", 160, -200, 200);
    TH1D *h_vz_mbd_nhit = new TH1D("h_vz_mbd_nhit", "MBD z-vertex (nhits #geq 1 each side);vz [cm];Events", 160, -200, 200);
    TH1D *h_totalemcal_et = new TH1D("h_totalemcal_et", "EMCal total E_{T};totalemcal_et;Events", 200, 0, 400);
    TH1D *h_totalcalo_et = new TH1D("h_totalcalo_et", "Total calorimeter E_{T};totalemcal_et + totalihcal_et + totalohcal_et;Events", 200, 0, 500);
    TH1D *h_totalcalo_et_mbd_charge_sum_lt200 = new TH1D("h_totalcalo_et_mbd_charge_sum_lt200", "Total calorimeter E_{T} (MBD charge sum < 200);totalemcal_et + totalihcal_et + totalohcal_et;Events", 200, 0, 500);
    TH2D *h_totalcalo_et_vs_mbd_charge_sum = new TH2D("h_totalcalo_et_vs_mbd_charge_sum", ";MBD charge sum;Total calo E_{T}", 200, 0, 650, 200, 0, 500);
    TH2D *h_totalcalo_et_vs_centrality = new TH2D("h_totalcalo_et_vs_centrality", ";Total calo E_{T};Centrality [%]", 200, 0, 500, 100, 0, 100);
    TH2D *h_mbd_charge_south_vs_north = new TH2D("h_mbd_charge_south_vs_north", ";MBD charge south;MBD charge north", 200, 0, 300, 200, 0, 300);
    TH2D *h_mbd_time_south_vs_north = new TH2D("h_mbd_time_south_vs_north", ";MBD time south [ns];MBD time north [ns]", 200, -20, 20, 200, -20, 20);
    TH2D *h_mbd_time_south_vs_north_nhit = new TH2D("h_mbd_time_south_vs_north_nhit", ";MBD time south [ns];MBD time north [ns]", 200, -20, 20, 200, -20, 20);
    TH2D *h_zdc_energy_sum_vs_mbd_charge_sum = nullptr;
    if (b_zdc_energy_south || b_zdc_energy_north) {
        h_zdc_energy_sum_vs_mbd_charge_sum = new TH2D("h_zdc_energy_sum_vs_mbd_charge_sum", ";MBD charge sum;ZDC energy sum", 500, 0, 450, 3000, 0, 2500);
    }
    TH1D *h_truth_vz = nullptr;
    TH1D *h_bimp = nullptr;
    TH1D *h_ncoll = nullptr;
    TH1D *h_npart = nullptr;
    // MC-only scaled total calo ET and MBD charge sum histograms
    std::vector<TH1D *> h_totalcalo_et_scaled;
    std::vector<TH1D *> h_totalcalo_et_scaled_mbd_charge_sum_lt200;
    std::vector<TH1D *> h_mbd_charge_sum_scaled;
    if (isMC) {
        for (int is = 0; is < (int)calo_scale_factors.size(); ++is) {
            h_totalcalo_et_scaled.push_back(new TH1D(Form("h_totalcalo_et_scale_%d", is), Form(";Total Calo E_{T} [GeV];Events;scale=%.2f", calo_scale_factors[is]), 200, 0, 500));
            h_totalcalo_et_scaled_mbd_charge_sum_lt200.push_back(new TH1D(Form("h_totalcalo_et_scale_%d_mbd_charge_sum_lt200", is), Form(";Total Calo E_{T} [GeV];Events;scale=%.2f;MBD charge sum < 200", calo_scale_factors[is]), 200, 0, 500));
        }
        for (int is = 0; is < (int)mbd_scale_factors.size(); ++is)
            h_mbd_charge_sum_scaled.push_back(new TH1D(Form("h_mbd_charge_sum_scale_%d", is), Form(";MBD charge sum;Events;scale=%.2f", mbd_scale_factors[is]), 200, 0, 650));
    }
    TH2D *h_vz_vs_truth_vz = nullptr;
    TH2D *h_vz_vs_truth_vz_bimp_central = nullptr;
    TH2D *h_vz_vs_truth_vz_bimp_peripheral = nullptr;
    TH2D *h_vz_vs_truth_vz_mbd_central = nullptr;
    TH2D *h_vz_vs_truth_vz_mbd_peripheral = nullptr;
    TH2D *h_vz_vs_truth_vz_mbd_nhit = nullptr;
    if (isMC) {
        h_truth_vz = new TH1D("h_truth_vz", "Truth z-vertex;truth_vz [cm];Events", 160, -200, 200);
        h_bimp = new TH1D("h_bimp", "Impact parameter;bimp;Events", 200, 0, 20);
        h_ncoll = new TH1D("h_ncoll", "N_{coll};ncoll;Events", 100, 0, 100);
        h_npart = new TH1D("h_npart", "N_{part};npart;Events", 50, 0, 50);
        h_vz_vs_truth_vz = new TH2D("h_vz_vs_truth_vz", ";truth vz [cm];reco vz [cm]", 160, -200, 200, 160, -200, 200);
        h_vz_vs_truth_vz_bimp_central = new TH2D("h_vz_vs_truth_vz_bimp_central", "Central (b < 2 fm);truth vz [cm];reco vz [cm]", 160, -200, 200, 160, -200, 200);
        h_vz_vs_truth_vz_bimp_peripheral = new TH2D("h_vz_vs_truth_vz_bimp_peripheral", "Peripheral (b > 7 fm);truth vz [cm];reco vz [cm]", 160, -200, 200, 160, -200, 200);
        h_vz_vs_truth_vz_mbd_central = new TH2D("h_vz_vs_truth_vz_mbd_central", "Central (MBD charge sum > 120);truth vz [cm];reco vz [cm]", 160, -200, 200, 160, -200, 200);
        h_vz_vs_truth_vz_mbd_peripheral = new TH2D("h_vz_vs_truth_vz_mbd_peripheral", "Peripheral (MBD charge sum < 20);truth vz [cm];reco vz [cm]", 160, -200, 200, 160, -200, 200);
        h_vz_vs_truth_vz_mbd_nhit = new TH2D("h_vz_vs_truth_vz_mbd_nhit", "MBD nhits #geq 1 each side;truth vz [cm];reco vz [cm]", 160, -200, 200, 160, -200, 200);
    }

    Long64_t nentries = t->GetEntries();
    Long64_t maxEntries = -1;
    if (const char *maxEntriesEnv = std::getenv("MB_MAX_ENTRIES")) maxEntries = std::atoll(maxEntriesEnv);
    if (maxEntries >= 0 && maxEntries < nentries) nentries = maxEntries;

    if (end < 0 || end > nentries) end = nentries;
    if (start < 0) start = 0;
    if (start >= end) {
        wf->Write();
        wf->Close();
        delete t;
        return;
    }

    const Long64_t totalevents = end - start;
    Long64_t processed_events = 0;
    cout << "Thread id " << thread << " starting range [" << start << ", " << end << ")" << endl;
    for (Long64_t i = start; i < end; ++i) {
        t->GetEntry(i);
        if (processed_events % 100000 == 0) cout << "Thread id " << thread << " Processing entry " << processed_events << " / " << totalevents << " (" << (double)(processed_events) / totalevents * 100.0 << "%)" << endl;
        processed_events++;
        if (!isMC && ScaledTriggerBit[14] != 1) continue;

        const bool pass_nhit = PassAnalysisMbdNhitCut(mbd_nhits_south, mbd_nhits_north);
        const bool pass_vz_tight = PassAnalysisVzCut(vz);
        const double mbd_charge_sum = mbd_charge_south + mbd_charge_north;
        // Weight-derivation input: vz + nhit only. No analytic mbd_charge_sum cap here —
        // that gets applied downstream (PassAnalysisEventCut in jet pipeline, fit ranges, etc).
        const bool pass_event = pass_vz_tight && pass_nhit;
        const double totalcalo_et = totalemcal_et + totalihcal_et + totalohcal_et;
        const double zdc_energy_sum = zdc_energy_south + zdc_energy_north;
        const bool pass_mbd_charge_sum_lt200 = (mbd_charge_sum < 200.);

        // MakeBasicHistsMB is a weight-derivation input — NO weights.
        const double wmc = 1.0;

        if (pass_nhit) {
            h_mbd_time_south_vs_north->Fill(mbd_time_south, mbd_time_north, wmc);
            if (pass_event) {
                h_vz->Fill(vz, wmc);
                h_vz_mbd_nhit->Fill(vz, wmc);
                h_mbd_charge_sum->Fill(mbd_charge_sum, wmc);
                h_mbd_charge_south_vs_north->Fill(mbd_charge_south, mbd_charge_north, wmc);
                h_totalemcal_et->Fill(totalemcal_et, wmc);
                h_totalcalo_et->Fill(totalcalo_et, wmc);
                if (pass_mbd_charge_sum_lt200) h_totalcalo_et_mbd_charge_sum_lt200->Fill(totalcalo_et, wmc);
                h_totalcalo_et_vs_mbd_charge_sum->Fill(mbd_charge_sum, totalcalo_et, wmc);
                const int centrality_bin =
                    FindCentralityBinFromMbdChargeSum(mbd_charge_sum, centrality_charge_bins);
                if (centrality_bin >= 0) {
                    h_totalcalo_et_vs_centrality->Fill(totalcalo_et, centrality_bin, wmc);
                }
                h_mbd_time_south_vs_north_nhit->Fill(mbd_time_south, mbd_time_north, wmc);
                if (h_zdc_energy_sum_vs_mbd_charge_sum) h_zdc_energy_sum_vs_mbd_charge_sum->Fill(mbd_charge_sum, zdc_energy_sum, wmc);
                if (isMC) {
                    for (int is = 0; is < (int)calo_scale_factors.size(); ++is) {
                        h_totalcalo_et_scaled[is]->Fill(totalcalo_et * calo_scale_factors[is], wmc);
                        if (pass_mbd_charge_sum_lt200) {
                            h_totalcalo_et_scaled_mbd_charge_sum_lt200[is]->Fill(totalcalo_et * calo_scale_factors[is], wmc);
                        }
                    }
                    for (int is = 0; is < (int)mbd_scale_factors.size(); ++is)
                        h_mbd_charge_sum_scaled[is]->Fill(mbd_charge_sum * mbd_scale_factors[is], wmc);
                }
            }
        }

        if (isMC) {
            // raw truth vz and truth vs reco — no nhit cut
            h_truth_vz->Fill(truth_vz, wmc);
            h_vz_vs_truth_vz->Fill(truth_vz, vz, wmc);

            if (pass_nhit) {
                h_bimp->Fill(bimp, wmc);
                h_ncoll->Fill(ncoll, wmc);
                h_npart->Fill(npart, wmc);
                if (bimp < 2) h_vz_vs_truth_vz_bimp_central->Fill(truth_vz, vz, wmc);
                if (bimp > 7) h_vz_vs_truth_vz_bimp_peripheral->Fill(truth_vz, vz, wmc);
                if (mbd_charge_sum > 120) h_vz_vs_truth_vz_mbd_central->Fill(truth_vz, vz, wmc);
                if (mbd_charge_sum < 20)  h_vz_vs_truth_vz_mbd_peripheral->Fill(truth_vz, vz, wmc);
                h_vz_vs_truth_vz_mbd_nhit->Fill(truth_vz, vz, wmc);
            }
        }
    }
    cout << "Thread id " << thread << " finished range [" << start << ", " << end << ")" << endl;

    wf->cd();
    h_mbd_charge_sum->Write();
    h_vz->Write();
    h_vz_mbd_nhit->Write();
    h_totalemcal_et->Write();
    h_totalcalo_et->Write();
    h_totalcalo_et_mbd_charge_sum_lt200->Write();
    h_totalcalo_et_vs_mbd_charge_sum->Write();
    h_totalcalo_et_vs_centrality->Write();
    h_mbd_charge_south_vs_north->Write();
    h_mbd_time_south_vs_north->Write();
    h_mbd_time_south_vs_north_nhit->Write();
    if (h_zdc_energy_sum_vs_mbd_charge_sum) h_zdc_energy_sum_vs_mbd_charge_sum->Write();
    if (isMC) {
        for (auto *h : h_totalcalo_et_scaled) h->Write();
        for (auto *h : h_totalcalo_et_scaled_mbd_charge_sum_lt200) h->Write();
        for (auto *h : h_mbd_charge_sum_scaled) h->Write();
        h_truth_vz->Write();
        h_bimp->Write();
        h_ncoll->Write();
        h_npart->Write();
        h_vz_vs_truth_vz->Write();
        h_vz_vs_truth_vz_bimp_central->Write();
        h_vz_vs_truth_vz_bimp_peripheral->Write();
        h_vz_vs_truth_vz_mbd_central->Write();
        h_vz_vs_truth_vz_mbd_peripheral->Write();
        h_vz_vs_truth_vz_mbd_nhit->Write();
    }
    wf->Write();
    wf->Close();
    delete t;
}

void MakeBasicHistsMB(bool isMC = false, int nthreads = 1)
{
    gStyle->SetOptStat(0);

    TChain *t = make_mb_input_chain(isMC);
    if (!t) {
        cerr << "Failed to build input chain (isMC=" << isMC << ")" << endl;
        return;
    }

    Long64_t nentries = t->GetEntries();
    Long64_t maxEntries = -1;
    if (const char *maxEntriesEnv = std::getenv("MB_MAX_ENTRIES")) maxEntries = std::atoll(maxEntriesEnv);
    if (maxEntries >= 0 && maxEntries < nentries) nentries = maxEntries;
    delete t;

    if (nthreads < 1) nthreads = 1;
    if (nthreads > nentries && nentries > 0) nthreads = (int)nentries;
    if (nentries <= 0) {
        cerr << "No entries to process." << endl;
        return;
    }

    if (nthreads == 1) {
        MakeBasicHistsMB_thread(isMC, 0, nentries, 0);
        gSystem->Rename(Form("histmb_isMC%d_thread0.root", isMC), Form("histmb_isMC%d.root", isMC));
        return;
    }

    vector<pid_t> pids;
    vector<string> partfiles;
    Long64_t chunk = (nentries + nthreads - 1) / nthreads;

    for (int thread = 0; thread < nthreads; ++thread) {
        Long64_t start = thread * chunk;
        Long64_t end = start + chunk;
        if (end > nentries) end = nentries;
        if (start >= end) break;

        cout << "Launching thread id " << thread << " for range [" << start << ", " << end << ")" << endl;
        pid_t pid = fork();
        if (pid == 0) {
            MakeBasicHistsMB_thread(isMC, start, end, thread);
            _exit(0);
        }
        if (pid < 0) {
            cerr << "fork failed for thread id " << thread << endl;
            return;
        }
        pids.push_back(pid);
        partfiles.push_back(Form("histmb_isMC%d_thread%d.root", isMC, thread));
    }

    bool failed = false;
    for (pid_t pid : pids) {
        int status = 0;
        if (waitpid(pid, &status, 0) < 0 || !WIFEXITED(status) || WEXITSTATUS(status) != 0) failed = true;
    }
    if (failed) {
        cerr << "At least one worker failed." << endl;
        return;
    }

    string hadd_cmd = Form("hadd -f histmb_isMC%d.root", isMC);
    for (const auto &partfile : partfiles) hadd_cmd += " " + partfile;
    if (gSystem->Exec(hadd_cmd.c_str()) != 0) {
        cerr << "hadd failed." << endl;
        return;
    }
    for (const auto &partfile : partfiles) gSystem->Unlink(partfile.c_str());
}
