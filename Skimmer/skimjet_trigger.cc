#include <iostream>
#include "../Headers/treesetting.h"
#include "../Headers/basicplotutils.h"
#include <vector>
#include <cmath>
#include <algorithm>
#include <glob.h>
#include <fstream>

#include "TFile.h"
#include "TChain.h"
#include "TTree.h"
#include "TMath.h"
#include "TVector2.h"


using namespace std;

static const char *kInputFilePattern = "/sphenix/tg/tg01/jets/jpark4/Run25OO/TTrees/DATA/Pro001_pcdb001_v001_VtxCut0_dst_calofitting*part*/*.root";
static const char *kInputFileList = "input_filelist_nonMBOnly.txt";

static bool make_input_filelist()
{
    glob_t matches{};
    const int glob_status = glob(kInputFilePattern, 0, nullptr, &matches);
    if(glob_status != 0 || matches.gl_pathc == 0){
        cerr << "No input files matched: " << kInputFilePattern << endl;
        globfree(&matches);
        return false;
    }

    vector<string> input_files;
    input_files.reserve(matches.gl_pathc);
    for(size_t i=0; i<matches.gl_pathc; ++i){
        const string path = matches.gl_pathv[i];
        if(path.find("MBOnly") != string::npos) continue;
        input_files.push_back(path);
    }
    globfree(&matches);

    sort(input_files.begin(), input_files.end());
    if(input_files.empty()){
        cerr << "No non-MBOnly input files matched: " << kInputFilePattern << endl;
        return false;
    }

    ofstream out(kInputFileList);
    if(!out){
        cerr << "Could not write input file list: " << kInputFileList << endl;
        return false;
    }
    for(const string &path : input_files){
        out << path << '\n';
    }

    cout << "Wrote " << input_files.size() << " files to " << kInputFileList << endl;
    return true;
}

static bool input_filelist_exists()
{
    ifstream in(kInputFileList);
    return in.good();
}

static TChain *make_input_chain(int chunk, int files_per_chunk, int &first_file, int &last_file, int &total_files)
{
    first_file = -1;
    last_file = -1;
    total_files = 0;

    if(chunk < 0){
        cerr << "chunk must be >= 0" << endl;
        return nullptr;
    }
    if(files_per_chunk < 1){
        cerr << "files_per_chunk must be >= 1" << endl;
        return nullptr;
    }

    if(!input_filelist_exists() && !make_input_filelist()){
        return nullptr;
    }

    vector<string> input_files;
    ifstream in(kInputFileList);
    if(!in){
        cerr << "Could not read input file list: " << kInputFileList << endl;
        return nullptr;
    }
    string path;
    while(getline(in, path)){
        if(path.empty()) continue;
        input_files.push_back(path);
    }

    total_files = input_files.size();
    if(input_files.empty()){
        cerr << "Input file list is empty: " << kInputFileList << endl;
        return nullptr;
    }

    first_file = chunk * files_per_chunk;
    if(first_file >= total_files){
        cerr << "chunk " << chunk << " starts at file index " << first_file
             << ", but only " << total_files << " input files exist" << endl;
        return nullptr;
    }
    last_file = min(first_file + files_per_chunk, total_files) - 1;

    TChain *chain = new TChain("towerntup");
    for(int i=first_file; i<=last_file; ++i){
        chain->Add(input_files[i].c_str());
    }

    cout << "Built input chain from file indices " << first_file << "-" << last_file
         << " (" << chain->GetNtrees() << " files out of " << total_files << ")" << endl;
    return chain;
}

static void setup_input_tree(TTree *t)
{
    t->SetBranchStatus("*", 0);

    const char *event_branches[] = {
        "RunNumber",
        "vz",
        "centbin",
        "mbd_nhits_south",
        "mbd_nhits_north",
        "mbd_charge_south",
        "mbd_charge_north",
        "mbd_mean_time",
        "ScaledTriggerBit",
    };
    for(const char *b : event_branches){
        t->SetBranchStatus(b, 1);
    }

    t->SetBranchAddress("RunNumber",        &RunNumber,        &b_RunNumber);
    t->SetBranchAddress("vz",                &vz,                &b_vz);
    t->SetBranchAddress("centbin",           &centbin,           &b_centbin);
    t->SetBranchAddress("mbd_nhits_south",   &mbd_nhits_south,   &b_mbd_nhits_south);
    t->SetBranchAddress("mbd_nhits_north",   &mbd_nhits_north,   &b_mbd_nhits_north);
    t->SetBranchAddress("mbd_charge_south",  &mbd_charge_south,  &b_mbd_charge_south);
    t->SetBranchAddress("mbd_charge_north",  &mbd_charge_north,  &b_mbd_charge_north);
    t->SetBranchAddress("mbd_mean_time",     &mbd_mean_time,     &b_mbd_mean_time);
    t->SetBranchAddress("ScaledTriggerBit",  ScaledTriggerBit,   &b_ScaledTriggerBit);

    for(int r=0; r<kNR; ++r){
        const char *s = kJetRSuffix[r];
        const char *jet_branches[] = {
            Form("nJetsSub_%s",s),
            Form("jet_sub_%s_e",s),
            Form("jet_sub_%s_pt",s),
            Form("jet_sub_%s_eta",s),
            Form("jet_sub_%s_phi",s),
            Form("jet_sub_%s_meantime",s),
            Form("jet_sub_%s_calib_pt",s),
            Form("jetfrac_sub_%s_emcal",s),
        };
        for(const char *b : jet_branches){
            t->SetBranchStatus(b, 1);
        }

        t->SetBranchAddress(Form("nJetsSub_%s",s),         &nJetsSub[r],         &b_nJetsSub[r]);
        t->SetBranchAddress(Form("jet_sub_%s_e",s),        jet_sub_e[r],         &b_jet_sub_e[r]);
        t->SetBranchAddress(Form("jet_sub_%s_pt",s),       jet_sub_pt[r],        &b_jet_sub_pt[r]);
        t->SetBranchAddress(Form("jet_sub_%s_eta",s),      jet_sub_eta[r],       &b_jet_sub_eta[r]);
        t->SetBranchAddress(Form("jet_sub_%s_phi",s),      jet_sub_phi[r],       &b_jet_sub_phi[r]);
        t->SetBranchAddress(Form("jet_sub_%s_meantime",s), jet_sub_meantime[r],  &b_jet_sub_meantime[r]);
        t->SetBranchAddress(Form("jet_sub_%s_calib_pt",s), jet_sub_calib_pt[r],  &b_jet_sub_calib_pt[r]);
        t->SetBranchAddress(Form("jetfrac_sub_%s_emcal",s),jetfrac_sub_emcal[r], &b_jetfrac_sub_emcal[r]);
    }
}

static bool skimjet_trigger_chunk(bool isMB, int chunk, int files_per_chunk)
{
    int first_file = -1;
    int last_file = -1;
    int total_files = 0;
    TChain *t = make_input_chain(chunk, files_per_chunk, first_file, last_file, total_files);
    if(!t){
        return false;
    }
    setup_input_tree(t);

    std::string trigger_str = isMB ? "MB" : "jet12";
    TFile *wf = new TFile(Form("outree_skimjet_data_for_trigger_%s_chunk%06d_files%06d-%06d.root",
                               trigger_str.c_str(), chunk, first_file, last_file),"recreate");
    TTree *wt = new TTree("tree","");

    Int_t     runnumber;
    Float_t   _vz;
    Int_t     _centbin;
    Float_t   _mbd_charge_sum;
    Float_t   _mbd_mean_time;
    Short_t   _mbd_nhits_north;
    Short_t   _mbd_nhits_south;

    Float_t leading_subjet_e[kNR];
    Float_t leading_subjet_pt[kNR];
    Float_t leading_subjet_eta[kNR];
    Float_t leading_subjet_phi[kNR];
    Float_t leading_subjet_time[kNR];
    Float_t leading_subjet_mbd_time[kNR];
    Float_t leading_subjet_pt_calib[kNR];

    static Short_t   nJetsSub_out[kNR];
    static Float16_t jet_sub_e_out       [kNR][kMaxBranch];
    static Float16_t jet_sub_pt_out      [kNR][kMaxBranch];
    static Float16_t jet_sub_eta_out     [kNR][kMaxBranch];
    static Float16_t jet_sub_phi_out     [kNR][kMaxBranch];
    static Float16_t jet_sub_time_out    [kNR][kMaxBranch];
    static Float16_t jet_sub_mbd_time_out[kNR][kMaxBranch];
    static Float16_t jet_sub_calib_pt_out[kNR][kMaxBranch];
    static Float16_t jet_sub_emcalfrac_out[kNR][kMaxBranch];

    wt->Branch("runnumber",      &runnumber,        "runnumber/I");
    wt->Branch("vz",              &_vz,              "vz/F");
    wt->Branch("centbin",         &_centbin,         "centbin/I");
    wt->Branch("mbd_charge_sum",  &_mbd_charge_sum,  "mbd_charge_sum/F");
    wt->Branch("mbd_mean_time",   &_mbd_mean_time,   "mbd_mean_time/F");
    wt->Branch("mbd_nhits_north", &_mbd_nhits_north, "mbd_nhits_north/S");
    wt->Branch("mbd_nhits_south", &_mbd_nhits_south, "mbd_nhits_south/S");

    wt->Branch("leading_subjet_e",         leading_subjet_e,         Form("leading_subjet_e[%d]/F", kNR));
    wt->Branch("leading_subjet_pt",        leading_subjet_pt,        Form("leading_subjet_pt[%d]/F", kNR));
    wt->Branch("leading_subjet_eta",       leading_subjet_eta,       Form("leading_subjet_eta[%d]/F", kNR));
    wt->Branch("leading_subjet_phi",       leading_subjet_phi,       Form("leading_subjet_phi[%d]/F", kNR));
    wt->Branch("leading_subjet_time",      leading_subjet_time,      Form("leading_subjet_time[%d]/F", kNR));
    wt->Branch("leading_subjet_mbd_time",  leading_subjet_mbd_time,  Form("leading_subjet_mbd_time[%d]/F", kNR));
    wt->Branch("leading_subjet_pt_calib",  leading_subjet_pt_calib,  Form("leading_subjet_pt_calib[%d]/F", kNR));

    for(int r=0; r<kNR; ++r){
        const char *s = kJetRSuffix[r];
        wt->Branch(Form("nJetsSub_%s",s),         &nJetsSub_out[r],        Form("nJetsSub_%s/S",s));
        wt->Branch(Form("jet_sub_%s_e",s),         jet_sub_e_out[r],        Form("jet_sub_%s_e[nJetsSub_%s]/f",s,s));
        wt->Branch(Form("jet_sub_%s_pt",s),        jet_sub_pt_out[r],       Form("jet_sub_%s_pt[nJetsSub_%s]/f",s,s));
        wt->Branch(Form("jet_sub_%s_eta",s),       jet_sub_eta_out[r],      Form("jet_sub_%s_eta[nJetsSub_%s]/f",s,s));
        wt->Branch(Form("jet_sub_%s_phi",s),       jet_sub_phi_out[r],      Form("jet_sub_%s_phi[nJetsSub_%s]/f",s,s));
        wt->Branch(Form("jet_sub_%s_time",s),      jet_sub_time_out[r],     Form("jet_sub_%s_time[nJetsSub_%s]/f",s,s));
        wt->Branch(Form("jet_sub_%s_mbd_time",s),  jet_sub_mbd_time_out[r], Form("jet_sub_%s_mbd_time[nJetsSub_%s]/f",s,s));
        wt->Branch(Form("jet_sub_%s_calib_pt",s),  jet_sub_calib_pt_out[r], Form("jet_sub_%s_calib_pt[nJetsSub_%s]/f",s,s));
        wt->Branch(Form("jet_sub_%s_emcalfrac",s), jet_sub_emcalfrac_out[r],Form("jet_sub_%s_emcalfrac[nJetsSub_%s]/f",s,s));
    }

    Long64_t nentries = t->GetEntries();
    cout << "Total entries: " << nentries << endl;
    Long64_t processed_events = 0;

    for(Long64_t i=0; i<nentries; ++i)
    {
        t->GetEntry(i);
        if(processed_events%50000 == 0) cout << "Chunk " << chunk << "... Processing entry: " << processed_events << " out of " << nentries << " (" << Form("%.3f",(double)processed_events/nentries*100) << "%)" << endl;
        processed_events++;

        if(isMB  && ScaledTriggerBit[12]==0) continue;
        if(!isMB && ScaledTriggerBit[22]==0) continue;

        runnumber         = RunNumber;
        _vz               = vz;
        _centbin          = centbin;
        _mbd_charge_sum   = mbd_charge_south + mbd_charge_north;
        const float mbd_mean_time_safe = std::isfinite(mbd_mean_time) ? mbd_mean_time : -999.;
        _mbd_mean_time    = mbd_mean_time_safe;
        _mbd_nhits_north  = mbd_nhits_north;
        _mbd_nhits_south  = mbd_nhits_south;

        int total_sub_out = 0;

        for(int r=0; r<kNR; ++r)
        {
            const float eta_cut_r = 1.1 - kJetR[r];

            float lead_max = -999.;
            int   lead_j = -1;

            nJetsSub_out[r] = 0;
            for(int j=0; j<nJetsSub[r]; ++j){
                if(jet_sub_e[r][j] < 0) continue;
                if(fabs(jet_sub_eta[r][j]) > eta_cut_r) continue;
                if(nJetsSub_out[r] >= kMaxBranch) break;
                if(jet_sub_e[r][j] < jet_energy_cut) continue;
                const int k = nJetsSub_out[r];
                jet_sub_e_out[r][k]        = jet_sub_e[r][j];
                jet_sub_pt_out[r][k]       = jet_sub_pt[r][j];
                jet_sub_eta_out[r][k]      = jet_sub_eta[r][j];
                jet_sub_phi_out[r][k]      = jet_sub_phi[r][j];
                jet_sub_time_out[r][k]     = jet_sub_meantime[r][j];
                jet_sub_mbd_time_out[r][k] = jet_sub_meantime[r][j] - mbd_mean_time_safe;
                jet_sub_calib_pt_out[r][k] = jet_sub_calib_pt[r][j];
                jet_sub_emcalfrac_out[r][k]= jetfrac_sub_emcal[r][j];

                if(jet_sub_e[r][j] > lead_max){
                    lead_max = jet_sub_e[r][j];
                    lead_j = j;
                }
                ++nJetsSub_out[r];
            }
            total_sub_out += nJetsSub_out[r];

            leading_subjet_e[r]        = (lead_j != -1) ? jet_sub_e[r][lead_j]        : -999.;
            leading_subjet_pt[r]       = (lead_j != -1) ? jet_sub_pt[r][lead_j]       : -999.;
            leading_subjet_eta[r]      = (lead_j != -1) ? jet_sub_eta[r][lead_j]      : -999.;
            leading_subjet_phi[r]      = (lead_j != -1) ? jet_sub_phi[r][lead_j]      : -999.;
            leading_subjet_time[r]     = (lead_j != -1) ? jet_sub_meantime[r][lead_j] : -999.;
            leading_subjet_mbd_time[r] = (lead_j != -1) ? jet_sub_meantime[r][lead_j] - mbd_mean_time_safe : -999.;
            leading_subjet_pt_calib[r] = (lead_j != -1) ? jet_sub_calib_pt[r][lead_j] : -999.;
        }

        if(total_sub_out == 0) continue;

        wt->Fill();
    }

    wt->Write();
    wf->Close();
    delete t;
    return true;
}

void skimjet_trigger(int chunk = 0, bool isMB = false, int files_per_chunk = 10)
{
    if(!skimjet_trigger_chunk(isMB, chunk, files_per_chunk)){
        cout << "skimjet_trigger failed for chunk " << chunk << endl;
    }
}
