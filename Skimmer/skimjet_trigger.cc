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

static const char *kInputFilePattern = "../TTrees/Data/Pro001_pcdb001_v001_VtxCut0_dst_calofitting*part*/*.root";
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

    const char *branches[] = {
        "RunNumber",
        "vz",
        "centbin",
        "mbd_nhits_south",
        "mbd_nhits_north",
        "mbd_charge_south",
        "mbd_charge_north",
        "mbd_mean_time",
        "ScaledTriggerBit",
        "nJets",
        "nJetsSub",
        "jet_sub_e",
        "jet_sub_pt",
        "jet_sub_eta",
        "jet_sub_phi",
        "jet_sub_meantime",
        "jetfrac_sub_emcal",
        "jet_sub_calib_pt"
    };

    for(const char *branch : branches){
        t->SetBranchStatus(branch, 1);
    }

    t->SetBranchAddress("RunNumber", &RunNumber, &b_RunNumber);
    t->SetBranchAddress("vz", &vz, &b_vz);
    t->SetBranchAddress("centbin", &centbin, &b_centbin);
    t->SetBranchAddress("mbd_nhits_south", &mbd_nhits_south, &b_mbd_nhits_south);
    t->SetBranchAddress("mbd_nhits_north", &mbd_nhits_north, &b_mbd_nhits_north);
    t->SetBranchAddress("mbd_charge_south", &mbd_charge_south, &b_mbd_charge_south);
    t->SetBranchAddress("mbd_charge_north", &mbd_charge_north, &b_mbd_charge_north);
    t->SetBranchAddress("mbd_mean_time", &mbd_mean_time, &b_mbd_mean_time);
    t->SetBranchAddress("ScaledTriggerBit", ScaledTriggerBit, &b_ScaledTriggerBit);
    t->SetBranchAddress("nJets", &nJets, &b_nJets);
    t->SetBranchAddress("nJetsSub", &nJetsSub, &b_nJetsSub);
    t->SetBranchAddress("jet_sub_e", jet_sub_e, &b_jet_sub_e);
    t->SetBranchAddress("jet_sub_pt", jet_sub_pt, &b_jet_sub_pt);
    t->SetBranchAddress("jet_sub_eta", jet_sub_eta, &b_jet_sub_eta);
    t->SetBranchAddress("jet_sub_phi", jet_sub_phi, &b_jet_sub_phi);
    t->SetBranchAddress("jet_sub_meantime", jet_sub_meantime, &b_jet_sub_meantime);
    t->SetBranchAddress("jetfrac_sub_emcal", jetfrac_sub_emcal, &b_jetfrac_sub_emcal);
    t->SetBranchAddress("jet_sub_calib_pt", jet_sub_calib_pt, &b_jet_sub_calib_pt);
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

    Float16_t _vz;
    Int_t     _centbin;
    Int_t     runnumber;
    Float16_t _mbd_charge_sum;
    Float16_t _mbd_mean_time;
    Short_t   _mbd_nhits_north;
    Short_t   _mbd_nhits_south;

    Float16_t leading_jet_e;
    Float16_t leading_jet_pt;
    Float16_t leading_jet_eta;
    Float16_t leading_jet_phi;
    Float16_t leading_jet_time;
    Float16_t leading_jet_mbd_time;

    Float16_t leading_subjet_e;
    Float16_t leading_subjet_pt;
    Float16_t leading_subjet_eta;
    Float16_t leading_subjet_phi;
    Float16_t leading_subjet_time;
    Float16_t leading_subjet_mbd_time;
    Float16_t subleading_jet_pt;
    Float16_t subleading_jet_eta;
    Float16_t subleading_jet_phi;
    Float16_t subleading_jet_time;
    Float16_t subleading_jet_mbd_time;

    Float16_t subleading_subjet_e;
    Float16_t subleading_subjet_pt;
    Float16_t subleading_subjet_eta;
    Float16_t subleading_subjet_phi;
    Float16_t subleading_subjet_time;
    Float16_t subleading_subjet_mbd_time;  

    Float16_t dijet_dphi;
    Float16_t dijet_xj;
    Float16_t dijet_dphi_sub;
    Float16_t dijet_xj_sub;

    Float16_t leading_jet_pt_calib;
    Float16_t leading_subjet_pt_calib;
    Float16_t subleading_jet_pt_calib;
    Float16_t subleading_subjet_pt_calib;

    Short_t nJetsOut;
    Float16_t jet_e_out[kMaxBranch];
    Float16_t jet_pt_out[kMaxBranch];
    Float16_t jet_eta_out[kMaxBranch];
    Float16_t jet_phi_out[kMaxBranch];
    Float16_t jet_time_out[kMaxBranch];
    Float16_t jet_mbd_time_out[kMaxBranch];
    Float16_t jet_calib_pt_out[kMaxBranch];

    Short_t nJetsSubOut;
    Float16_t jet_sub_pt_out[kMaxBranch];
    Float16_t jet_sub_e_out[kMaxBranch];
    Float16_t jet_sub_eta_out[kMaxBranch];
    Float16_t jet_sub_phi_out[kMaxBranch];
    Float16_t jet_sub_time_out[kMaxBranch];
    Float16_t jet_sub_mbd_time_out[kMaxBranch];
    Float16_t jet_sub_calib_pt_out[kMaxBranch];
    Float16_t jet_sub_calib_eta_out[kMaxBranch];
    Float16_t jet_sub_calib_phi_out[kMaxBranch];
    Float16_t jet_sub_emcalfrac[kMaxBranch];

    wt->Branch("runnumber", &runnumber, "runnumber/I");
    wt->Branch("vz", &_vz, "vz/f");
    wt->Branch("centbin", &_centbin, "centbin/I");
    wt->Branch("mbd_charge_sum", &_mbd_charge_sum, "mbd_charge_sum/f");
    wt->Branch("mbd_mean_time", &_mbd_mean_time, "mbd_mean_time/f");
    wt->Branch("mbd_nhits_north", &_mbd_nhits_north, "mbd_nhits_north/S");
    wt->Branch("mbd_nhits_south", &_mbd_nhits_south, "mbd_nhits_south/S");

    wt->Branch("leading_subjet_e", &leading_subjet_e, "leading_subjet_e/f");
    wt->Branch("leading_subjet_pt", &leading_subjet_pt, "leading_subjet_pt/f");
    wt->Branch("leading_subjet_eta", &leading_subjet_eta, "leading_subjet_eta/f");
    wt->Branch("leading_subjet_phi", &leading_subjet_phi, "leading_subjet_phi/f");
    wt->Branch("leading_subjet_time", &leading_subjet_time, "leading_subjet_time/f");
    wt->Branch("leading_subjet_mbd_time", &leading_subjet_mbd_time, "leading_subjet_mbd_time/f");
    wt->Branch("leading_subjet_pt_calib", &leading_subjet_pt_calib, "leading_subjet_pt_calib/f");

    wt->Branch("nJetsSub", &nJetsSubOut, "nJetsSub/S");
    wt->Branch("jet_sub_e", jet_sub_e_out, "jet_sub_e[nJetsSub]/f");
    wt->Branch("jet_sub_pt", jet_sub_pt_out, "jet_sub_pt[nJetsSub]/f");
    wt->Branch("jet_sub_eta", jet_sub_eta_out, "jet_sub_eta[nJetsSub]/f");
    wt->Branch("jet_sub_phi", jet_sub_phi_out, "jet_sub_phi[nJetsSub]/f");
    wt->Branch("jet_sub_time", jet_sub_time_out, "jet_sub_time[nJetsSub]/f");
    wt->Branch("jet_sub_mbd_time", jet_sub_mbd_time_out, "jet_sub_mbd_time[nJetsSub]/f");
    wt->Branch("jet_sub_calib_pt", jet_sub_calib_pt_out, "jet_sub_calib_pt[nJetsSub]/f");
    wt->Branch("jet_sub_calib_eta", jet_sub_calib_eta_out, "jet_sub_calib_eta[nJetsSub]/f");
    wt->Branch("jet_sub_calib_phi", jet_sub_calib_phi_out, "jet_sub_calib_phi[nJetsSub]/f");
    wt->Branch("jet_sub_emcalfrac", jet_sub_emcalfrac, "jet_sub_emcalfrac[nJetsSub]/f");

    Long64_t nentries = t->GetEntries();
    float jet_pt_cut = isMB ? jet_pt_cut_MBtrig : jet_pt_cut_jettrig;
    cout << "Total entries: " << nentries << endl;
    Long64_t processed_events = 0;

    for(Long64_t i=0; i<nentries; ++i)
    {
        t->GetEntry(i);
        if(processed_events%50000 == 0) cout << "Chunk " << chunk << "... Processing entry: " << processed_events << " out of " << nentries << " (" << Form("%.3f",(double)processed_events/nentries*100) << "%)" << endl;
        processed_events++;

        if(isMB && ScaledTriggerBit[12]==0) continue;
        if(!isMB && ScaledTriggerBit[22]==0) continue;

        if(nJetsSub <= 0) continue;
        runnumber = RunNumber;
        _vz = vz;
        _centbin = centbin;
        _mbd_charge_sum = mbd_charge_south + mbd_charge_north;
        const float mbd_mean_time_safe = std::isfinite(mbd_mean_time) ? mbd_mean_time : -999;
        _mbd_mean_time = mbd_mean_time_safe;
        _mbd_nhits_north = mbd_nhits_north;
        _mbd_nhits_south = mbd_nhits_south;

        //unsubtracted 

        //subtracted
        nJetsSubOut = 0;
        float max_jet_e = -999;
        int leading_jet_index = -1, subleading_jet_index = -1;
        for (int j = 0; j < nJetsSub; ++j) {
            if (jet_sub_e[j] < 0) continue;
            if (nJetsSubOut >= kMaxBranch) break;
            if (jet_sub_e[j] < jet_energy_cut) continue;
            //if(InBadJetRegion(jet_sub_phi[j], jet_sub_eta[j])) continue;
            jet_sub_e_out[nJetsSubOut] = jet_sub_e[j];
            jet_sub_pt_out[nJetsSubOut] = jet_sub_pt[j];
            jet_sub_eta_out[nJetsSubOut] = jet_sub_eta[j];
            jet_sub_phi_out[nJetsSubOut] = jet_sub_phi[j];
            jet_sub_time_out[nJetsSubOut] = jet_sub_meantime[j];
            jet_sub_mbd_time_out[nJetsSubOut] = jet_sub_meantime[j] - mbd_mean_time_safe;
            jet_sub_calib_pt_out[nJetsSubOut] = jet_sub_calib_pt[j];
            jet_sub_calib_eta_out[nJetsSubOut] = jet_sub_eta[j];
            jet_sub_calib_phi_out[nJetsSubOut] = jet_sub_phi[j];
            jet_sub_emcalfrac[nJetsSubOut] = jetfrac_sub_emcal[j];
            if(jet_sub_e_out[nJetsSubOut] > max_jet_e)
            {                
                max_jet_e = jet_sub_e_out[nJetsSubOut];
                leading_jet_index = j;
            }
            ++nJetsSubOut;
        }

        if(nJetsSubOut==0) continue;
        leading_subjet_e = (leading_jet_index != -1) ? jet_sub_e[leading_jet_index] : -999;
        leading_subjet_pt = (leading_jet_index != -1) ? jet_sub_pt[leading_jet_index] : -999;
        leading_subjet_eta = (leading_jet_index != -1) ? jet_sub_eta[leading_jet_index] : -999;
        leading_subjet_phi = (leading_jet_index != -1) ? jet_sub_phi[leading_jet_index] : -999;
        leading_subjet_time = (leading_jet_index != -1) ? jet_sub_meantime[leading_jet_index] : -999;
        leading_subjet_mbd_time = (leading_jet_index != -1) ? jet_sub_meantime[leading_jet_index] - mbd_mean_time_safe : -999;
        leading_subjet_pt_calib = (leading_jet_index != -1) ? jet_sub_calib_pt[leading_jet_index] : -999;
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
