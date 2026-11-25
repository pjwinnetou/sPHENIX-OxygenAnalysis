#include <iostream>
#include "../Headers/treesetting.h"
#include "../Headers/basicplotutils.h"
#include "../Headers/analysiscuts.h"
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
        cerr << "chunk " << chunk << " starts at file index " << first_file << ", but only " << total_files << " input files exist" << endl;
        return nullptr;
    }
    last_file = min(first_file + files_per_chunk, total_files) - 1;

    TChain *chain = new TChain("towerntup");
    for(int i=first_file; i<=last_file; ++i){
        chain->Add(input_files[i].c_str());
    }

    cout << "Built input chain from file indices " << first_file << "-" << last_file << " (" << chain->GetNtrees() << " files out of " << total_files << ")" << endl;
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
        "totalemcal_et",
        "totalihcal_et",
        "totalohcal_et",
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
    t->SetBranchAddress("totalemcal_et",     &totalemcal_et,     &b_totalemcal_et);
    t->SetBranchAddress("totalihcal_et",     &totalihcal_et,     &b_totalihcal_et);
    t->SetBranchAddress("totalohcal_et",     &totalohcal_et,     &b_totalohcal_et);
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
            Form("jetfrac_sub_%s_ihcal",s),
            Form("jetfrac_sub_%s_ohcal",s),
            Form("jet_sub_%s_UE_emcal",s),
            Form("jet_sub_%s_UE_ihcal",s),
            Form("jet_sub_%s_UE_ohcal",s),
        };
        for(const char *b : jet_branches){
            t->SetBranchStatus(b, 1);
        }

        t->SetBranchAddress(Form("nJetsSub_%s",s),         &nJetsSub[r],          &b_nJetsSub[r]);
        t->SetBranchAddress(Form("jet_sub_%s_e",s),        jet_sub_e[r],          &b_jet_sub_e[r]);
        t->SetBranchAddress(Form("jet_sub_%s_pt",s),       jet_sub_pt[r],         &b_jet_sub_pt[r]);
        t->SetBranchAddress(Form("jet_sub_%s_eta",s),      jet_sub_eta[r],        &b_jet_sub_eta[r]);
        t->SetBranchAddress(Form("jet_sub_%s_phi",s),      jet_sub_phi[r],        &b_jet_sub_phi[r]);
        t->SetBranchAddress(Form("jet_sub_%s_meantime",s), jet_sub_meantime[r],   &b_jet_sub_meantime[r]);
        t->SetBranchAddress(Form("jet_sub_%s_calib_pt",s), jet_sub_calib_pt[r],   &b_jet_sub_calib_pt[r]);
        t->SetBranchAddress(Form("jetfrac_sub_%s_emcal",s),jetfrac_sub_emcal[r],  &b_jetfrac_sub_emcal[r]);
        t->SetBranchAddress(Form("jetfrac_sub_%s_ihcal",s),jetfrac_sub_ihcal[r],  &b_jetfrac_sub_ihcal[r]);
        t->SetBranchAddress(Form("jetfrac_sub_%s_ohcal",s),jetfrac_sub_ohcal[r],  &b_jetfrac_sub_ohcal[r]);
        t->SetBranchAddress(Form("jet_sub_%s_UE_emcal",s), jet_sub_UE_emcal[r],   &b_jet_sub_UE_emcal[r]);
        t->SetBranchAddress(Form("jet_sub_%s_UE_ihcal",s), jet_sub_UE_ihcal[r],   &b_jet_sub_UE_ihcal[r]);
        t->SetBranchAddress(Form("jet_sub_%s_UE_ohcal",s), jet_sub_UE_ohcal[r],   &b_jet_sub_UE_ohcal[r]);
    }
}

static bool skimjet_chunk(bool isMB, int chunk, int files_per_chunk)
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
    TFile *wf = new TFile(Form("outree_skimjet_data_trigger_%s_dijetadjusted_chunk%06d_files%06d-%06d.root",
                               trigger_str.c_str(), chunk, first_file, last_file),"recreate");
    TTree *wt = new TTree("tree","");

    Int_t     runnumber;
    Float_t   _vz;
    Int_t     _centbin;
    Float_t   _mbd_charge_sum;
    Float_t   _mbd_mean_time;
    Short_t   _mbd_nhits_north;
    Short_t   _mbd_nhits_south;
    Float_t   totalemcal_et_out;
    Float_t   totalcalo_et_out;

    Float_t leading_subjet_e[kNR];
    Float_t leading_subjet_pt[kNR];
    Float_t leading_subjet_eta[kNR];
    Float_t leading_subjet_phi[kNR];
    Float_t leading_subjet_time[kNR];
    Float_t leading_subjet_mbd_time[kNR];
    Float_t leading_subjet_pt_calib[kNR];

    Float_t subleading_subjet_pt[kNR];
    Float_t subleading_subjet_eta[kNR];
    Float_t subleading_subjet_phi[kNR];
    Float_t subleading_subjet_time[kNR];
    Float_t subleading_subjet_mbd_time[kNR];
    Float_t subleading_subjet_pt_calib[kNR];

    Float_t dijet_dphi_sub[kNR];
    Float_t dijet_xj_sub[kNR];
    Bool_t  isdijet_out[kNR];

    static Short_t   nJetsSub_out[kNR];
    static Float16_t jet_sub_e_out       [kNR][kMaxBranch];
    static Float16_t jet_sub_pt_out      [kNR][kMaxBranch];
    static Float16_t jet_sub_eta_out     [kNR][kMaxBranch];
    static Float16_t jet_sub_phi_out     [kNR][kMaxBranch];
    static Float16_t jet_sub_time_out    [kNR][kMaxBranch];
    static Float16_t jet_sub_mbd_time_out[kNR][kMaxBranch];
    static Float16_t jet_sub_calib_pt_out[kNR][kMaxBranch];
    static Float16_t jet_sub_emcalfrac_out[kNR][kMaxBranch];
    static Float16_t jet_sub_ihcalfrac_out[kNR][kMaxBranch];
    static Float16_t jet_sub_ohcalfrac_out[kNR][kMaxBranch];
    static Float16_t jet_sub_UE_emcal_out [kNR][kMaxBranch];
    static Float16_t jet_sub_UE_ihcal_out [kNR][kMaxBranch];
    static Float16_t jet_sub_UE_ohcal_out [kNR][kMaxBranch];

    wt->Branch("runnumber",       &runnumber,        "runnumber/I");
    wt->Branch("vz",               &_vz,              "vz/F");
    wt->Branch("centbin",          &_centbin,         "centbin/I");
    wt->Branch("mbd_charge_sum",   &_mbd_charge_sum,  "mbd_charge_sum/F");
    wt->Branch("mbd_mean_time",    &_mbd_mean_time,   "mbd_mean_time/F");
    wt->Branch("mbd_nhits_north",  &_mbd_nhits_north, "mbd_nhits_north/S");
    wt->Branch("mbd_nhits_south",  &_mbd_nhits_south, "mbd_nhits_south/S");
    wt->Branch("totalemcal_et",    &totalemcal_et_out,"totalemcal_et/F");
    wt->Branch("totalcalo_et",     &totalcalo_et_out, "totalcalo_et/F");

    wt->Branch("leading_subjet_e",         leading_subjet_e,         Form("leading_subjet_e[%d]/F", kNR));
    wt->Branch("leading_subjet_pt",        leading_subjet_pt,        Form("leading_subjet_pt[%d]/F", kNR));
    wt->Branch("leading_subjet_eta",       leading_subjet_eta,       Form("leading_subjet_eta[%d]/F", kNR));
    wt->Branch("leading_subjet_phi",       leading_subjet_phi,       Form("leading_subjet_phi[%d]/F", kNR));
    wt->Branch("leading_subjet_time",      leading_subjet_time,      Form("leading_subjet_time[%d]/F", kNR));
    wt->Branch("leading_subjet_mbd_time",  leading_subjet_mbd_time,  Form("leading_subjet_mbd_time[%d]/F", kNR));
    wt->Branch("leading_subjet_pt_calib",  leading_subjet_pt_calib,  Form("leading_subjet_pt_calib[%d]/F", kNR));

    wt->Branch("subleading_subjet_pt",       subleading_subjet_pt,       Form("subleading_subjet_pt[%d]/F", kNR));
    wt->Branch("subleading_subjet_eta",      subleading_subjet_eta,      Form("subleading_subjet_eta[%d]/F", kNR));
    wt->Branch("subleading_subjet_phi",      subleading_subjet_phi,      Form("subleading_subjet_phi[%d]/F", kNR));
    wt->Branch("subleading_subjet_time",     subleading_subjet_time,     Form("subleading_subjet_time[%d]/F", kNR));
    wt->Branch("subleading_subjet_mbd_time", subleading_subjet_mbd_time, Form("subleading_subjet_mbd_time[%d]/F", kNR));
    wt->Branch("subleading_subjet_pt_calib", subleading_subjet_pt_calib, Form("subleading_subjet_pt_calib[%d]/F", kNR));

    for(int r=0; r<kNR; ++r){
        const char *s = kJetRSuffix[r];
        wt->Branch(Form("nJetsSub_%s",s),         &nJetsSub_out[r],       Form("nJetsSub_%s/S",s));
        wt->Branch(Form("jet_sub_%s_e",s),         jet_sub_e_out[r],       Form("jet_sub_%s_e[nJetsSub_%s]/f",s,s));
        wt->Branch(Form("jet_sub_%s_pt",s),        jet_sub_pt_out[r],      Form("jet_sub_%s_pt[nJetsSub_%s]/f",s,s));
        wt->Branch(Form("jet_sub_%s_eta",s),       jet_sub_eta_out[r],     Form("jet_sub_%s_eta[nJetsSub_%s]/f",s,s));
        wt->Branch(Form("jet_sub_%s_phi",s),       jet_sub_phi_out[r],     Form("jet_sub_%s_phi[nJetsSub_%s]/f",s,s));
        wt->Branch(Form("jet_sub_%s_time",s),      jet_sub_time_out[r],    Form("jet_sub_%s_time[nJetsSub_%s]/f",s,s));
        wt->Branch(Form("jet_sub_%s_mbd_time",s),  jet_sub_mbd_time_out[r],Form("jet_sub_%s_mbd_time[nJetsSub_%s]/f",s,s));
        wt->Branch(Form("jet_sub_%s_calib_pt",s),  jet_sub_calib_pt_out[r],Form("jet_sub_%s_calib_pt[nJetsSub_%s]/f",s,s));
        wt->Branch(Form("jet_sub_%s_emcalfrac",s), jet_sub_emcalfrac_out[r],Form("jet_sub_%s_emcalfrac[nJetsSub_%s]/f",s,s));
        wt->Branch(Form("jet_sub_%s_ihcalfrac",s), jet_sub_ihcalfrac_out[r],Form("jet_sub_%s_ihcalfrac[nJetsSub_%s]/f",s,s));
        wt->Branch(Form("jet_sub_%s_ohcalfrac",s), jet_sub_ohcalfrac_out[r],Form("jet_sub_%s_ohcalfrac[nJetsSub_%s]/f",s,s));
        wt->Branch(Form("jet_sub_%s_UE_emcal",s),  jet_sub_UE_emcal_out[r],Form("jet_sub_%s_UE_emcal[nJetsSub_%s]/f",s,s));
        wt->Branch(Form("jet_sub_%s_UE_ihcal",s),  jet_sub_UE_ihcal_out[r],Form("jet_sub_%s_UE_ihcal[nJetsSub_%s]/f",s,s));
        wt->Branch(Form("jet_sub_%s_UE_ohcal",s),  jet_sub_UE_ohcal_out[r],Form("jet_sub_%s_UE_ohcal[nJetsSub_%s]/f",s,s));
    }

    wt->Branch("dijet_dphi_sub",  dijet_dphi_sub,  Form("dijet_dphi_sub[%d]/F", kNR));
    wt->Branch("dijet_xj_sub",    dijet_xj_sub,    Form("dijet_xj_sub[%d]/F", kNR));
    wt->Branch("isdijet",         isdijet_out,     Form("isdijet[%d]/O", kNR));

    Long64_t nentries = t->GetEntries();
    const float jet_pt_cut = isMB ? jet_pt_cut_MBtrig : jet_pt_cut_jettrig;
    cout << "Total entries: " << nentries << endl;
    Long64_t processed_events = 0;

    for(Long64_t i=0; i<nentries; ++i)
    {
        t->GetEntry(i);
        if(processed_events%50000 == 0) cout << "Chunk " << chunk << "... Processing entry: " << processed_events << " out of " << nentries << " (" << Form("%.3f",(double)processed_events/nentries*100) << "%)" << endl;
        processed_events++;

        if(isMB  && ScaledTriggerBit[12]==0) continue;
        if(!isMB && ScaledTriggerBit[18]==0) continue;


        runnumber        = RunNumber;
        _vz              = vz;
        _centbin         = centbin;
        _mbd_charge_sum  = mbd_charge_south + mbd_charge_north;
        const float mbd_mean_time_safe = std::isfinite(mbd_mean_time) ? mbd_mean_time : -999.;
        _mbd_mean_time   = mbd_mean_time_safe;
        _mbd_nhits_north = mbd_nhits_north;
        _mbd_nhits_south = mbd_nhits_south;
        totalemcal_et_out = totalemcal_et;
        totalcalo_et_out  = totalemcal_et + totalihcal_et + totalohcal_et;

        int total_sub_out = 0;

        for(int r=0; r<kNR; ++r)
        {
            const float eta_cut_r = 1.1 - kJetR[r];
            {
                int lead_idx = -1, sub_idx = -1;
                float e_lead = -1, e_sub = -1;
                for(int j=0; j<nJetsSub[r]; ++j){
                    const float ej = jet_sub_e[r][j];
                    if(ej <= 0) continue;
                    if(ej > e_lead){
                        e_sub = e_lead; sub_idx = lead_idx;
                        e_lead = ej;    lead_idx = j;
                    } else if(ej > e_sub){
                        e_sub = ej;     sub_idx = j;
                    }
                }
                bool dj = false;
                if(lead_idx >= 0 && sub_idx >= 0 && e_lead > 0){
                    float dphi = std::abs(jet_sub_phi[r][lead_idx] - jet_sub_phi[r][sub_idx]);
                    if(dphi > M_PI) dphi = 2.*M_PI - dphi;
                    const float xj = e_sub / e_lead;
                    if(dphi > 3.*M_PI/4. && xj > 0.2) dj = true;
                }
                isdijet_out[r] = dj;
            }

            float lead_max = -999, sublead_max = -999;
            int   lead_j = -1,       sublead_j = -1;

            nJetsSub_out[r] = 0;
            for(int j=0; j<nJetsSub[r]; ++j){
                if(jet_sub_e[r][j] < 0) continue;
                if(fabs(jet_sub_eta[r][j]) > eta_cut_r) continue;
                if(nJetsSub_out[r] >= kMaxBranch) break;
                if(jet_sub_calib_pt[r][j] < 5.0) continue;
                const int k = nJetsSub_out[r];
                jet_sub_e_out[r][k]         = jet_sub_e[r][j];
                jet_sub_pt_out[r][k]        = jet_sub_pt[r][j];
                jet_sub_eta_out[r][k]       = jet_sub_eta[r][j];
                jet_sub_phi_out[r][k]       = jet_sub_phi[r][j];
                jet_sub_time_out[r][k]      = jet_sub_meantime[r][j];
                jet_sub_mbd_time_out[r][k]  = jet_sub_meantime[r][j] - mbd_mean_time_safe;
                jet_sub_calib_pt_out[r][k]  = jet_sub_calib_pt[r][j];
                jet_sub_emcalfrac_out[r][k] = jetfrac_sub_emcal[r][j];
                jet_sub_ihcalfrac_out[r][k] = jetfrac_sub_ihcal[r][j];
                jet_sub_ohcalfrac_out[r][k] = jetfrac_sub_ohcal[r][j];
                jet_sub_UE_emcal_out[r][k]  = jet_sub_UE_emcal[r][j];
                jet_sub_UE_ihcal_out[r][k]  = jet_sub_UE_ihcal[r][j];
                jet_sub_UE_ohcal_out[r][k]  = jet_sub_UE_ohcal[r][j];

                const float ptj = jet_sub_pt[r][j];
                if(ptj > lead_max){
                    sublead_max = lead_max; sublead_j = lead_j;
                    lead_max = ptj;         lead_j = j;
                } else if(ptj > sublead_max){
                    sublead_max = ptj;      sublead_j = j;
                }
                ++nJetsSub_out[r];
            }
            total_sub_out += nJetsSub_out[r];

            leading_subjet_e[r]        = (lead_j != -1) ? jet_sub_e[r][lead_j]        : -999;
            leading_subjet_pt[r]       = (lead_j != -1) ? jet_sub_pt[r][lead_j]       : -999;
            leading_subjet_eta[r]      = (lead_j != -1) ? jet_sub_eta[r][lead_j]      : -999;
            leading_subjet_phi[r]      = (lead_j != -1) ? jet_sub_phi[r][lead_j]      : -999;
            leading_subjet_time[r]     = (lead_j != -1) ? jet_sub_meantime[r][lead_j] : -999;
            leading_subjet_mbd_time[r] = (lead_j != -1) ? jet_sub_meantime[r][lead_j] - mbd_mean_time_safe : -999;
            leading_subjet_pt_calib[r] = (lead_j != -1) ? jet_sub_calib_pt[r][lead_j] : -999;

            subleading_subjet_pt[r]       = (sublead_j != -1) ? jet_sub_pt[r][sublead_j]       : -999;
            subleading_subjet_eta[r]      = (sublead_j != -1) ? jet_sub_eta[r][sublead_j]      : -999;
            subleading_subjet_phi[r]      = (sublead_j != -1) ? jet_sub_phi[r][sublead_j]      : -999;
            subleading_subjet_time[r]     = (sublead_j != -1) ? jet_sub_meantime[r][sublead_j] : -999;
            subleading_subjet_mbd_time[r] = (sublead_j != -1) ? jet_sub_meantime[r][sublead_j] - mbd_mean_time_safe : -999;
            subleading_subjet_pt_calib[r] = (sublead_j != -1) ? jet_sub_calib_pt[r][sublead_j] : -999;

            float dphi_sub = -999.;
            if(lead_j != -1 && sublead_j != -1){
                dphi_sub = jet_sub_phi[r][lead_j] - jet_sub_phi[r][sublead_j];
                if(dphi_sub >  M_PI) dphi_sub = 2.*M_PI - dphi_sub;
                else if(dphi_sub < -M_PI) dphi_sub = dphi_sub + 2.*M_PI;
            }
            dijet_dphi_sub[r] = dphi_sub;
            dijet_xj_sub[r]   = (sublead_j != -1 && lead_max > 0) ? sublead_max / lead_max : -999;
        }

        if(total_sub_out == 0) continue;

        wt->Fill();
    }

    wt->Write();
    wf->Close();
    delete t;
    return true;
}

void skimjet(int chunk = 0, bool isMB = false, int files_per_chunk = 10)
{
    if(!skimjet_chunk(isMB, chunk, files_per_chunk)){
        cout << "skimjet failed for chunk " << chunk << endl;
    }
}
