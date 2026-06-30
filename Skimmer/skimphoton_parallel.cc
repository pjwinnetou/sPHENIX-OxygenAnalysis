#include <iostream>
#include "../Headers/treesetting.h"
#include <vector>
#include <cmath>

#include "TFile.h"
#include "TTree.h"
#include "TMath.h"
#include "TVector2.h"
#include "TSystem.h"


#include <unistd.h>
#include <sys/wait.h>


using namespace std;

static void skimphoton_thread(bool isMB, Long64_t start, Long64_t end, int thread)
{

    TFile *f = TFile::Open("../TTrees/Out_Ana536_VtxCut150_merged.root");
    TTree *t = (TTree*)f->Get("towerntup");
    treesetting(t, true);

    std::string trigger_str = isMB ? "MB" : "photon5";
    TFile *wf = new TFile(Form("outree_skimphoton_data_trigger_%s_thread%d.root", trigger_str.c_str(), thread),"recreate");
    TTree *wt = new TTree("tree","");

    Float16_t leading_cluster_eta;
    Float16_t leading_cluster_phi;
    Float16_t leading_cluster_pt;
    Float16_t leading_cluster_time;
    Float16_t leading_cluster_iso03_emcal;
    Float16_t leading_cluster_iso03_hcal;
    Float16_t leading_cluster_iso04_emcal;
    Float16_t leading_cluster_iso04_hcal;
    Float16_t leading_cluster_bdt;
    Float16_t _vz;
    Int_t     _centbin;
    Float16_t _mbd_charge_sum;
    Float16_t _mbd_mean_time;
    Float16_t leading_cluster_mbd_time;
    Float16_t leading_cluster_jet_pt;
    Float16_t leading_cluster_jet_eta;
    Float16_t leading_cluster_jet_phi;
    Float16_t leading_cluster_jet_time;
    Float16_t leading_cluster_jet_mbd_time;
    Float16_t leading_cluster_jet_dphi;
    Float16_t leading_cluster_jet_xjg;
    Float16_t leading_cluster_jet_xjg_calib;

    Float16_t leading_cluster_sub_jet_pt;
    Float16_t leading_cluster_sub_jet_eta;
    Float16_t leading_cluster_sub_jet_phi;
    Float16_t leading_cluster_sub_jet_time;
    Float16_t leading_cluster_sub_jet_mbd_time;
    Float16_t leading_cluster_sub_jet_dphi;
    Float16_t leading_cluster_sub_jet_xjg;
    Float16_t leading_cluster_sub_jet_xjg_calib;

    Bool_t    bool_isother_jet;
    Bool_t    bool_isrecoil_jet;
    Bool_t    bool_isother_sub_jet;
    Bool_t    bool_isrecoil_sub_jet;
    Int_t   runnumber;
    
    wt->Branch("runnumber", &runnumber, "runnumber/I");
    wt->Branch("leading_cluster_eta", &leading_cluster_eta, "leading_cluster_eta/f");
    wt->Branch("leading_cluster_phi", &leading_cluster_phi, "leading_cluster_phi/f");
    wt->Branch("leading_cluster_pt", &leading_cluster_pt, "leading_cluster_pt/f");
    wt->Branch("leading_cluster_time", &leading_cluster_time, "leading_cluster_time/f");
    wt->Branch("leading_cluster_iso03_emcal", &leading_cluster_iso03_emcal, "leading_cluster_iso03_emcal/f");
    wt->Branch("leading_cluster_iso03_hcal", &leading_cluster_iso03_hcal, "leading_cluster_iso03_hcal/f");
    wt->Branch("leading_cluster_iso04_emcal", &leading_cluster_iso04_emcal, "leading_cluster_iso04_emcal/f");
    wt->Branch("leading_cluster_iso04_hcal", &leading_cluster_iso04_hcal, "leading_cluster_iso04_hcal/f");
    wt->Branch("leading_cluster_bdt", &leading_cluster_bdt, "leading_cluster_bdt/f");
    wt->Branch("vz", &_vz, "vz/f");
    wt->Branch("centbin", &_centbin, "centbin/I");
    wt->Branch("mbd_charge_sum", &_mbd_charge_sum, "mbd_charge_sum/f");
    wt->Branch("mbd_mean_time", &_mbd_mean_time, "mbd_mean_time/f");

    wt->Branch("leading_cluster_mbd_time", &leading_cluster_mbd_time, "leading_cluster_mbd_time/f");
    wt->Branch("leading_cluster_jet_pt", &leading_cluster_jet_pt, "leading_cluster_jet_pt/f");
    wt->Branch("leading_cluster_jet_eta", &leading_cluster_jet_eta, "leading_cluster_jet_eta/f");
    wt->Branch("leading_cluster_jet_phi", & leading_cluster_jet_phi, "leading_cluster_jet_phi/f");
    wt->Branch("leading_cluster_jet_time", &leading_cluster_jet_time, "leading_cluster_jet_time/f");
    wt->Branch("leading_cluster_jet_mbd_time", &leading_cluster_jet_mbd_time, "leading_cluster_jet_mbd_time/f");
    wt->Branch("leading_cluster_jet_dphi", &leading_cluster_jet_dphi, "leading_cluster_jet_dphi/f");
    wt->Branch("leading_cluster_jet_xjg", &leading_cluster_jet_xjg, "leading_cluster_jet_xjg/f");
    wt->Branch("leading_cluster_jet_xjg_calib", &leading_cluster_jet_xjg_calib, "leading_cluster_jet_xjg_calib/f");
    wt->Branch("bool_isother_jet", &bool_isother_jet, "bool_isother_jet/O");
    wt->Branch("bool_isrecoil_jet", &bool_isrecoil_jet, "bool_isrecoil_jet/O");

    wt->Branch("leading_cluster_sub_jet_pt", &leading_cluster_sub_jet_pt, "leading_cluster_sub_jet_pt/f");
    wt->Branch("leading_cluster_sub_jet_eta", &leading_cluster_sub_jet_eta, "leading_cluster_sub_jet_eta/f");
    wt->Branch("leading_cluster_sub_jet_phi", &leading_cluster_sub_jet_phi, "leading_cluster_sub_jet_phi/f");
    wt->Branch("leading_cluster_sub_jet_time", &leading_cluster_sub_jet_time, "leading_cluster_sub_jet_time/f");
    wt->Branch("leading_cluster_sub_jet_mbd_time", &leading_cluster_sub_jet_mbd_time, "leading_cluster_sub_jet_mbd_time/f");
    wt->Branch("leading_cluster_sub_jet_dphi", &leading_cluster_sub_jet_dphi, "leading_cluster_sub_jet_dphi/f");
    wt->Branch("leading_cluster_sub_jet_xjg", &leading_cluster_sub_jet_xjg, "leading_cluster_sub_jet_xjg/f");
    wt->Branch("leading_cluster_sub_jet_xjg_calib", &leading_cluster_sub_jet_xjg_calib, "leading_cluster_sub_jet_xjg_calib/f");
    wt->Branch("bool_isother_sub_jet", &bool_isother_sub_jet, "bool_isother_sub_jet/O");
    wt->Branch("bool_isrecoil_sub_jet", &bool_isrecoil_sub_jet, "bool_isrecoil_sub_jet/O");

    Long64_t nentries = t->GetEntries();
    float cluster_pt_cut = 8.0;
    float jet_pt_cut =3.0;
    float dR_cut = 0.4;
    cout << "Total entries: " << nentries << endl;

    if(end < 0 || end > nentries) end = nentries;
    if(start < 0) start = 0;
    if(start >= end){
        wf->Write();
        wf->Close();
        f->Close();
        return;
    }

    float jet_phi_lowcut1 = -2.7;
    float jet_phi_highcut1 = -2.4;
    float jet_phi_lowcut2 = -1.85;
    float jet_phi_highcut2 = -1.7;
    float jet_phi_lowcut3 = 1.3;
    float jet_phi_highcut3 = 1.46;

    float jet_eta_cut1 = 0.42;
    float jet_eta_cut2 = 0.43;
    float jet_eta_cut3 = -0.43;

    auto InBadJetRegion = [&](float phi, float eta) -> bool
    {
        if(phi > jet_phi_lowcut1 && phi < jet_phi_highcut1 && eta > jet_eta_cut1) return true;
        if(phi > jet_phi_lowcut2 && phi < jet_phi_highcut2 && eta > jet_eta_cut2) return true;
        if(phi > jet_phi_lowcut3 && phi < jet_phi_highcut3 && eta < jet_eta_cut3) return true;
        return false;
    };

    const int totalevents = end-start;
    Long64_t processed_events = 0;

    for(Long64_t i=start; i<end; ++i)
    {
        t->GetEntry(i);
        if(processed_events%50000 == 0) cout << "Thread id " << thread << "... Processing entry: " << processed_events << " out of " << totalevents << " (" << Form("%.3f",(double)processed_events/totalevents*100) << "%)" << endl;
        processed_events++;

        if(isMB && ScaledTriggerBit[12]==0) continue;
        if(!isMB && ScaledTriggerBit[27]==0) continue;

        if(nClustersMother <= 0) continue;
        float max_cluster_pt = -999;
        int leading_cluster_index = -1;
        for(int j=0; j<nClustersMother; j++){
            double clusterpt = cluster_mother_e[j]/cosh(cluster_mother_eta[j]);
            if(clusterpt > max_cluster_pt)
            {                
                max_cluster_pt = clusterpt;
                leading_cluster_index = j;
            }
        }

        if(leading_cluster_index == -1) continue;
        if(max_cluster_pt < cluster_pt_cut) continue;
        _vz = vz;
        _centbin = centbin;
        _mbd_charge_sum = mbd_charge_south + mbd_charge_north;
        _mbd_mean_time = mbd_mean_time;
        runnumber = RunNumber;
        leading_cluster_eta = cluster_mother_eta[leading_cluster_index];
        leading_cluster_phi = cluster_mother_phi[leading_cluster_index];
        leading_cluster_pt = cluster_mother_e[leading_cluster_index]/cosh(cluster_mother_eta[leading_cluster_index]);
        leading_cluster_time = cluster_mother_meantime[leading_cluster_index];
        leading_cluster_iso03_emcal = cluster_mother_iso03_emcal[leading_cluster_index];
        leading_cluster_iso03_hcal = cluster_mother_iso03_ihcal[leading_cluster_index] + cluster_mother_iso03_ohcal[leading_cluster_index];
        leading_cluster_iso04_emcal = cluster_mother_iso04_emcal[leading_cluster_index];
        leading_cluster_iso04_hcal = cluster_mother_iso04_ihcal[leading_cluster_index] + cluster_mother_iso04_ohcal[leading_cluster_index];
        leading_cluster_bdt = cluster_mother_bdt[leading_cluster_index];
        leading_cluster_mbd_time = cluster_mother_meantime[leading_cluster_index] - mbd_mean_time;

        float max_jet_pt = -999, max_jet_dphi = -999, max_jet_xjg = -999, max_jet_xjg_calib=-999;
        int matched_jet_index = -1;
        int countjet = 0;
        std::vector<int> acc_jet_index;
        for(int j=0; j<nJets; j++){
            if(InBadJetRegion(jet_phi[j], jet_eta[j])) continue;
            if(jet_meantime[j] > 8 || jet_meantime[j] < -15) continue;
            float dphi = fabs(cluster_mother_phi[leading_cluster_index] - jet_phi[j]);
            if(dphi > M_PI) dphi = 2*TMath::Pi() - dphi;
            if(dphi < -M_PI) dphi = dphi + 2*TMath::Pi();
            float deta = fabs(cluster_mother_eta[leading_cluster_index] - jet_eta[j]);
            float dr = sqrt(dphi*dphi + deta*deta);
            if(dr < dR_cut) continue;
            if(jet_pt[j] < jet_pt_cut) continue;
            countjet++;
            acc_jet_index.push_back(j);
            if(jet_pt[j] > max_jet_pt)
            {
                max_jet_pt = jet_pt[j];
                matched_jet_index = j;
                max_jet_dphi = dphi;
                max_jet_xjg = jet_pt[j] / leading_cluster_pt;
                max_jet_xjg_calib = jet_calib_pt[j]/leading_cluster_pt;
            }
        }

        bool_isrecoil_jet = (matched_jet_index != -1);
        bool_isother_jet = (matched_jet_index != -1) && (countjet>1);
        leading_cluster_jet_pt = (matched_jet_index != -1) ? jet_pt[matched_jet_index] : -999;
        leading_cluster_jet_eta = (matched_jet_index != -1) ? jet_eta[matched_jet_index] : -999;
        leading_cluster_jet_phi = (matched_jet_index != -1) ? jet_phi[matched_jet_index] : -999;
        leading_cluster_jet_time = (matched_jet_index != -1) ? jet_meantime[matched_jet_index] : -999;
        leading_cluster_jet_mbd_time = (matched_jet_index != -1) ? jet_meantime[matched_jet_index] - mbd_mean_time : -999;
        leading_cluster_jet_dphi = (matched_jet_index != -1) ? max_jet_dphi: -999;
        leading_cluster_jet_xjg = (matched_jet_index != -1) ? max_jet_xjg : -999;
        leading_cluster_jet_xjg_calib = (matched_jet_index != -1) ? max_jet_xjg_calib : -999;

        matched_jet_index = -1;
        max_jet_pt = -999;
        max_jet_dphi = -999; max_jet_xjg = -999, max_jet_xjg_calib=-999;
        countjet=0;
        for(int j=0; j<nJetsSub; j++){
            if(InBadJetRegion(jet_sub_phi[j], jet_sub_eta[j])) continue;
            if(jet_sub_meantime[j] > 8 || jet_sub_meantime[j] < -15) continue;
            float dphi = fabs(cluster_mother_phi[leading_cluster_index] - jet_sub_phi[j]);
            if(dphi > M_PI) dphi = 2*TMath::Pi() - dphi;
            if(dphi < -M_PI) dphi = dphi + 2*TMath::Pi();
            float deta = fabs(cluster_mother_eta[leading_cluster_index] - jet_sub_eta[j]);
            float dr = sqrt(dphi*dphi + deta*deta);
            if(dr < dR_cut) continue;
            if(jet_sub_pt[j] < jet_pt_cut) continue;
            if(jet_sub_pt[j] > max_jet_pt)
            {
                max_jet_pt = jet_sub_pt[j];
                matched_jet_index = j;
                max_jet_dphi = dphi;
                max_jet_xjg = jet_sub_pt[j] / leading_cluster_pt;
                max_jet_xjg_calib = jet_sub_calib_pt[j] / leading_cluster_pt;
            }
        }

        bool_isrecoil_sub_jet = (matched_jet_index != -1);
        bool_isother_sub_jet = (matched_jet_index != -1) && (countjet>1);
        leading_cluster_sub_jet_pt = (matched_jet_index != -1) ? jet_sub_pt[matched_jet_index] : -999;
        leading_cluster_sub_jet_eta = (matched_jet_index != -1) ? jet_sub_eta[matched_jet_index] : -999;
        leading_cluster_sub_jet_phi = (matched_jet_index != -1) ? jet_sub_phi[matched_jet_index] : -999;
        leading_cluster_sub_jet_time = (matched_jet_index != -1) ? jet_sub_meantime[matched_jet_index] : -999;
        leading_cluster_sub_jet_mbd_time = (matched_jet_index != -1) ? jet_sub_meantime[matched_jet_index] - mbd_mean_time : -999;
        leading_cluster_sub_jet_dphi = (matched_jet_index != -1) ? max_jet_dphi: -999;
        leading_cluster_sub_jet_xjg = (matched_jet_index != -1) ? max_jet_xjg : -999;
        leading_cluster_sub_jet_xjg_calib = (matched_jet_index != -1) ? max_jet_xjg_calib : -999;
        wt->Fill();
    }

    wt->Write();
    wf->Close();
    f->Close();
}

void skimphoton_parallel(bool isMB = false, int nthreads=8)
{
    if(nthreads < 1) nthreads = 1;

    TFile *f = TFile::Open("../TTrees/Out_Ana536_VtxCut150_merged.root");
    if(!f || f->IsZombie()){
        cout << "Error opening file!" << endl;
        return;
    }
    TTree *t = (TTree*)f->Get("towerntup");
    Long64_t nentries = t->GetEntries();
    Long64_t entries_per_thread = nentries / nthreads;
      
    const string trigger_str = isMB ? "MB" : "photon5";

    bool all_success = true;
    std::vector<pid_t> pids;
    for(int i=0; i<nthreads; i++){
        Long64_t start = i * entries_per_thread;
        Long64_t end = (i == nthreads-1) ? nentries : (i+1) * entries_per_thread;
        pid_t pid = fork();
        if(pid == 0){
            skimphoton_thread(isMB, start, end, i);
            _exit(0);
        }
        else if(pid < 0){
            cout << "Fork failed!" << endl;
            all_success = false;
            break;
        }
        pids.push_back(pid);
    }
    int status=0;
    for(pid_t pid : pids){
        if(waitpid(pid, &status, 0) == -1){
            cout << "Error waiting for process " << pid << endl;
            all_success = false;
        }
        else if(!WIFEXITED(status) || WEXITSTATUS(status) != 0){
            cout << "Process " << pid << " exited with error!" << endl;
            all_success = false;
        }
    }
    if(!all_success){
        cout << "One or more threads failed..." << endl;
        return;
    }

    const string outname = Form("outree_skimphoton_data_trigger_%s_merged.root", trigger_str.c_str());
    const string merge_cmd = Form("hadd -f %s outree_skimphoton_data_trigger_%s_thread*.root", outname.c_str(), trigger_str.c_str());
    cout << "Merging output files with command: " << merge_cmd << endl;
    int merge_status = system(merge_cmd.c_str());
    if(merge_status != 0){
        cout << "Error merging files!" << endl;
        return;
    }

    const string cleanup_cmd = Form("rm outree_skimphoton_data_trigger_%s_thread*.root *cc.d *.so *.pcm", trigger_str.c_str());
    cout << "Cleaning up temporary files with command: " << cleanup_cmd << endl;
    int cleanup_status = system(cleanup_cmd.c_str());
    if(cleanup_status != 0){
        cout << "Error cleaning up temporary files!" << endl;
        return;
    }

    std::cout << "All theads done. Output merged into " << outname << std::endl;

    f->Close();
}
