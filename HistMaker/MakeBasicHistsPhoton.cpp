#include <iostream>
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "../Headers/photontreesetup.h"
#include "../Headers/basicplotutils.h"

using namespace std;

void MakeBasicHistsPhoton(bool isMC=false, bool isMB=false)
{
    gStyle->SetOptStat(0);
    std::string trigger_str = (isMB) ? "MB" : "photon5";
    TFile *f = TFile::Open(Form("../Skimmer/outree_skimphoton_data_trigger_%s_merged.root", trigger_str.c_str()));
    TFile *wf = new TFile(Form("histphoton_isMC%d_isMB%d.root", isMC, isMB),"recreate");
    TTree *t = (TTree*)f->Get("tree");
    photontreesetup(t, isMC);
    
    TH1D* h_vz = new TH1D("h_vz","",400,-150,150);
    TH1D* h_centbin = new TH1D("h_centbin","",101,-0.5,100.5);
    TH1D* h_mbd_charge_sum = new TH1D("h_mbd_charge_sum","",100,0,500);
    TH2D* h_mbd_charge_sum_vs_centbin = new TH2D("h_mbd_charge_sum_vs_centbin","",101,-0.5,100.5,100,0,500);
    TH1D* h_mbd_mean_time = new TH1D("h_mbd_mean_time","",100,-25,25);

    TH1D* h_cluster_time = new TH1D("h_cluster_time","",400,-90,115);
    TH1D* h_cluster_pt = new TH1D("h_cluster_pt","",100,0,50);

    TH1D* h_cluster_eta = new TH1D("h_cluster_eta","",100,-1.1,1.1);
    TH1D* h_cluster_phi = new TH1D("h_cluster_phi","",100,-TMath::Pi(),TMath::Pi());
    TH2D* h_cluster_eta_phi = new TH2D("h_cluster_eta_phi","",100,-1.1,1.1,100,-TMath::Pi(),TMath::Pi());
    TH1D* h_cluster_mbd_time = new TH1D("h_cluster_mbd_time","",100,-20,20);
    TH2D* h_cluster_time_vs_mbd_time = new TH2D("h_cluster_time_vs_mbd_time","",100,-20,20,100,-90,115);
    TH2D* h_cluster_time_vs_mbd_time_bkgrm = new TH2D("h_cluster_time_vs_mbd_time_bkgrm","",100,-20,20,100,-90,115);

    TH1D* h_cluster_pt_bkgrm = new TH1D("h_cluster_pt_bkgrm","",100,0,50);
    TH1D* h_cluster_pt_bkgrm_recoiljet = new TH1D("h_cluster_pt_bkgrm_recoiljet","",100,0,50);
    
    TH1D* h_cluster_pt_bkgrm_cent = new TH1D("h_cluster_pt_bkgrm_cent","",100,0,50);
    TH1D* h_cluster_pt_bkgrm_peri = new TH1D("h_cluster_pt_bkgrm_peri","",100,0,50);
    TH1D* h_cluster_pt_bkgrm_recoiljet_cent = new TH1D("h_cluster_pt_bkgrm_recoiljet_cent","",100,0,50);
    TH1D* h_cluster_pt_bkgrm_recoiljet_peri = new TH1D("h_cluster_pt_bkgrm_recoiljet_peri","",100,0,50);

    TH1D* h_cluster_time_bkgrm = new TH1D("h_cluster_time_bkgrm","",400,-90,115);
    TH2D* h_cluster_time_bkgrm_vs_run = new TH2D("h_cluster_time_bkgrm_vs_run","",401,82349.5,82750.5,100,-90,115);
    TH2D* h_cluster_eta_phi_bkgrm = new TH2D("h_cluster_eta_phi_bkgrm","",100,-1.1,1.1,100,-TMath::Pi(),TMath::Pi());

    TH1D* h_cluster_pt_bkgrm_lowtime = new TH1D("h_cluster_pt_bkgrm_lowtime","",100,0,50);
    TH2D* h_cluster_eta_phi_bkgrm_lowtime = new TH2D("h_cluster_eta_phi_bkgrm_lowtime","",100,-1.1,1.1,100,-TMath::Pi(),TMath::Pi());

    TH1D* h_xjg = new TH1D("h_xjg","",100,0,4);
    TH1D* h_dphi = new TH1D("h_dphi","",50,0,TMath::Pi());

    TH1D* h_xjg_sub = new TH1D("h_xjg_sub","",100,0,4);
    TH1D* h_dphi_sub = new TH1D("h_dphi_sub","",50,0,TMath::Pi());

    TH1D* h_xjg_cent[nCentBins];
    TH1D* h_xjg_calib_cent[nCentBins];
    TH1D* h_xjg_sub_cent[nCentBins];
    TH1D* h_xjg_sub_calib_cent[nCentBins];
    for(int ic=0; ic<nCentBins; ic++)
    {
        h_xjg_cent[ic] = new TH1D(Form("h_xjg_cent_%d",ic),"",40,0,4);
        h_xjg_calib_cent[ic] = new TH1D(Form("h_xjg_calib_cent_%d",ic),"",40,0,4);
        h_xjg_sub_cent[ic] = new TH1D(Form("h_xjg_sub_cent_%d",ic),"",40,0,4);
        h_xjg_sub_calib_cent[ic] = new TH1D(Form("h_xjg_sub_calib_cent_%d",ic),"",40,0,4);
    }

    Long64_t nentries = t->GetEntries();
    for(Long64_t i=0; i<nentries; i++){
        t->GetEntry(i);
        if(i%10000==0) cout << "Processing entry: " << i << " out of " << nentries << " (" << Form("%.3f",(double)i/nentries*100) << "%)" << endl;

        if(leading_cluster_pt < cluster_pt_cut) continue;
        if(fabs(leading_cluster_eta) > cluster_eta_cut) continue;

        h_vz->Fill(vz);
        if(abs(vz)>vzcut) continue;
        if(centbin>-999) {
            h_centbin->Fill(centbin);
            h_mbd_charge_sum_vs_centbin->Fill(centbin,mbd_charge_sum);
        }
        h_mbd_charge_sum->Fill(mbd_charge_sum);
        h_mbd_mean_time->Fill(mbd_mean_time);

        leading_cluster_time = leading_cluster_time*17.6;
        h_cluster_time->Fill(leading_cluster_time);
        h_cluster_pt->Fill(leading_cluster_pt);
        h_cluster_eta->Fill(leading_cluster_eta);
        h_cluster_phi->Fill(leading_cluster_phi);
        h_cluster_mbd_time->Fill(leading_cluster_mbd_time);
        h_cluster_eta_phi->Fill(leading_cluster_eta, leading_cluster_phi);
        h_cluster_time_vs_mbd_time->Fill(mbd_mean_time, leading_cluster_time);

        if(abs(leading_cluster_eta)>cluster_eta_cut) continue;
        if(leading_cluster_phi > cluster_phi_lowcut && leading_cluster_phi < cluster_phi_highcut && leading_cluster_eta <-0.5) continue;
        h_cluster_pt_bkgrm->Fill(leading_cluster_pt);
        h_cluster_time_bkgrm->Fill(leading_cluster_time);
        h_cluster_time_bkgrm_vs_run->Fill(runnumber, leading_cluster_time);
        h_cluster_eta_phi_bkgrm->Fill(leading_cluster_eta, leading_cluster_phi);
        h_cluster_time_vs_mbd_time_bkgrm->Fill(mbd_mean_time, leading_cluster_time);

        if(mbd_charge_sum < mbdcharge_boundaries[0] && mbd_charge_sum >= mbdcharge_boundaries[1] && leading_cluster_bdt>bdtcut && leading_cluster_iso04_hcal<isohcalcut && leading_cluster_iso04_emcal<isoemcalcut)
            h_cluster_pt_bkgrm_cent->Fill(leading_cluster_pt);
        if(mbd_charge_sum < mbdcharge_boundaries[nCentBins] && mbd_charge_sum >= mbdcharge_boundaries[nCentBins-1] && leading_cluster_bdt>bdtcut && leading_cluster_iso04_hcal<isohcalcut && leading_cluster_iso04_emcal<isoemcalcut)
            h_cluster_pt_bkgrm_peri->Fill(leading_cluster_pt);
    
        if(leading_cluster_time < -11.5){
            h_cluster_pt_bkgrm_lowtime->Fill(leading_cluster_pt);
            h_cluster_eta_phi_bkgrm_lowtime->Fill(leading_cluster_eta, leading_cluster_phi);
        }

        if(bool_isrecoil_jet){
            if(!InBadJetRegion(leading_cluster_jet_phi, leading_cluster_jet_eta)){
                FillDphiXjg(h_dphi, h_xjg, leading_cluster_jet_dphi, leading_cluster_jet_xjg);
                if(leading_cluster_jet_dphi > 3.*M_PI/4.&& leading_cluster_pt>15 && leading_cluster_bdt>bdtcut){// && leading_cluster_bdt>bdtcut && leading_cluster_iso04_hcal<isohcalcut && leading_cluster_iso04_emcal<isoemcalcut){
                    int thiscentbin = FindCentBin(mbd_charge_sum);
                    if(thiscentbin!=-1)
                    {
                        h_xjg_cent[thiscentbin]->Fill(leading_cluster_jet_xjg);
                        h_xjg_calib_cent[thiscentbin]->Fill(leading_cluster_jet_xjg_calib);
                    }
                }
            }
            if(!InBadJetRegion(leading_cluster_sub_jet_phi, leading_cluster_sub_jet_eta)){
                FillDphiXjg(h_dphi_sub, h_xjg_sub, leading_cluster_sub_jet_dphi, leading_cluster_sub_jet_xjg);
                if(leading_cluster_sub_jet_dphi > 3.*M_PI/4.&& leading_cluster_pt>15 && leading_cluster_bdt>bdtcut){// && leading_cluster_bdt>bdtcut && leading_cluster_iso04_hcal<isohcalcut && leading_cluster_iso04_emcal<isoemcalcut){
                    int thiscentbin = FindCentBin(mbd_charge_sum);
                    h_cluster_pt_bkgrm_recoiljet->Fill(leading_cluster_pt);
                    if(thiscentbin==0) h_cluster_pt_bkgrm_recoiljet_cent->Fill(leading_cluster_pt);
                    if(thiscentbin==nCentBins-1) h_cluster_pt_bkgrm_recoiljet_peri->Fill(leading_cluster_pt);
                    if(thiscentbin!=-1){
                        h_xjg_sub_cent[thiscentbin]->Fill(leading_cluster_sub_jet_xjg);
                        h_xjg_sub_calib_cent[thiscentbin]->Fill(leading_cluster_sub_jet_xjg_calib);
                    }
                }
            }
        }
    }

    wf->cd();
    h_vz->Write();
    h_centbin->Write();
    h_mbd_charge_sum->Write();
    h_mbd_charge_sum_vs_centbin->Write();
    h_mbd_mean_time->Write();

    h_cluster_time->Write();
    h_cluster_pt->Write();
    h_cluster_eta->Write();
    h_cluster_phi->Write();
    h_cluster_mbd_time->Write();
    h_cluster_eta_phi->Write();  
    h_cluster_pt_bkgrm->Write();
    h_cluster_time_bkgrm->Write();
    h_cluster_time_bkgrm_vs_run->Write();
    h_cluster_eta_phi_bkgrm->Write();

    h_cluster_pt_bkgrm_lowtime->Write();
    h_cluster_eta_phi_bkgrm_lowtime->Write();

    h_cluster_time_vs_mbd_time->Write();
    h_cluster_time_vs_mbd_time_bkgrm->Write();

    h_xjg->Write();
    h_dphi->Write();
    h_xjg_sub->Write();
    h_dphi_sub->Write();

    for(int ic=0; ic<nCentBins; ic++){
        h_xjg_cent[ic]->Write();
        h_xjg_calib_cent[ic]->Write();
        h_xjg_sub_cent[ic]->Write();
        h_xjg_sub_calib_cent[ic]->Write();
    }

    h_cluster_pt_bkgrm_cent->Write();
    h_cluster_pt_bkgrm_peri->Write();

    h_cluster_pt_bkgrm_recoiljet->Write();
    h_cluster_pt_bkgrm_recoiljet_cent->Write();
    h_cluster_pt_bkgrm_recoiljet_peri->Write();

    wf->Close();
    f->Close();
}
