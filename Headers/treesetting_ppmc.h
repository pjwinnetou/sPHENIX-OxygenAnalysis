#ifndef treesetting_ppmc_h
#define treesetting_ppmc_h

#include <TROOT.h>
#include <TChain.h>
#include <TFile.h>

   TTree          *fChain;   //!pointer to the analyzed TTree or TChain
   Int_t           fCurrent; //!current Tree number in a TChain

   // Declaration of leaf types
   Float_t         z_vertex;
   Float_t         truth_z_vertex;
   vector<float>   *unsubjet02_e;
   vector<float>   *unsubjet02_et;
   vector<float>   *unsubjet02_pt;
   vector<float>   *unsubjet02_eta;
   vector<float>   *unsubjet02_phi;
   vector<float>   *unsubjet02_pt_calib;
   vector<float>   *unsubjet02_emcal_calo_e;
   vector<float>   *unsubjet02_ihcal_calo_e;
   vector<float>   *unsubjet02_ohcal_calo_e;
   vector<float>   *unsubjet03_e;
   vector<float>   *unsubjet03_et;
   vector<float>   *unsubjet03_pt;
   vector<float>   *unsubjet03_eta;
   vector<float>   *unsubjet03_phi;
   vector<float>   *unsubjet03_pt_calib;
   vector<float>   *unsubjet03_emcal_calo_e;
   vector<float>   *unsubjet03_ihcal_calo_e;
   vector<float>   *unsubjet03_ohcal_calo_e;
   vector<float>   *unsubjet04_e;
   vector<float>   *unsubjet04_et;
   vector<float>   *unsubjet04_pt;
   vector<float>   *unsubjet04_eta;
   vector<float>   *unsubjet04_phi;
   vector<float>   *unsubjet04_pt_calib;
   vector<float>   *unsubjet04_emcal_calo_e;
   vector<float>   *unsubjet04_ihcal_calo_e;
   vector<float>   *unsubjet04_ohcal_calo_e;
   vector<float>   *unsubjet05_e;
   vector<float>   *unsubjet05_et;
   vector<float>   *unsubjet05_pt;
   vector<float>   *unsubjet05_eta;
   vector<float>   *unsubjet05_phi;
   vector<float>   *unsubjet05_pt_calib;
   vector<float>   *unsubjet05_emcal_calo_e;
   vector<float>   *unsubjet05_ihcal_calo_e;
   vector<float>   *unsubjet05_ohcal_calo_e;
   vector<float>   *unsubjet06_e;
   vector<float>   *unsubjet06_et;
   vector<float>   *unsubjet06_pt;
   vector<float>   *unsubjet06_eta;
   vector<float>   *unsubjet06_phi;
   vector<float>   *unsubjet06_pt_calib;
   vector<float>   *unsubjet06_emcal_calo_e;
   vector<float>   *unsubjet06_ihcal_calo_e;
   vector<float>   *unsubjet06_ohcal_calo_e;
   vector<float>   *unsubjet07_e;
   vector<float>   *unsubjet07_et;
   vector<float>   *unsubjet07_pt;
   vector<float>   *unsubjet07_eta;
   vector<float>   *unsubjet07_phi;
   vector<float>   *unsubjet07_pt_calib;
   vector<float>   *unsubjet07_emcal_calo_e;
   vector<float>   *unsubjet07_ihcal_calo_e;
   vector<float>   *unsubjet07_ohcal_calo_e;
   vector<float>   *unsubjet08_e;
   vector<float>   *unsubjet08_et;
   vector<float>   *unsubjet08_pt;
   vector<float>   *unsubjet08_eta;
   vector<float>   *unsubjet08_phi;
   vector<float>   *unsubjet08_pt_calib;
   vector<float>   *unsubjet08_emcal_calo_e;
   vector<float>   *unsubjet08_ihcal_calo_e;
   vector<float>   *unsubjet08_ohcal_calo_e;
   vector<float>   *truthjet02_e;
   vector<float>   *truthjet02_et;
   vector<float>   *truthjet02_pt;
   vector<float>   *truthjet02_eta;
   vector<float>   *truthjet02_phi;
   vector<float>   *truthjet03_e;
   vector<float>   *truthjet03_et;
   vector<float>   *truthjet03_pt;
   vector<float>   *truthjet03_eta;
   vector<float>   *truthjet03_phi;
   vector<float>   *truthjet04_e;
   vector<float>   *truthjet04_et;
   vector<float>   *truthjet04_pt;
   vector<float>   *truthjet04_eta;
   vector<float>   *truthjet04_phi;
   vector<float>   *truthjet05_e;
   vector<float>   *truthjet05_et;
   vector<float>   *truthjet05_pt;
   vector<float>   *truthjet05_eta;
   vector<float>   *truthjet05_phi;
   vector<float>   *truthjet06_e;
   vector<float>   *truthjet06_et;
   vector<float>   *truthjet06_pt;
   vector<float>   *truthjet06_eta;
   vector<float>   *truthjet06_phi;
   vector<float>   *truthjet07_e;
   vector<float>   *truthjet07_et;
   vector<float>   *truthjet07_pt;
   vector<float>   *truthjet07_eta;
   vector<float>   *truthjet07_phi;
   vector<float>   *truthjet08_e;
   vector<float>   *truthjet08_et;
   vector<float>   *truthjet08_pt;
   vector<float>   *truthjet08_eta;
   vector<float>   *truthjet08_phi;


   // List of branches
   TBranch        *b_z_vertex;   //!
   TBranch        *b_truth_z_vertex;   //!
   TBranch        *b_unsubjet02_e;   //!
   TBranch        *b_unsubjet02_et;   //!
   TBranch        *b_unsubjet02_pt;   //!
   TBranch        *b_unsubjet02_eta;   //!
   TBranch        *b_unsubjet02_phi;   //!
   TBranch        *b_unsubjet02_pt_calib;   //!
   TBranch        *b_unsubjet02_emcal_calo_e;   //!
   TBranch        *b_unsubjet02_ihcal_calo_e;   //!
   TBranch        *b_unsubjet02_ohcal_calo_e;   //!
   TBranch        *b_unsubjet03_e;   //!
   TBranch        *b_unsubjet03_et;   //!
   TBranch        *b_unsubjet03_pt;   //!
   TBranch        *b_unsubjet03_eta;   //!
   TBranch        *b_unsubjet03_phi;   //!
   TBranch        *b_unsubjet03_pt_calib;   //!
   TBranch        *b_unsubjet03_emcal_calo_e;   //!
   TBranch        *b_unsubjet03_ihcal_calo_e;   //!
   TBranch        *b_unsubjet03_ohcal_calo_e;   //!
   TBranch        *b_unsubjet04_e;   //!
   TBranch        *b_unsubjet04_et;   //!
   TBranch        *b_unsubjet04_pt;   //!
   TBranch        *b_unsubjet04_eta;   //!
   TBranch        *b_unsubjet04_phi;   //!
   TBranch        *b_unsubjet04_pt_calib;   //!
   TBranch        *b_unsubjet04_emcal_calo_e;   //!
   TBranch        *b_unsubjet04_ihcal_calo_e;   //!
   TBranch        *b_unsubjet04_ohcal_calo_e;   //!
   TBranch        *b_unsubjet05_e;   //!
   TBranch        *b_unsubjet05_et;   //!
   TBranch        *b_unsubjet05_pt;   //!
   TBranch        *b_unsubjet05_eta;   //!
   TBranch        *b_unsubjet05_phi;   //!
   TBranch        *b_unsubjet05_pt_calib;   //!
   TBranch        *b_unsubjet05_emcal_calo_e;   //!
   TBranch        *b_unsubjet05_ihcal_calo_e;   //!
   TBranch        *b_unsubjet05_ohcal_calo_e;   //!
   TBranch        *b_unsubjet06_e;   //!
   TBranch        *b_unsubjet06_et;   //!
   TBranch        *b_unsubjet06_pt;   //!
   TBranch        *b_unsubjet06_eta;   //!
   TBranch        *b_unsubjet06_phi;   //!
   TBranch        *b_unsubjet06_pt_calib;   //!
   TBranch        *b_unsubjet06_emcal_calo_e;   //!
   TBranch        *b_unsubjet06_ihcal_calo_e;   //!
   TBranch        *b_unsubjet06_ohcal_calo_e;   //!
   TBranch        *b_unsubjet07_e;   //!
   TBranch        *b_unsubjet07_et;   //!
   TBranch        *b_unsubjet07_pt;   //!
   TBranch        *b_unsubjet07_eta;   //!
   TBranch        *b_unsubjet07_phi;   //!
   TBranch        *b_unsubjet07_pt_calib;   //!
   TBranch        *b_unsubjet07_emcal_calo_e;   //!
   TBranch        *b_unsubjet07_ihcal_calo_e;   //!
   TBranch        *b_unsubjet07_ohcal_calo_e;   //!
   TBranch        *b_unsubjet08_e;   //!
   TBranch        *b_unsubjet08_et;   //!
   TBranch        *b_unsubjet08_pt;   //!
   TBranch        *b_unsubjet08_eta;   //!
   TBranch        *b_unsubjet08_phi;   //!
   TBranch        *b_unsubjet08_pt_calib;   //!
   TBranch        *b_unsubjet08_emcal_calo_e;   //!
   TBranch        *b_unsubjet08_ihcal_calo_e;   //!
   TBranch        *b_unsubjet08_ohcal_calo_e;   //!
   TBranch        *b_truthjet02_e;   //!
   TBranch        *b_truthjet02_et;   //!
   TBranch        *b_truthjet02_pt;   //!
   TBranch        *b_truthjet02_eta;   //!
   TBranch        *b_truthjet02_phi;   //!
   TBranch        *b_truthjet03_e;   //!
   TBranch        *b_truthjet03_et;   //!
   TBranch        *b_truthjet03_pt;   //!
   TBranch        *b_truthjet03_eta;   //!
   TBranch        *b_truthjet03_phi;   //!
   TBranch        *b_truthjet04_e;   //!
   TBranch        *b_truthjet04_et;   //!
   TBranch        *b_truthjet04_pt;   //!
   TBranch        *b_truthjet04_eta;   //!
   TBranch        *b_truthjet04_phi;   //!
   TBranch        *b_truthjet05_e;   //!
   TBranch        *b_truthjet05_et;   //!
   TBranch        *b_truthjet05_pt;   //!
   TBranch        *b_truthjet05_eta;   //!
   TBranch        *b_truthjet05_phi;   //!
   TBranch        *b_truthjet06_e;   //!
   TBranch        *b_truthjet06_et;   //!
   TBranch        *b_truthjet06_pt;   //!
   TBranch        *b_truthjet06_eta;   //!
   TBranch        *b_truthjet06_phi;   //!
   TBranch        *b_truthjet07_e;   //!
   TBranch        *b_truthjet07_et;   //!
   TBranch        *b_truthjet07_pt;   //!
   TBranch        *b_truthjet07_eta;   //!
   TBranch        *b_truthjet07_phi;   //!
   TBranch        *b_truthjet08_e;   //!
   TBranch        *b_truthjet08_et;   //!
   TBranch        *b_truthjet08_pt;   //!
   TBranch        *b_truthjet08_eta;   //!
   TBranch        *b_truthjet08_phi;   //!


void treesetting_ppmc(TTree *fChain)
{
   fChain->SetBranchAddress("z_vertex", &z_vertex, &b_z_vertex);
   fChain->SetBranchAddress("truth_z_vertex", &truth_z_vertex, &b_truth_z_vertex);
   fChain->SetBranchAddress("unsubjet02_e", &unsubjet02_e, &b_unsubjet02_e);
   fChain->SetBranchAddress("unsubjet02_et", &unsubjet02_et, &b_unsubjet02_et);
   fChain->SetBranchAddress("unsubjet02_pt", &unsubjet02_pt, &b_unsubjet02_pt);
   fChain->SetBranchAddress("unsubjet02_eta", &unsubjet02_eta, &b_unsubjet02_eta);
   fChain->SetBranchAddress("unsubjet02_phi", &unsubjet02_phi, &b_unsubjet02_phi);
   fChain->SetBranchAddress("unsubjet02_pt_calib", &unsubjet02_pt_calib, &b_unsubjet02_pt_calib);
   fChain->SetBranchAddress("unsubjet02_emcal_calo_e", &unsubjet02_emcal_calo_e, &b_unsubjet02_emcal_calo_e);
   fChain->SetBranchAddress("unsubjet02_ihcal_calo_e", &unsubjet02_ihcal_calo_e, &b_unsubjet02_ihcal_calo_e);
   fChain->SetBranchAddress("unsubjet02_ohcal_calo_e", &unsubjet02_ohcal_calo_e, &b_unsubjet02_ohcal_calo_e);
   fChain->SetBranchAddress("unsubjet03_e", &unsubjet03_e, &b_unsubjet03_e);
   fChain->SetBranchAddress("unsubjet03_et", &unsubjet03_et, &b_unsubjet03_et);
   fChain->SetBranchAddress("unsubjet03_pt", &unsubjet03_pt, &b_unsubjet03_pt);
   fChain->SetBranchAddress("unsubjet03_eta", &unsubjet03_eta, &b_unsubjet03_eta);
   fChain->SetBranchAddress("unsubjet03_phi", &unsubjet03_phi, &b_unsubjet03_phi);
   fChain->SetBranchAddress("unsubjet03_pt_calib", &unsubjet03_pt_calib, &b_unsubjet03_pt_calib);
   fChain->SetBranchAddress("unsubjet03_emcal_calo_e", &unsubjet03_emcal_calo_e, &b_unsubjet03_emcal_calo_e);
   fChain->SetBranchAddress("unsubjet03_ihcal_calo_e", &unsubjet03_ihcal_calo_e, &b_unsubjet03_ihcal_calo_e);
   fChain->SetBranchAddress("unsubjet03_ohcal_calo_e", &unsubjet03_ohcal_calo_e, &b_unsubjet03_ohcal_calo_e);
   fChain->SetBranchAddress("unsubjet04_e", &unsubjet04_e, &b_unsubjet04_e);
   fChain->SetBranchAddress("unsubjet04_et", &unsubjet04_et, &b_unsubjet04_et);
   fChain->SetBranchAddress("unsubjet04_pt", &unsubjet04_pt, &b_unsubjet04_pt);
   fChain->SetBranchAddress("unsubjet04_eta", &unsubjet04_eta, &b_unsubjet04_eta);
   fChain->SetBranchAddress("unsubjet04_phi", &unsubjet04_phi, &b_unsubjet04_phi);
   fChain->SetBranchAddress("unsubjet04_pt_calib", &unsubjet04_pt_calib, &b_unsubjet04_pt_calib);
   fChain->SetBranchAddress("unsubjet04_emcal_calo_e", &unsubjet04_emcal_calo_e, &b_unsubjet04_emcal_calo_e);
   fChain->SetBranchAddress("unsubjet04_ihcal_calo_e", &unsubjet04_ihcal_calo_e, &b_unsubjet04_ihcal_calo_e);
   fChain->SetBranchAddress("unsubjet04_ohcal_calo_e", &unsubjet04_ohcal_calo_e, &b_unsubjet04_ohcal_calo_e);
   fChain->SetBranchAddress("unsubjet05_e", &unsubjet05_e, &b_unsubjet05_e);
   fChain->SetBranchAddress("unsubjet05_et", &unsubjet05_et, &b_unsubjet05_et);
   fChain->SetBranchAddress("unsubjet05_pt", &unsubjet05_pt, &b_unsubjet05_pt);
   fChain->SetBranchAddress("unsubjet05_eta", &unsubjet05_eta, &b_unsubjet05_eta);
   fChain->SetBranchAddress("unsubjet05_phi", &unsubjet05_phi, &b_unsubjet05_phi);
   fChain->SetBranchAddress("unsubjet05_pt_calib", &unsubjet05_pt_calib, &b_unsubjet05_pt_calib);
   fChain->SetBranchAddress("unsubjet05_emcal_calo_e", &unsubjet05_emcal_calo_e, &b_unsubjet05_emcal_calo_e);
   fChain->SetBranchAddress("unsubjet05_ihcal_calo_e", &unsubjet05_ihcal_calo_e, &b_unsubjet05_ihcal_calo_e);
   fChain->SetBranchAddress("unsubjet05_ohcal_calo_e", &unsubjet05_ohcal_calo_e, &b_unsubjet05_ohcal_calo_e);
   fChain->SetBranchAddress("unsubjet06_e", &unsubjet06_e, &b_unsubjet06_e);
   fChain->SetBranchAddress("unsubjet06_et", &unsubjet06_et, &b_unsubjet06_et);
   fChain->SetBranchAddress("unsubjet06_pt", &unsubjet06_pt, &b_unsubjet06_pt);
   fChain->SetBranchAddress("unsubjet06_eta", &unsubjet06_eta, &b_unsubjet06_eta);
   fChain->SetBranchAddress("unsubjet06_phi", &unsubjet06_phi, &b_unsubjet06_phi);
   fChain->SetBranchAddress("unsubjet06_pt_calib", &unsubjet06_pt_calib, &b_unsubjet06_pt_calib);
   fChain->SetBranchAddress("unsubjet06_emcal_calo_e", &unsubjet06_emcal_calo_e, &b_unsubjet06_emcal_calo_e);
   fChain->SetBranchAddress("unsubjet06_ihcal_calo_e", &unsubjet06_ihcal_calo_e, &b_unsubjet06_ihcal_calo_e);
   fChain->SetBranchAddress("unsubjet06_ohcal_calo_e", &unsubjet06_ohcal_calo_e, &b_unsubjet06_ohcal_calo_e);
   fChain->SetBranchAddress("unsubjet07_e", &unsubjet07_e, &b_unsubjet07_e);
   fChain->SetBranchAddress("unsubjet07_et", &unsubjet07_et, &b_unsubjet07_et);
   fChain->SetBranchAddress("unsubjet07_pt", &unsubjet07_pt, &b_unsubjet07_pt);
   fChain->SetBranchAddress("unsubjet07_eta", &unsubjet07_eta, &b_unsubjet07_eta);
   fChain->SetBranchAddress("unsubjet07_phi", &unsubjet07_phi, &b_unsubjet07_phi);
   fChain->SetBranchAddress("unsubjet07_pt_calib", &unsubjet07_pt_calib, &b_unsubjet07_pt_calib);
   fChain->SetBranchAddress("unsubjet07_emcal_calo_e", &unsubjet07_emcal_calo_e, &b_unsubjet07_emcal_calo_e); 
   fChain->SetBranchAddress("unsubjet07_ihcal_calo_e", &unsubjet07_ihcal_calo_e, &b_unsubjet07_ihcal_calo_e);
   fChain->SetBranchAddress("unsubjet07_ohcal_calo_e", &unsubjet07_ohcal_calo_e, &b_unsubjet07_ohcal_calo_e);
   fChain->SetBranchAddress("unsubjet08_e", &unsubjet08_e, &b_unsubjet08_e);
   fChain->SetBranchAddress("unsubjet08_et", &unsubjet08_et, &b_unsubjet08_et);
   fChain->SetBranchAddress("unsubjet08_pt", &unsubjet08_pt, &b_unsubjet08_pt);
   fChain->SetBranchAddress("unsubjet08_eta", &unsubjet08_eta, &b_unsubjet08_eta);
   fChain->SetBranchAddress("unsubjet08_phi", &unsubjet08_phi, &b_unsubjet08_phi);
   fChain->SetBranchAddress("unsubjet08_pt_calib", &unsubjet08_pt_calib, &b_unsubjet08_pt_calib);
   fChain->SetBranchAddress("unsubjet08_emcal_calo_e", &unsubjet08_emcal_calo_e, &b_unsubjet08_emcal_calo_e);
   fChain->SetBranchAddress("unsubjet08_ihcal_calo_e", &unsubjet08_ihcal_calo_e, &b_unsubjet08_ihcal_calo_e);
   fChain->SetBranchAddress("unsubjet08_ohcal_calo_e", &unsubjet08_ohcal_calo_e, &b_unsubjet08_ohcal_calo_e);
   fChain->SetBranchAddress("truthjet02_e", &truthjet02_e, &b_truthjet02_e);
   fChain->SetBranchAddress("truthjet02_et", &truthjet02_et, &b_truthjet02_et);
   fChain->SetBranchAddress("truthjet02_pt", &truthjet02_pt, &b_truthjet02_pt);
   fChain->SetBranchAddress("truthjet02_eta", &truthjet02_eta, &b_truthjet02_eta);
   fChain->SetBranchAddress("truthjet02_phi", &truthjet02_phi, &b_truthjet02_phi);
   fChain->SetBranchAddress("truthjet03_e", &truthjet03_e, &b_truthjet03_e);
   fChain->SetBranchAddress("truthjet03_et", &truthjet03_et, &b_truthjet03_et);
   fChain->SetBranchAddress("truthjet03_pt", &truthjet03_pt, &b_truthjet03_pt);
   fChain->SetBranchAddress("truthjet03_eta", &truthjet03_eta, &b_truthjet03_eta);
   fChain->SetBranchAddress("truthjet03_phi", &truthjet03_phi, &b_truthjet03_phi);
   fChain->SetBranchAddress("truthjet04_e", &truthjet04_e, &b_truthjet04_e);
   fChain->SetBranchAddress("truthjet04_et", &truthjet04_et, &b_truthjet04_et);
   fChain->SetBranchAddress("truthjet04_pt", &truthjet04_pt, &b_truthjet04_pt);
   fChain->SetBranchAddress("truthjet04_eta", &truthjet04_eta, &b_truthjet04_eta);
   fChain->SetBranchAddress("truthjet04_phi", &truthjet04_phi, &b_truthjet04_phi);
   fChain->SetBranchAddress("truthjet05_e", &truthjet05_e, &b_truthjet05_e);
   fChain->SetBranchAddress("truthjet05_et", &truthjet05_et, &b_truthjet05_et);
   fChain->SetBranchAddress("truthjet05_pt", &truthjet05_pt, &b_truthjet05_pt);
   fChain->SetBranchAddress("truthjet05_eta", &truthjet05_eta, &b_truthjet05_eta);
   fChain->SetBranchAddress("truthjet05_phi", &truthjet05_phi, &b_truthjet05_phi);
   fChain->SetBranchAddress("truthjet06_e", &truthjet06_e, &b_truthjet06_e);
   fChain->SetBranchAddress("truthjet06_et", &truthjet06_et, &b_truthjet06_et);
   fChain->SetBranchAddress("truthjet06_pt", &truthjet06_pt, &b_truthjet06_pt);
   fChain->SetBranchAddress("truthjet06_eta", &truthjet06_eta, &b_truthjet06_eta);
   fChain->SetBranchAddress("truthjet06_phi", &truthjet06_phi, &b_truthjet06_phi);
   fChain->SetBranchAddress("truthjet07_e", &truthjet07_e, &b_truthjet07_e);
   fChain->SetBranchAddress("truthjet07_et", &truthjet07_et, &b_truthjet07_et);
   fChain->SetBranchAddress("truthjet07_pt", &truthjet07_pt, &b_truthjet07_pt);
   fChain->SetBranchAddress("truthjet07_eta", &truthjet07_eta, &b_truthjet07_eta);
   fChain->SetBranchAddress("truthjet07_phi", &truthjet07_phi, &b_truthjet07_phi);
   fChain->SetBranchAddress("truthjet08_e", &truthjet08_e, &b_truthjet08_e);
   fChain->SetBranchAddress("truthjet08_et", &truthjet08_et, &b_truthjet08_et);
   fChain->SetBranchAddress("truthjet08_pt", &truthjet08_pt, &b_truthjet08_pt);
   fChain->SetBranchAddress("truthjet08_eta", &truthjet08_eta, &b_truthjet08_eta);
   fChain->SetBranchAddress("truthjet08_phi", &truthjet08_phi, &b_truthjet08_phi);
}

#endif 
