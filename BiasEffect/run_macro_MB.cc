#include "Pythia8/Pythia.h"
#include "Pythia8/HeavyIons.h"

using namespace Pythia8;

#include "TFile.h"
#include "TTree.h"
#include "TSystem.h"
#include "TROOT.h"
#include "TH1D.h"
#include <vector>
#include <fstream>
#include <map>
#include <iostream>
#include "headers.h"

int main(int argc, char* argv[])
{
  //gSystem->Load("./MyDict_cxx.so");
  if (argc < 2) {
    std::cerr << "Usage: " << argv[0] << " <job_index>\n";
    return 1;
  }

  int jobIndex = atoi(argv[1]); // e.g., 0, 1, 2, ...

  Long64_t nEvent = atoi(argv[2]);
  std::string acctype= argv[3];
  std::string collisionenergy;
  float etalow = -1;
  float etahigh = -1;
  if(acctype == "LHC"){
    collisionenergy = "5360.";
    etalow = 3.2; etahigh = 4.9;
  }
  else if(acctype == "RHIC"){
    collisionenergy = "200.";
    etalow = 3.51; etahigh = 4.61;
  }
  else{
    std::cerr << "Collision type error. User either LHC or RHIC" << std::endl;
    return 1;
  }

  bool DEBUG = false;
  
  //ROOT::EnableImplicitMT(4); // Enable Multi-threading
  long int nCountDebug = 500;
  Pythia pythia;
//  pythia.particleData.addParticle(1000080160, "16O", 6, 30, 0, 15.994915);
  pythia.readString("Beams:idA = 1000080160");
  pythia.readString("Beams:idB = 1000080160");
//  pythia.particleData.addParticle(1000791970, "197Au", 6, 158, 0, 196.96657);
//pythia.readString("Beams:idA = 1000791970");
//pythia.readString("Beams:idB = 1000791970");

  pythia.readString(Form("Beams:eCM = %s",collisionenergy.c_str()));     
  pythia.readString("Beams:frameType = 1");

  pythia.readString("Angantyr:CollisionModel = 2");
  pythia.readString("HeavyIon:SigFitErr = "
                    "0.02,0.02,0.1,0.05,0.05,0.0,0.1,0.0");
  pythia.readString("HeavyIon:SigFitDefPar = 2.15,17.24,0.33");
  pythia.readString("HeavyIon:SigFitNGen = 20");

  pythia.readString("Random:setSeed = on");
  pythia.readString(Form("Random:seed = %d", 100 + jobIndex));

  pythia.readString(Form("Next:numberCount = %ld",nCountDebug));

  if (!pythia.init()) return 1;


  TFile *wf = new TFile(Form("outputMBRef%s/out_job%d.root", acctype.c_str(),jobIndex), "RECREATE");
  TH1D* hncoll1 = new TH1D("hncoll1",";Ncoll1;",100,0,100);
  TH1D* hncoll2 = new TH1D("hncoll2",";Ncoll2;",100,0,100);
  TH1D* hncollglauber = new TH1D("hncollglauber",";NcollGlauber;",100,0,100);
  TH1D* hnpart = new TH1D("hnpart",";Npart;",40,0,40);
  TH1D* hch = new TH1D("hch","hch",300,0,300);
  TH1D* hsumet = new TH1D("hsumet","hsumet",800,0,600);
  // single-PMT particle-count distributions (filled once per PMT per event, all 128 PMTs)
  TH1D* hpmt_nparall      = new TH1D("hpmt_nparall",     ";particles per PMT (all final-state);",30,-0.5,29.5);
  TH1D* hpmt_nparcharged  = new TH1D("hpmt_nparcharged", ";particles per PMT (charged);",        30,-0.5,29.5);

  double sumW = 0;
  int nparcharged;
  int nparall;
  int nparallf, nparallb, nparchargedf, nparchargedb;
  double sum_et;
  double weight=0;
  int nColl=0;
  int nCollG=0;
  int nPart=0;

  // per-PMT counts (forward = indices 0..63, backward = indices 64..127)
  // PMT segmentation: 64 equal-#Delta#phi slices per side; full eta range = [etalow, etahigh]
  const int kNphiPMT = 64;
  const int kNPMT    = 2 * kNphiPMT;  // 128
  int nparall_pmt[kNPMT];
  int nparcharged_pmt[kNPMT];

  TTree *tree= new TTree("tree","");
  tree->Branch("nColl",&nColl,"nColl/I");
  tree->Branch("nCollG",&nCollG,"nCollG/I");
  tree->Branch("nPart",&nPart,"nPart/I");
  tree->Branch("weight",&weight,"weight/D");
  tree->Branch("nparall",&nparall,"nparall/I");
  tree->Branch("nparcharged",&nparcharged,"nparcharged/I");
  tree->Branch("nparallf",&nparallf,"nparallf/I");
  tree->Branch("nparallb",&nparallb,"nparallb/I");
  tree->Branch("nparchargedf",&nparchargedf,"nparchargedf/I");
  tree->Branch("nparchargedb",&nparchargedb,"nparchargedb/I");
  tree->Branch("nparall_pmt",     nparall_pmt,     "nparall_pmt[128]/I");
  tree->Branch("nparcharged_pmt", nparcharged_pmt, "nparcharged_pmt[128]/I");

  int count=0;
  int counthighpt = 0;
  SlowJet slowJet( -1, 0.2, 10, 1.3, 2 );

  for(Long64_t iEvent=0;iEvent<nEvent;iEvent++){
    if (!pythia.next()) continue;

    int code = pythia.info.code();
    if ( ( iEvent % nCountDebug ) == 0 ) std::cout << " run " << count << " events, out of " << iEvent << " attempted / " << (double) iEvent/nEvent * 100 << "(%) ... current code " << code << std::endl; 
    weight = pythia.info.weight();
    
    auto hiPtr = pythia.info.hiInfo;
    auto scPtr = hiPtr->subCollisionsPtr();
    nColl = 0;
    nCollG = 0;
    for (auto sc : *scPtr) {
      if (sc.type == SubCollision::ABS) ++nCollG;
    }
    nColl = hiPtr->nCollND();
    if(nColl<=0) continue;
    nPart = hiPtr->nAbsTarg();
    
    nparcharged= 0;
    nparall= 0;
    nparchargedf=0;
    nparchargedb=0;
    nparallf=0;
    nparallb=0;
    for(int i=0;i<kNPMT;i++){ nparall_pmt[i]=0; nparcharged_pmt[i]=0; }
    for (int j = 0; j < pythia.event.size(); ++j) {
      const auto& p = pythia.event[j];

      if (!p.isFinal()) continue;
      float eta = p.eta();
      float pt = p.pT();
      if(pt<0.05) continue;
      float e = p.e();
      float et = calcEt(pt,eta,e);
      if(fabs(eta)< etalow || fabs(eta)>etahigh) continue;

      float phi = p.phi();
      int phi_idx = (int) std::floor( (phi + M_PI) / (2.0 * M_PI) * kNphiPMT );
      if(phi_idx < 0) phi_idx = 0;
      if(phi_idx >= kNphiPMT) phi_idx = kNphiPMT - 1;
      int pmt_idx = (eta > 0) ? phi_idx : (kNphiPMT + phi_idx);

      if(p.isCharged()){
        nparcharged++;
        nparcharged_pmt[pmt_idx]++;
        if(eta < etahigh && eta>etalow) nparchargedf++;
        if(eta < -etalow && eta>-etahigh) nparchargedb++;
      }
      nparall++;
      nparall_pmt[pmt_idx]++;
      if(eta < etahigh && eta>etalow) nparallf++;
      if(eta < -etalow && eta>-etahigh) nparallb++;
    }

    for(int i=0;i<kNPMT;i++){
      hpmt_nparall    ->Fill(nparall_pmt[i],     weight);
      hpmt_nparcharged->Fill(nparcharged_pmt[i], weight);
    }

    tree->Fill();
    sumW += weight;

    count++;
  }


  pythia.stat();
  std::cout << "total events : " << count << std::endl;

    double sigmaInel = 0.;
  double sigmaInel2Err = 0.;
  for (int i : {101, 103, 104, 105}) {
    sigmaInel += pythia.info.sigmaGen(i);
    sigmaInel2Err += pow2(pythia.info.sigmaErr(i));
  }
  // Convenient short-hands.
  const string projName = pythia.particleData.name(pythia.event[1].id());
  const string targName = pythia.particleData.name(pythia.event[2].id());
  const double eCM = pythia.info.eCM();
  cout << "\n=======Output=====================" << endl;
  cout << "Incoherent, inelastic cross section for:" << endl;
  cout << projName << " on " << targName << " at sqrt(s_NN) = ";
  cout << eCM << " GeV." << endl;
  cout << "sigma = " << sigmaInel << " +/- " << sqrt(sigmaInel2Err) <<
  " mb." <<  endl;
  cout << "===============================================" << endl;

/*
  HistPlot hpl("plot426");
  hpl.frame("fig426", "Glauber statistics "+projName+" on "+targName+
      " $\\sqrt{s_{\\mathrm{NN}}}$ = "+to_string(eCM)+" GeV", "$N$", "$P(N)$" );
  hpl.add(nColl1/sumW, "-,blue","Subcollisions from main426");
  hpl.add(nColl2/sumW, "x,green","Subcollisions from hiInfo");
  hpl.add(nCollGlauber/sumW, "-,red", "Subcollisions from main426, "
      "including failed");
  hpl.add(nPart/sumW, "*,orange", "Participants from hiInfo");
  hpl.plot(0, 15, 1e-6, 1, true);
*/
  wf->cd();
  hncoll1->Write();
  hncoll2->Write();
  hncollglauber->Write();
  hnpart->Write();
  hch->Write();
  hsumet->Write();
  hpmt_nparall->Write();
  hpmt_nparcharged->Write();
  tree->Write();
  wf->Close();
  return 0;
}
