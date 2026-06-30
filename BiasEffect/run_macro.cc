#include "Pythia8/Pythia.h"
#include "Pythia8/HeavyIons.h"
using namespace Pythia8;

#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TRandom3.h"
#include "TSystem.h"
#include <vector>
#include <fstream>
#include <iostream>
#include "headers.h"

int main(int argc, char* argv[])
{
  if (argc < 4) {
    std::cerr << "Usage: " << argv[0]
              << " <job_index> <nEvent> <acctype RHIC|LHC>\n";
    return 1;
  }

  const int         jobIndex = atoi(argv[1]);
  const Long64_t    nEvent   = atoi(argv[2]);
  const std::string acctype  = argv[3];

  std::string collisionenergy;
  float etalow = -1, etahigh = -1;
  float jetPtMinCut = -1, jetEtaMaxCut = -1;

  if (acctype == "RHIC") {
    collisionenergy = "200.";
    etalow = 3.51;  etahigh = 4.61;
    jetPtMinCut  = 10;
    jetEtaMaxCut = 0.7;
  } else if (acctype == "LHC") {
    collisionenergy = "5360.";
    etalow = 3.2;   etahigh = 4.9;
    jetPtMinCut  = 10;
    jetEtaMaxCut = 2.1;
  } else {
    std::cerr << "Collision type error. Use RHIC or LHC\n";
    return 1;
  }

  const int nCent = 5;
  const int centbin[nCent + 1] = {0, 20, 40, 60, 80, 100};

  const int    nCentBins = 100;
  const double kSigN0    = 0.15;
  const double kSigPart  = 0.16;   // sigma(N) = sqrt(N)*kSigPart for N>=1
  const double kFBCut    = 0.5;    // event-selection threshold on smeared F & B

  const int   nBinsNcoll = 300;
  const int   nPtJetBins = 300;
  const float ptjetmin   = 0;
  const float ptjetmax   = 300;

  const std::string boundaryFile = "CentralityCalibration/Centrality_calib_nparcharged.txt";
  auto boundaries = load_boundaries(boundaryFile);
  if ((int)boundaries.size() != nCentBins + 1) {
    std::cerr << "ERROR: boundaries file " << boundaryFile
              << " has " << boundaries.size()
              << " entries; expected " << nCentBins + 1 << "\n";
    return 1;
  }

  const std::string outdir = Form("output%s", acctype.c_str());
  gSystem->mkdir(outdir.c_str(), kTRUE);

  TFile* wf = new TFile(Form("%s/out_job%d.root",
                             outdir.c_str(), jobIndex), "RECREATE");

  // ------------------------------------------------------------------
  // Two parallel sets of histograms:
  //   "inc"  — inclusive (no trigger cut)             → pure auto-correlation bias
  //   "sel"  — trigger cut applied (smeared_f && smeared_b > kFBCut) → combined bias
  // ------------------------------------------------------------------
  TH1D* hncollall      = new TH1D("hncollall",      ";N_{coll};",         nBinsNcoll, 0, nBinsNcoll);
  TH1D* hncollall_sel  = new TH1D("hncollall_sel",  ";N_{coll};",         nBinsNcoll, 0, nBinsNcoll);
  TH1D* hjetptall      = new TH1D("hjetptall",      ";p_{T}^{jet} [GeV];",nPtJetBins, ptjetmin, ptjetmax);
  TH1D* hjetptall_sel  = new TH1D("hjetptall_sel",  ";p_{T}^{jet} [GeV];",nPtJetBins, ptjetmin, ptjetmax);
  TH1D* hcent_qa       = new TH1D("hcent_qa",       ";Centrality (%);weighted events", nCentBins, 0, 100);
  TH1D* hcent_qa_sel   = new TH1D("hcent_qa_sel",   ";Centrality (%);weighted events", nCentBins, 0, 100);
  TH1D* hncoll[nCent];
  TH1D* hncoll_sel[nCent];
  TH1D* hjetpt[nCent];
  TH1D* hjetpt_sel[nCent];
  for (int ic = 0; ic < nCent; ++ic) {
    hncoll[ic]      = new TH1D(Form("hncoll_%d", ic),      ";N_{coll};",         nBinsNcoll, 0, nBinsNcoll);
    hncoll_sel[ic]  = new TH1D(Form("hncoll_sel_%d", ic),  ";N_{coll};",         nBinsNcoll, 0, nBinsNcoll);
    hjetpt[ic]      = new TH1D(Form("hjetpt_%d", ic),      ";p_{T}^{jet} [GeV];",nPtJetBins, ptjetmin, ptjetmax);
    hjetpt_sel[ic]  = new TH1D(Form("hjetpt_sel_%d", ic),  ";p_{T}^{jet} [GeV];",nPtJetBins, ptjetmin, ptjetmax);
    hncoll[ic]    ->Sumw2();
    hncoll_sel[ic]->Sumw2();
    hjetpt[ic]    ->Sumw2();
    hjetpt_sel[ic]->Sumw2();
  }
  TH2D* h2jetptncollref      = new TH2D("h2jetncollref",     ";N_{coll};p_{T}^{jet} [GeV];",
                                        nBinsNcoll, 0, nBinsNcoll, nPtJetBins, ptjetmin, ptjetmax);
  TH2D* h2jetptncollref_sel  = new TH2D("h2jetncollref_sel", ";N_{coll};p_{T}^{jet} [GeV];",
                                        nBinsNcoll, 0, nBinsNcoll, nPtJetBins, ptjetmin, ptjetmax);
  hncollall          ->Sumw2();
  hncollall_sel      ->Sumw2();
  hjetptall          ->Sumw2();
  hjetptall_sel      ->Sumw2();
  hcent_qa           ->Sumw2();
  hcent_qa_sel       ->Sumw2();
  h2jetptncollref    ->Sumw2();
  h2jetptncollref_sel->Sumw2();

  Pythia pythia;
  pythia.readString("Beams:idA = 1000080160");
  pythia.readString("Beams:idB = 1000080160");
  pythia.readString(Form("Beams:eCM = %s", collisionenergy.c_str()));
  pythia.readString("Beams:frameType = 1");
  pythia.readString("Angantyr:CollisionModel = 2");
  pythia.readString("HeavyIon:SigFitErr = "
                    "0.02,0.02,0.1,0.05,0.05,0.0,0.1,0.0");
  pythia.readString("HeavyIon:SigFitDefPar = 2.15,17.24,0.33");
  pythia.readString("HeavyIon:SigFitNGen = 20");
  pythia.readString("Random:setSeed = on");
  pythia.readString(Form("Random:seed = %d", 100 + jobIndex));
  pythia.readString("Next:numberCount = 0");
  pythia.readString("Next:numberShowEvent = 0");
  pythia.readString("Next:numberShowInfo = 0");
  pythia.readString("Next:numberShowProcess = 0");
  pythia.readString("Init:showProcesses = off");
  pythia.readString("Init:showMultipartonInteractions = off");
  pythia.readString("Init:showChangedSettings = off");
  pythia.readString("Init:showChangedParticleData = off");

  if (!pythia.init()) return 1;

  TRandom3* rnd = new TRandom3();
  rnd->SetSeed(jobIndex);

  SlowJet slowJet(-1, 0.4, jetPtMinCut, jetEtaMaxCut, 2);

  long double countmultMB[nCent]     = {0};   // weighted, inclusive
  long double countmultMB_sel[nCent] = {0};   // weighted, selected
  long int    count          = 0;
  long int    count_sel      = 0;
  long int    count_jetevts  = 0;
  long int    count_jetevts_sel = 0;

  const Long64_t kProgressEvery = 1000;
  for (Long64_t iEvent = 0; iEvent < nEvent; ++iEvent) {
    if (iEvent > 0 && iEvent % kProgressEvery == 0) {
      std::cout << Form("[%lld / %lld] (%.1f%%) — kept inc %ld / sel %ld, jet-evts inc %ld / sel %ld",
                        iEvent, (Long64_t)nEvent,
                        100.0 * iEvent / (double)nEvent,
                        count, count_sel, count_jetevts, count_jetevts_sel)
                << std::endl;
    }
    if (!pythia.next()) continue;
    const double weight = pythia.info.weight();

    auto hiPtr = pythia.info.hiInfo;
    const int nColl = hiPtr->nCollND();
    if (nColl <= 0) continue;

    int particle_n  = 0;
    int particle_nf = 0;
    int particle_nb = 0;
    for (int j = 0; j < pythia.event.size(); ++j) {
      const auto& p = pythia.event[j];
      if (!p.isFinal()) continue;
      const float pt = p.pT();
      if (pt < 0.05) continue;
      const float eta = p.eta();
      if (std::fabs(eta) < etalow || std::fabs(eta) > etahigh) continue;
      if (p.isCharged()) {
        particle_n++;
        if (eta > 0) particle_nf++;
        else         particle_nb++;
      }
    }

    const double sig_t = (particle_n  == 0) ? kSigN0 : kSigPart * std::sqrt((double)particle_n);
    const double sig_f = (particle_nf == 0) ? kSigN0 : kSigPart * std::sqrt((double)particle_nf);
    const double sig_b = (particle_nb == 0) ? kSigN0 : kSigPart * std::sqrt((double)particle_nb);
    const double nparsmear   = rnd->Gaus((double)particle_n,  sig_t);
    const double nparsmear_f = rnd->Gaus((double)particle_nf, sig_f);
    const double nparsmear_b = rnd->Gaus((double)particle_nb, sig_b);

    const bool pass_trigger = (nparsmear_f > kFBCut && nparsmear_b > kFBCut);

    if (nparsmear < boundaries.front() || nparsmear >= boundaries.back()) {
      std::cerr << "WARNING: nparsmear=" << nparsmear
                << " outside boundary range [" << boundaries.front()
                << ", " << boundaries.back() << ") — discarding event\n";
      continue;
    }

    const int qbin = get_quantile_bin(nparsmear, boundaries);
    const int cent = (nCentBins - 1) - qbin;

    int centfillbin = -1;
    for (int ic = 0; ic < nCent; ++ic) {
      if (cent >= centbin[ic] && cent < centbin[ic + 1]) { centfillbin = ic; break; }
    }
    if (centfillbin < 0 || centfillbin >= nCent) continue;

    slowJet.analyze(pythia.event);

    // ---- inclusive fills ----
    hncollall->Fill(nColl, weight);
    hncoll[centfillbin]->Fill(nColl, weight);
    hcent_qa->Fill(cent + 0.5, weight);
    countmultMB[centfillbin] += weight;

    // ---- selected fills ----
    if (pass_trigger) {
      hncollall_sel->Fill(nColl, weight);
      hncoll_sel[centfillbin]->Fill(nColl, weight);
      hcent_qa_sel->Fill(cent + 0.5, weight);
      countmultMB_sel[centfillbin] += weight;
    }

    bool had_jet     = false;
    bool had_jet_sel = false;
    for (int ij = 0; ij < slowJet.sizeJet(); ++ij) {
      const float jetpt  = slowJet.pT(ij);
      const float jeteta = slowJet.p(ij).eta();
      if (std::fabs(jeteta) < jetEtaMaxCut && jetpt > jetPtMinCut) {
        hjetpt[centfillbin]->Fill(jetpt, weight);
        hjetptall->Fill(jetpt, weight);
        h2jetptncollref->Fill(nColl, jetpt, weight);
        had_jet = true;
        if (pass_trigger) {
          hjetpt_sel[centfillbin]->Fill(jetpt, weight);
          hjetptall_sel->Fill(jetpt, weight);
          h2jetptncollref_sel->Fill(nColl, jetpt, weight);
          had_jet_sel = true;
        }
      }
    }
    if (had_jet)     count_jetevts++;
    if (had_jet_sel) count_jetevts_sel++;
    count++;
    if (pass_trigger) count_sel++;
  }

  TH1D* hcountmb     = new TH1D("hcountmb",     ";;", nCent, 0, nCent);
  TH1D* hcountmb_sel = new TH1D("hcountmb_sel", ";;", nCent, 0, nCent);
  for (int ic = 0; ic < nCent; ++ic){
    hcountmb    ->SetBinContent(ic + 1, countmultMB[ic]);
    hcountmb_sel->SetBinContent(ic + 1, countmultMB_sel[ic]);
  }

  wf->cd();
  hncollall          ->Write();
  hncollall_sel      ->Write();
  hjetptall          ->Write();
  hjetptall_sel      ->Write();
  hcent_qa           ->Write();
  hcent_qa_sel       ->Write();
  for (int ic = 0; ic < nCent; ++ic) {
    hncoll[ic]    ->Write();
    hncoll_sel[ic]->Write();
    hjetpt[ic]    ->Write();
    hjetpt_sel[ic]->Write();
  }
  h2jetptncollref    ->Write();
  h2jetptncollref_sel->Write();
  hcountmb           ->Write();
  hcountmb_sel       ->Write();
  wf->Close();

  return 0;
}
