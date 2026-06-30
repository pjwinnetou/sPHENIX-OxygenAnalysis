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
              << " <job_index> <nEvent> <acctype RHIC|LHC> [highPtCut GeV, default 40]\n";
    return 1;
  }

  const float kDefaultHighPtCut = 30;

  const int         jobIndex  = atoi(argv[1]);
  const Long64_t    nEvent    = atoi(argv[2]);
  const std::string acctype   = argv[3];
  const float       highPtCut = (argc >= 5) ? atof(argv[4]) : kDefaultHighPtCut;

  if (argc < 5) {
    std::cout << "[info] highPtCut not provided, using default "
              << highPtCut << " GeV\n";
  }

  std::string collisionenergy;
  float etalow = -1, etahigh = -1;
  float jetEtaMaxCut = -1;

  if (acctype == "RHIC") {
    collisionenergy = "200.";
    etalow = 3.51;  etahigh = 4.61;
    jetEtaMaxCut = 0.7;
  } else if (acctype == "LHC") {
    collisionenergy = "5360.";
    etalow = 3.2;   etahigh = 4.9;
    jetEtaMaxCut = 2.1;
  } else {
    std::cerr << "Collision type error. Use RHIC or LHC\n";
    return 1;
  }

  const int nCent = 5;
  const int centbin[nCent + 1] = {0, 20, 40, 60, 80, 100};

  const int    nCentBins = 100;
  const double kSigN0    = 0.15;
  const double kSigPart  = 0.16;
  const double kFBCut    = 0.5;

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

  const std::string outdir = Form("output%s_highpt", acctype.c_str());
  gSystem->mkdir(outdir.c_str(), kTRUE);                      // recursive (mkdir -p)
  gSystem->Exec(Form("mkdir -p %s", outdir.c_str()));         // belt-and-braces
  if (gSystem->AccessPathName(outdir.c_str())) {
    std::cerr << "ERROR: could not create output directory " << outdir << "\n";
    return 1;
  }

  TFile* wf = new TFile(Form("%s/out_job%d.root",
                             outdir.c_str(), jobIndex), "RECREATE");
  if (!wf || wf->IsZombie()) {
    std::cerr << "ERROR: could not open output file in " << outdir << "\n";
    return 1;
  }

  TH1D* hjetptall      = new TH1D("hjetptall",      ";p_{T}^{jet} [GeV];",nPtJetBins, ptjetmin, ptjetmax);
  TH1D* hjetptall_sel  = new TH1D("hjetptall_sel",  ";p_{T}^{jet} [GeV];",nPtJetBins, ptjetmin, ptjetmax);
  TH1D* hjetpt[nCent];
  TH1D* hjetpt_sel[nCent];
  for (int ic = 0; ic < nCent; ++ic) {
    hjetpt[ic]      = new TH1D(Form("hjetpt_%d", ic),      ";p_{T}^{jet} [GeV];",nPtJetBins, ptjetmin, ptjetmax);
    hjetpt_sel[ic]  = new TH1D(Form("hjetpt_sel_%d", ic),  ";p_{T}^{jet} [GeV];",nPtJetBins, ptjetmin, ptjetmax);
    hjetpt[ic]    ->Sumw2();
    hjetpt_sel[ic]->Sumw2();
  }
  TH2D* h2jetptncollref      = new TH2D("h2jetncollref",     ";N_{coll};p_{T}^{jet} [GeV];",
                                        nBinsNcoll, 0, nBinsNcoll, nPtJetBins, ptjetmin, ptjetmax);
  TH2D* h2jetptncollref_sel  = new TH2D("h2jetncollref_sel", ";N_{coll};p_{T}^{jet} [GeV];",
                                        nBinsNcoll, 0, nBinsNcoll, nPtJetBins, ptjetmin, ptjetmax);
  hjetptall          ->Sumw2();
  hjetptall_sel      ->Sumw2();
  h2jetptncollref    ->Sumw2();
  h2jetptncollref_sel->Sumw2();

  TH1D* hattempted = new TH1D("hattempted",
      ";;attempted MB events with nColl>0",
      2, 0, 2);
  hattempted->GetXaxis()->SetBinLabel(1, "sumW");
  hattempted->GetXaxis()->SetBinLabel(2, "count");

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

  // SlowJet min pT = highPtCut: any jet that survives clustering already
  // passes the event-level selection criterion.
  SlowJet slowJet(-1, 0.4, highPtCut, jetEtaMaxCut, 2);

  long double sumWAttempted  = 0;
  long long   countAttempted = 0;
  long long   countKept      = 0;

  const Long64_t kProgressEvery = 1000;
  for (Long64_t iEvent = 0; iEvent < nEvent; ++iEvent) {
    if (iEvent > 0 && iEvent % kProgressEvery == 0) {
      std::cout << Form("[%lld / %lld] (%.1f%%) — attempted %lld, kept %lld",
                        iEvent, (Long64_t)nEvent,
                        100.0 * iEvent / (double)nEvent,
                        countAttempted, countKept)
                << std::endl;
    }
    if (!pythia.next()) continue;

    auto hiPtr = pythia.info.hiInfo;
    const int nColl = hiPtr->nCollND();
    if (nColl <= 0) continue;

    const double weight = pythia.info.weight();

    countAttempted++;
    sumWAttempted += weight;

    slowJet.analyze(pythia.event);
    if (slowJet.sizeJet() == 0) continue;

    // Still need the |eta| check (SlowJet's etaMax filters constituents,
    // not output jet axes).
    bool hasHighPtJet = false;
    for (int ij = 0; ij < slowJet.sizeJet(); ++ij) {
      if (std::fabs(slowJet.p(ij).eta()) < jetEtaMaxCut) {
        hasHighPtJet = true;
        break;
      }
    }
    if (!hasHighPtJet) continue;

    // Centrality machinery (unchanged from run_macro.cc)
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

    countKept++;

    // Fills: every jet in slowJet is already above highPtCut.
    for (int ij = 0; ij < slowJet.sizeJet(); ++ij) {
      const float jetpt  = slowJet.pT(ij);
      const float jeteta = slowJet.p(ij).eta();
      if (std::fabs(jeteta) < jetEtaMaxCut && jetpt > highPtCut) {
        hjetpt[centfillbin]->Fill(jetpt, weight);
        hjetptall->Fill(jetpt, weight);
        h2jetptncollref->Fill(nColl, jetpt, weight);
        if (pass_trigger) {
          hjetpt_sel[centfillbin]->Fill(jetpt, weight);
          hjetptall_sel->Fill(jetpt, weight);
          h2jetptncollref_sel->Fill(nColl, jetpt, weight);
        }
      }
    }
  }

  hattempted->SetBinContent(1, (double)sumWAttempted);
  hattempted->SetBinContent(2, (double)countAttempted);

  std::cout << "Final: attempted=" << countAttempted
            << "  kept=" << countKept
            << "  sumW=" << (double)sumWAttempted
            << "  highPtCut=" << highPtCut << " GeV\n";

  wf->cd();
  hjetptall          ->Write();
  hjetptall_sel      ->Write();
  for (int ic = 0; ic < nCent; ++ic) {
    hjetpt[ic]    ->Write();
    hjetpt_sel[ic]->Write();
  }
  h2jetptncollref    ->Write();
  h2jetptncollref_sel->Write();
  hattempted         ->Write();

  wf->Close();

  return 0;
}
