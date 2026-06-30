// Diagnostic version. Compare 4 weak-exclusion rho's + 2 hard-exclusion rho's.
//   rhoA  = |eta_kt|<0.7  drop 2 hardest                (= current macro)
//   rhoB  = |eta_kt|<1.1  drop 2 hardest
//   rhoC  = |eta_kt|<2.0  drop 2 hardest
//   rhoD  = |eta_kt|<2.0  drop N=4 hardest
//   rhoE  = HARD EXCLUSION |eta_kt|<0.7 : veto particles within R of any
//           anti-kT signal jet with pT>5 GeV, then take median of remaining kT
//           patches (no top-N drop needed)
//   rhoF  = HARD EXCLUSION |eta_kt|<2.0 : same veto, wider acceptance

#include "Pythia8/Pythia.h"
#include "Pythia8/HeavyIons.h"
using namespace Pythia8;

#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TProfile.h"
#include "TRandom3.h"
#include "TSystem.h"
#include <vector>
#include <fstream>
#include <iostream>
#include <cmath>
#include "headers.h"

#include "fastjet/PseudoJet.hh"
#include "fastjet/ClusterSequence.hh"
#include "fastjet/ClusterSequenceArea.hh"
#include "fastjet/Selector.hh"

namespace fj  = fastjet;

static inline double dphi_pi(double a, double b){double d=a-b; while(d>M_PI)d-=2*M_PI; while(d<=-M_PI)d+=2*M_PI; return d;}

// Compute (rho, sigma) by manual median over kT jets within |eta|<rhoEtaMax, dropping nDrop hardest.
static void compute_rho(const std::vector<fj::PseudoJet>& kt_jets,
                        double rhoEtaMax, int nDrop,
                        double& rho, double& sigma, int& nUsed)
{
    std::vector<double> v;
    v.reserve(kt_jets.size());
    for (const auto& j : kt_jets) {
        if (std::fabs(j.eta()) >= rhoEtaMax) continue;
        const double a = j.area();
        if (a <= 0) continue;
        v.push_back(j.pt() / a);
    }
    rho = 0; sigma = 0; nUsed = 0;
    if ((int)v.size() <= nDrop + 1) return;
    std::sort(v.begin(), v.end(), std::greater<double>());
    v.erase(v.begin(), v.begin() + nDrop);
    std::sort(v.begin(), v.end());
    const size_t n = v.size();
    rho = (n % 2 == 0) ? 0.5 * (v[n/2-1] + v[n/2]) : v[n/2];
    double s2 = 0; for (double x : v) s2 += (x - rho)*(x - rho);
    sigma = std::sqrt(s2 / (double)n);
    nUsed = (int)n;
}

int main(int argc, char* argv[])
{
    if (argc < 3) { std::cerr<<"Usage: "<<argv[0]<<" <job> <nEvent>\n"; return 1; }
    const int      jobIndex = atoi(argv[1]);
    const Long64_t nEvent   = atoi(argv[2]);

    const std::string collisionenergy = "200.";
    const float etalow = 3.51, etahigh = 4.61;

    const double jetR        = 0.4;
    const double jetEtaMax   = 0.7;
    const double jetPtMinIncl= 0.5;
    const double ghostMaxEta = 4.0;
    const double ghostArea   = 0.005;

    const int nCent = 5;
    const int centbin[nCent+1] = {0,20,40,60,80,100};
    const int    nCentBins = 100;
    const double kSigN0   = 0.15;
    const double kSigPart = 0.16;

    auto boundaries = load_boundaries("CentralityCalibration/Centrality_calib_nparcharged.txt");
    if ((int)boundaries.size() != nCentBins+1) { std::cerr<<"bad boundaries\n"; return 1; }

    gSystem->mkdir("outputUEstudyDBG", kTRUE);
    TFile* wf = new TFile(Form("outputUEstudyDBG/out_job%d.root", jobIndex), "RECREATE");

    // per-cent histograms  (0.5 GeV bins -> 200 bins over 0..100)
    const int    nB = 200;
    const double pTmax = 100;
    TH2D* h2_rhoA_vs_jpt[nCent];
    TH2D* h2_rhoB_vs_jpt[nCent];
    TH2D* h2_rhoC_vs_jpt[nCent];
    TH2D* h2_rhoD_vs_jpt[nCent];
    TH2D* h2_rhoE_vs_jpt[nCent];
    TH2D* h2_rhoF_vs_jpt[nCent];
    TH2D* h2_ueRhoA_vs_jpt[nCent];
    TH2D* h2_ueRhoC_vs_jpt[nCent];
    TH2D* h2_ueRhoE_vs_jpt[nCent];
    TProfile* p_rhoA_vs_jpt[nCent];
    TProfile* p_rhoB_vs_jpt[nCent];
    TProfile* p_rhoC_vs_jpt[nCent];
    TProfile* p_rhoD_vs_jpt[nCent];
    TProfile* p_rhoE_vs_jpt[nCent];
    TProfile* p_rhoF_vs_jpt[nCent];
    TProfile* p_nA_vs_jpt [nCent];
    TProfile* p_nC_vs_jpt [nCent];
    TProfile* p_nE_vs_jpt [nCent];
    TProfile* p_nF_vs_jpt [nCent];
    TH1D* h_nA[nCent];
    TH1D* h_nC[nCent];
    TH1D* h_nE[nCent];

    for (int ic = 0; ic < nCent; ++ic) {
        h2_rhoA_vs_jpt[ic] = new TH2D(Form("h2rhoA_vs_jpt_%d",ic),";p_{T}^{jet};#rho_{A}",nB,0,pTmax,400,0,20);
        h2_rhoB_vs_jpt[ic] = new TH2D(Form("h2rhoB_vs_jpt_%d",ic),";p_{T}^{jet};#rho_{B}",nB,0,pTmax,400,0,20);
        h2_rhoC_vs_jpt[ic] = new TH2D(Form("h2rhoC_vs_jpt_%d",ic),";p_{T}^{jet};#rho_{C}",nB,0,pTmax,400,0,20);
        h2_rhoD_vs_jpt[ic] = new TH2D(Form("h2rhoD_vs_jpt_%d",ic),";p_{T}^{jet};#rho_{D}",nB,0,pTmax,400,0,20);
        h2_rhoE_vs_jpt[ic] = new TH2D(Form("h2rhoE_vs_jpt_%d",ic),";p_{T}^{jet};#rho_{E}",nB,0,pTmax,400,0,20);
        h2_rhoF_vs_jpt[ic] = new TH2D(Form("h2rhoF_vs_jpt_%d",ic),";p_{T}^{jet};#rho_{F}",nB,0,pTmax,400,0,20);
        h2_ueRhoA_vs_jpt[ic] = new TH2D(Form("h2ueRhoA_vs_jpt_%d",ic),";p_{T}^{jet};#rho_{A}A_{jet}",nB,0,pTmax,400,0,20);
        h2_ueRhoC_vs_jpt[ic] = new TH2D(Form("h2ueRhoC_vs_jpt_%d",ic),";p_{T}^{jet};#rho_{C}A_{jet}",nB,0,pTmax,400,0,20);
        h2_ueRhoE_vs_jpt[ic] = new TH2D(Form("h2ueRhoE_vs_jpt_%d",ic),";p_{T}^{jet};#rho_{E}A_{jet}",nB,0,pTmax,400,0,20);
        p_rhoA_vs_jpt[ic]  = new TProfile(Form("prhoA_vs_jpt_%d",ic),";p_{T}^{jet};<#rho_{A}>",nB,0,pTmax);
        p_rhoB_vs_jpt[ic]  = new TProfile(Form("prhoB_vs_jpt_%d",ic),";p_{T}^{jet};<#rho_{B}>",nB,0,pTmax);
        p_rhoC_vs_jpt[ic]  = new TProfile(Form("prhoC_vs_jpt_%d",ic),";p_{T}^{jet};<#rho_{C}>",nB,0,pTmax);
        p_rhoD_vs_jpt[ic]  = new TProfile(Form("prhoD_vs_jpt_%d",ic),";p_{T}^{jet};<#rho_{D}>",nB,0,pTmax);
        p_rhoE_vs_jpt[ic]  = new TProfile(Form("prhoE_vs_jpt_%d",ic),";p_{T}^{jet};<#rho_{E}>",nB,0,pTmax);
        p_rhoF_vs_jpt[ic]  = new TProfile(Form("prhoF_vs_jpt_%d",ic),";p_{T}^{jet};<#rho_{F}>",nB,0,pTmax);
        p_nA_vs_jpt[ic]    = new TProfile(Form("pnA_vs_jpt_%d",ic),";p_{T}^{jet};<N kT patches A>",nB,0,pTmax);
        p_nC_vs_jpt[ic]    = new TProfile(Form("pnC_vs_jpt_%d",ic),";p_{T}^{jet};<N kT patches C>",nB,0,pTmax);
        p_nE_vs_jpt[ic]    = new TProfile(Form("pnE_vs_jpt_%d",ic),";p_{T}^{jet};<N kT patches E>",nB,0,pTmax);
        p_nF_vs_jpt[ic]    = new TProfile(Form("pnF_vs_jpt_%d",ic),";p_{T}^{jet};<N kT patches F>",nB,0,pTmax);
        h_nA[ic]           = new TH1D(Form("hnA_%d",ic),";N patches A",60,0,60);
        h_nC[ic]           = new TH1D(Form("hnC_%d",ic),";N patches C",60,0,60);
        h_nE[ic]           = new TH1D(Form("hnE_%d",ic),";N patches E",60,0,60);
    }
    TH1D* hcountmb = new TH1D("hcountmb",";cent;sumW",nCent,0,nCent);
    double countMB[nCent] = {0};

    Pythia pythia;
    pythia.readString("Beams:idA = 1000080160");
    pythia.readString("Beams:idB = 1000080160");
    pythia.readString(Form("Beams:eCM = %s", collisionenergy.c_str()));
    pythia.readString("Beams:frameType = 1");
    pythia.readString("Angantyr:CollisionModel = 2");
    pythia.readString("HeavyIon:SigFitErr = 0.02,0.02,0.1,0.05,0.05,0.0,0.1,0.0");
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

    TRandom3 rnd(jobIndex + 1000);

    fj::JetDefinition jet_def   (fj::antikt_algorithm, jetR);
    fj::JetDefinition jet_def_kt(fj::kt_algorithm,     jetR);
    fj::GhostedAreaSpec ghost_spec(ghostMaxEta, 1, ghostArea);
    fj::AreaDefinition  area_def (fj::active_area_explicit_ghosts, ghost_spec);

    const Long64_t kProgress = std::max((Long64_t)1, nEvent / 20);
    for (Long64_t iE = 0; iE < nEvent; ++iE) {
        if (iE>0 && iE%kProgress==0) std::cout<<"["<<iE<<"/"<<nEvent<<"]\n";
        if (!pythia.next()) continue;

        auto hiPtr = pythia.info.hiInfo;
        const int nColl = hiPtr->nCollND();
        if (nColl <= 0) continue;
        const double weight = pythia.info.weight();

        std::vector<fj::PseudoJet> particles;
        int particle_n=0, particle_nf=0, particle_nb=0;
        for (int j = 0; j < pythia.event.size(); ++j) {
            const auto& p = pythia.event[j];
            if (!p.isFinal()) continue;
            const float pt = p.pT();
            if (pt < 0.05) continue;
            const float eta = p.eta();
            if (std::fabs(eta) < ghostMaxEta) particles.emplace_back(p.px(),p.py(),p.pz(),p.e());
            if (std::fabs(eta)>=etalow && std::fabs(eta)<=etahigh && p.isCharged()) {
                particle_n++;
                if (eta>0) particle_nf++; else particle_nb++;
            }
        }

        const double sig_t = (particle_n==0) ? kSigN0 : kSigPart*std::sqrt((double)particle_n);
        const double nparsmear = rnd.Gaus((double)particle_n, sig_t);
        if (nparsmear < boundaries.front() || nparsmear >= boundaries.back()) continue;
        const int qbin = get_quantile_bin(nparsmear, boundaries);
        const int cent = (nCentBins-1) - qbin;
        int ic = -1;
        for (int k = 0; k < nCent; ++k) if (cent>=centbin[k] && cent<centbin[k+1]) { ic=k; break; }
        if (ic < 0) continue;

        countMB[ic] += weight;

        fj::ClusterSequenceArea cs(particles, jet_def, area_def);
        auto signal_jets = fj::sorted_by_pt(cs.inclusive_jets(jetPtMinIncl));

        fj::ClusterSequenceArea cs_kt(particles, jet_def_kt, area_def);
        auto kt_jets = cs_kt.inclusive_jets(0.0);

        double rhoA=0,sA=0; int nA=0;  compute_rho(kt_jets, 0.7, 2, rhoA, sA, nA);
        double rhoB=0,sB=0; int nB_=0; compute_rho(kt_jets, 1.1, 2, rhoB, sB, nB_);
        double rhoC=0,sC=0; int nC=0;  compute_rho(kt_jets, 2.0, 2, rhoC, sC, nC);
        double rhoD=0,sD=0; int nD=0;  compute_rho(kt_jets, 2.0, 4, rhoD, sD, nD);

        // HARD EXCLUSION: build a list of anti-kT signal jets with pT > 5 GeV
        // (any rapidity), then veto particles within R of any of them, re-cluster
        // with kT, take median over surviving patches.
        const double hardJetPtCut = 5.0;
        const double vetoR = jetR;
        std::vector<fj::PseudoJet> hard_jets;
        for (const auto& j : signal_jets) {
            if (j.pt() < hardJetPtCut) continue;
            if (std::fabs(j.eta()) >= 1.5) continue;  // limit to mid-rapidity
            hard_jets.push_back(j);
        }
        std::vector<fj::PseudoJet> particles_excl;
        particles_excl.reserve(particles.size());
        for (const auto& p : particles) {
            bool veto = false;
            for (const auto& hj : hard_jets) {
                const double dphi = dphi_pi(p.phi(), hj.phi());
                const double deta = p.eta() - hj.eta();
                if (dphi*dphi + deta*deta < vetoR*vetoR) { veto = true; break; }
            }
            if (!veto) particles_excl.push_back(p);
        }
        // re-cluster the surviving particles with kT
        fj::ClusterSequenceArea cs_kt_excl(particles_excl, jet_def_kt, area_def);
        auto kt_jets_excl = cs_kt_excl.inclusive_jets(0.0);
        // For hard exclusion ρ we don't drop any patches (hard process is gone).
        double rhoE=0,sE=0; int nE=0;  compute_rho(kt_jets_excl, 0.7, 0, rhoE, sE, nE);
        double rhoF=0,sF=0; int nF=0;  compute_rho(kt_jets_excl, 2.0, 0, rhoF, sF, nF);

        h_nA[ic]->Fill(nA, weight);
        h_nC[ic]->Fill(nC, weight);
        h_nE[ic]->Fill(nE, weight);

        // per-jet entries vs that jet's pT (matches the published plot's binning)
        for (const auto& jet : signal_jets) {
            if (std::fabs(jet.eta()) >= jetEtaMax) continue;
            const double jpt = jet.pt();
            const double jar = jet.area();
            h2_rhoA_vs_jpt[ic]->Fill(jpt, rhoA, weight);
            h2_rhoB_vs_jpt[ic]->Fill(jpt, rhoB, weight);
            h2_rhoC_vs_jpt[ic]->Fill(jpt, rhoC, weight);
            h2_rhoD_vs_jpt[ic]->Fill(jpt, rhoD, weight);
            h2_rhoE_vs_jpt[ic]->Fill(jpt, rhoE, weight);
            h2_rhoF_vs_jpt[ic]->Fill(jpt, rhoF, weight);
            h2_ueRhoA_vs_jpt[ic]->Fill(jpt, rhoA*jar, weight);
            h2_ueRhoC_vs_jpt[ic]->Fill(jpt, rhoC*jar, weight);
            h2_ueRhoE_vs_jpt[ic]->Fill(jpt, rhoE*jar, weight);
            p_rhoA_vs_jpt[ic]->Fill(jpt, rhoA, weight);
            p_rhoB_vs_jpt[ic]->Fill(jpt, rhoB, weight);
            p_rhoC_vs_jpt[ic]->Fill(jpt, rhoC, weight);
            p_rhoD_vs_jpt[ic]->Fill(jpt, rhoD, weight);
            p_rhoE_vs_jpt[ic]->Fill(jpt, rhoE, weight);
            p_rhoF_vs_jpt[ic]->Fill(jpt, rhoF, weight);
            p_nA_vs_jpt [ic]->Fill(jpt, nA,   weight);
            p_nC_vs_jpt [ic]->Fill(jpt, nC,   weight);
            p_nE_vs_jpt [ic]->Fill(jpt, nE,   weight);
            p_nF_vs_jpt [ic]->Fill(jpt, nF,   weight);
        }
    }

    wf->cd();
    for (int ic = 0; ic < nCent; ++ic) hcountmb->SetBinContent(ic+1, countMB[ic]);
    for (int ic = 0; ic < nCent; ++ic) {
        h2_rhoA_vs_jpt[ic]->Write(); h2_rhoB_vs_jpt[ic]->Write();
        h2_rhoC_vs_jpt[ic]->Write(); h2_rhoD_vs_jpt[ic]->Write();
        h2_rhoE_vs_jpt[ic]->Write(); h2_rhoF_vs_jpt[ic]->Write();
        h2_ueRhoA_vs_jpt[ic]->Write(); h2_ueRhoC_vs_jpt[ic]->Write();
        h2_ueRhoE_vs_jpt[ic]->Write();
        p_rhoA_vs_jpt[ic]->Write(); p_rhoB_vs_jpt[ic]->Write();
        p_rhoC_vs_jpt[ic]->Write(); p_rhoD_vs_jpt[ic]->Write();
        p_rhoE_vs_jpt[ic]->Write(); p_rhoF_vs_jpt[ic]->Write();
        p_nA_vs_jpt[ic]->Write();   p_nC_vs_jpt[ic]->Write();
        p_nE_vs_jpt[ic]->Write();   p_nF_vs_jpt[ic]->Write();
        h_nA[ic]->Write(); h_nC[ic]->Write(); h_nE[ic]->Write();
    }
    hcountmb->Write();
    wf->Close();
    std::cout<<"Done. n="<<nEvent<<"\n";
    return 0;
}
