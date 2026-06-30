// run_macro_UEstudy.cc
// Underlying-event study under anti-kT R=0.4 jets in Angantyr O+O (or LHC) MB events.
// For each jet in |eta|<0.7 (NO high-pT cut) we record four UE estimates per centrality:
//   1) rho*A_jet  (area method; rho from kT R=0.4 + JetMedianBackgroundEstimator)
//   2) Perpendicular cone (two cones at same eta, phi +/- pi/2, R=0.4; average pT sum)
//   3) ICS (IterativeConstituentSubtractor; UE = pT_raw - pT_ICS for matched jet)
// Plus one per-event method:
//   4) Random cone (R=0.4, mid-rapidity), vetoed if within 2R of a jet with pT > 10 GeV
//
// Histograms are saved per centrality so per-method control plots can be made offline.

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
#include <cmath>
#include "headers.h"

#include "fastjet/PseudoJet.hh"
#include "fastjet/ClusterSequence.hh"
#include "fastjet/ClusterSequenceArea.hh"
#include "fastjet/Selector.hh"
#include "fastjet/tools/JetMedianBackgroundEstimator.hh"
#include "fastjet/contrib/IterativeConstituentSubtractor.hh"

namespace fj  = fastjet;
namespace fjc = fastjet::contrib;

static inline double dphi_pi(double a, double b) {
  double d = a - b;
  while (d >   M_PI) d -= 2.0 * M_PI;
  while (d <= -M_PI) d += 2.0 * M_PI;
  return d;
}

int main(int argc, char* argv[])
{
  if (argc < 4) {
    std::cerr << "Usage: " << argv[0] << " <job_index> <nEvent> <acctype RHIC|LHC>\n";
    return 1;
  }

  const int      jobIndex = atoi(argv[1]);
  const Long64_t nEvent   = atoi(argv[2]);
  const std::string acctype = argv[3];

  std::string collisionenergy;
  float etalow = -1, etahigh = -1;
  if (acctype == "RHIC") { collisionenergy = "200.";  etalow = 3.51; etahigh = 4.61; }
  else if (acctype == "LHC")  { collisionenergy = "5360."; etalow = 3.20; etahigh = 4.90; }
  else { std::cerr << "Bad acctype (use RHIC or LHC)\n"; return 1; }

  // ---- Jet / UE knobs ----
  const double jetR              = 0.4;
  const double jetEtaMax         = 0.7;     // signal-jet acceptance |eta|<0.7
  const double jetPtMinIncl      = 0.5;     // very low cut: accept UE-dominated jets too
  const double randVetoPtMin     = 10.0;    // veto random cones if near a real jet
  const double randVetoDR        = 2 * jetR;
  const int    nRandConePerEv    = 5;

  // ICS settings: ΔR_max sequence and α per iteration (Berta defaults for anti-kt R=0.4)
  const std::vector<double> ics_maxDist = {0.2, 0.1};
  const std::vector<double> ics_alpha   = {1.0, 1.0};

  // FastJet ghost area for clustering AND for ICS
  const double ghostMaxEta = 4.0;
  const double ghostArea   = 0.005;

  // ---- Centrality machinery (same as run_macro.cc) ----
  const int nCent = 5;
  const int centbin[nCent + 1] = {0, 20, 40, 60, 80, 100};
  const int    nCentBins = 100;
  const double kSigN0    = 0.15;
  const double kSigPart  = 0.16;
  const double kFBCut    = 0.5;
  const int    nBinsNcoll = 300;

  const std::string boundaryFile = "CentralityCalibration/Centrality_calib_nparcharged.txt";
  auto boundaries = load_boundaries(boundaryFile);
  if ((int)boundaries.size() != nCentBins + 1) {
    std::cerr << "ERROR: boundaries file " << boundaryFile
              << " has " << boundaries.size()
              << " entries; expected " << nCentBins + 1 << "\n";
    return 1;
  }

  const std::string outdir = Form("outputUEstudy%s", acctype.c_str());
  gSystem->mkdir(outdir.c_str(), kTRUE);
  gSystem->Exec(Form("mkdir -p %s", outdir.c_str()));

  TFile* wf = new TFile(Form("%s/out_job%d.root", outdir.c_str(), jobIndex), "RECREATE");
  if (!wf || wf->IsZombie()) { std::cerr << "ERROR: cannot open output file\n"; return 1; }

  // ---- Histograms (per centrality) ----
  TH1D* h_rho[nCent];
  TH1D* h_rhoSig[nCent];
  TH2D* h2_rho_vs_ncoll[nCent];

  TH2D* h2_ueRhoA_vs_jetpt[nCent];
  TH2D* h2_uePerp_vs_jetpt[nCent];
  TH2D* h2_ueICS_vs_jetpt [nCent];
  TH2D* h2_jetArea_vs_jetpt[nCent];

  TH1D* h_jetpt_raw [nCent];
  TH1D* h_jetpt_rhoA[nCent];
  TH1D* h_jetpt_ics [nCent];

  TH1D* h_randCone        [nCent];
  TH2D* h2_randCone_vs_ncoll[nCent];

  TH1D* h_ncoll[nCent];
  TH1D* h_ncollall = new TH1D("hncollall", ";N_{coll};", nBinsNcoll, 0, nBinsNcoll);

  for (int ic = 0; ic < nCent; ++ic) {
    h_rho      [ic] = new TH1D(Form("hrho_%d",        ic), ";#rho [GeV];",          400, 0, 20);
    h_rhoSig   [ic] = new TH1D(Form("hrhoSig_%d",     ic), ";#sigma_{#rho} [GeV];", 400, 0, 10);
    h2_rho_vs_ncoll[ic] = new TH2D(Form("h2rho_vs_ncoll_%d", ic),
        ";N_{coll};#rho [GeV]", nBinsNcoll, 0, nBinsNcoll, 400, 0, 20);

    h2_ueRhoA_vs_jetpt [ic] = new TH2D(Form("h2ueRhoA_vs_jetpt_%d", ic),
        ";p_{T}^{jet,raw} [GeV];#rho#cdotA_{jet} [GeV]",   200, 0, 100, 200, 0, 20);
    h2_uePerp_vs_jetpt [ic] = new TH2D(Form("h2uePerp_vs_jetpt_%d", ic),
        ";p_{T}^{jet,raw} [GeV];#LT#Sigma p_{T}#GT_{perp} [GeV]", 200, 0, 100, 200, 0, 20);
    h2_ueICS_vs_jetpt  [ic] = new TH2D(Form("h2ueICS_vs_jetpt_%d", ic),
        ";p_{T}^{jet,raw} [GeV];p_{T}^{raw}-p_{T}^{ICS} [GeV]", 200, 0, 100, 200, -5, 20);
    h2_jetArea_vs_jetpt[ic] = new TH2D(Form("h2jetArea_vs_jetpt_%d", ic),
        ";p_{T}^{jet,raw} [GeV];A_{jet}",                  200, 0, 100, 150, 0, 1.5);

    h_jetpt_raw [ic] = new TH1D(Form("hjetpt_raw_%d",  ic), ";p_{T}^{jet,raw}  [GeV];", 200, 0, 100);
    h_jetpt_rhoA[ic] = new TH1D(Form("hjetpt_rhoA_%d", ic), ";p_{T}^{jet,#rhoA} [GeV];", 200, 0, 100);
    h_jetpt_ics [ic] = new TH1D(Form("hjetpt_ics_%d",  ic), ";p_{T}^{jet,ICS}  [GeV];", 200, 0, 100);

    h_randCone[ic]   = new TH1D(Form("hrandCone_%d",   ic), ";#Sigma p_{T}^{rand cone} [GeV];", 200, 0, 30);
    h2_randCone_vs_ncoll[ic] = new TH2D(Form("h2randCone_vs_ncoll_%d", ic),
        ";N_{coll};#Sigma p_{T}^{rand cone}", nBinsNcoll, 0, nBinsNcoll, 200, 0, 30);

    h_ncoll[ic] = new TH1D(Form("hncoll_%d", ic), ";N_{coll};", nBinsNcoll, 0, nBinsNcoll);

    h_rho[ic]->Sumw2(); h_rhoSig[ic]->Sumw2(); h2_rho_vs_ncoll[ic]->Sumw2();
    h2_ueRhoA_vs_jetpt[ic]->Sumw2(); h2_uePerp_vs_jetpt[ic]->Sumw2();
    h2_ueICS_vs_jetpt[ic]->Sumw2();  h2_jetArea_vs_jetpt[ic]->Sumw2();
    h_jetpt_raw[ic]->Sumw2(); h_jetpt_rhoA[ic]->Sumw2(); h_jetpt_ics[ic]->Sumw2();
    h_randCone[ic]->Sumw2();  h2_randCone_vs_ncoll[ic]->Sumw2();
    h_ncoll[ic]->Sumw2();
  }
  h_ncollall->Sumw2();
  double countMB[nCent] = {0};

  // ---- Pythia / Angantyr setup (same as run_macro_MB.cc) ----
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

  // ---- FastJet definitions ----
  fj::JetDefinition jet_def   (fj::antikt_algorithm, jetR);
  fj::JetDefinition jet_def_kt(fj::kt_algorithm,     jetR);
  fj::GhostedAreaSpec ghost_spec(ghostMaxEta, 1, ghostArea);
  fj::AreaDefinition  area_def (fj::active_area_explicit_ghosts, ghost_spec);

  // ρ acceptance kept STRICTLY at the jet acceptance |η|<0.7. Median is computed
  // manually below: pre-filter kT jets to |η|<0.7, sort by pT/A, drop 2 hardest,
  // then take the median of pT/A over the survivors. ICS uses the same ρ via
  // set_scalar_background_density() per event.
  const double rhoEtaMax = jetEtaMax;

  fjc::IterativeConstituentSubtractor ics;
  ics.set_distance_type(fjc::ConstituentSubtractor::deltaR);
  ics.set_parameters(ics_maxDist, ics_alpha);
  ics.set_ghost_area(ghostArea);
  ics.set_max_eta(ghostMaxEta);
  ics.set_scalar_background_density(0.0, 0.0);
  ics.set_remove_particles_with_zero_pt_and_mass(true);
  ics.set_ghost_removal(true);
  ics.initialize();

  // ---- Event loop ----
  const Long64_t kProgressEvery = 500;
  for (Long64_t iEvent = 0; iEvent < nEvent; ++iEvent) {
    if (iEvent > 0 && iEvent % kProgressEvery == 0)
      std::cout << "[" << iEvent << " / " << nEvent << "] ("
                << 100.0 * iEvent / (double)nEvent << "%)" << std::endl;
    if (!pythia.next()) continue;

    auto hiPtr = pythia.info.hiInfo;
    const int nColl = hiPtr->nCollND();
    if (nColl <= 0) continue;
    const double weight = pythia.info.weight();

    // FastJet inputs + forward charged counts for centrality
    std::vector<fj::PseudoJet> particles;
    particles.reserve(2000);
    int particle_n = 0, particle_nf = 0, particle_nb = 0;
    for (int j = 0; j < pythia.event.size(); ++j) {
      const auto& p = pythia.event[j];
      if (!p.isFinal()) continue;
      const float pt = p.pT();
      if (pt < 0.05) continue;
      const float eta = p.eta();
      if (std::fabs(eta) < ghostMaxEta) {
        fj::PseudoJet pj(p.px(), p.py(), p.pz(), p.e());
        particles.push_back(pj);
      }
      if (std::fabs(eta) >= etalow && std::fabs(eta) <= etahigh && p.isCharged()) {
        particle_n++;
        if (eta > 0) particle_nf++;
        else         particle_nb++;
      }
    }

    // Centrality
    const double sig_t = (particle_n  == 0) ? kSigN0 : kSigPart * std::sqrt((double)particle_n);
    const double sig_f = (particle_nf == 0) ? kSigN0 : kSigPart * std::sqrt((double)particle_nf);
    const double sig_b = (particle_nb == 0) ? kSigN0 : kSigPart * std::sqrt((double)particle_nb);
    const double nparsmear   = rnd.Gaus((double)particle_n,  sig_t);
    const double nparsmear_f = rnd.Gaus((double)particle_nf, sig_f);
    const double nparsmear_b = rnd.Gaus((double)particle_nb, sig_b);
    (void)nparsmear_f; (void)nparsmear_b; (void)kFBCut;

    if (nparsmear < boundaries.front() || nparsmear >= boundaries.back()) continue;
    const int qbin = get_quantile_bin(nparsmear, boundaries);
    const int cent = (nCentBins - 1) - qbin;
    int ic = -1;
    for (int k = 0; k < nCent; ++k)
      if (cent >= centbin[k] && cent < centbin[k + 1]) { ic = k; break; }
    if (ic < 0) continue;

    countMB[ic] += weight;
    h_ncoll[ic]->Fill(nColl, weight);
    h_ncollall->Fill(nColl, weight);

    // Anti-kT signal jets with area
    fj::ClusterSequenceArea cs(particles, jet_def, area_def);
    auto signal_jets = fj::sorted_by_pt(cs.inclusive_jets(jetPtMinIncl));

    // ---- Event ρ: manual median over kT jets in |η|<rhoEtaMax, top 2 dropped ----
    fj::ClusterSequenceArea cs_kt(particles, jet_def_kt, area_def);
    auto kt_jets = cs_kt.inclusive_jets(0.0);
    std::vector<double> pT_over_A; pT_over_A.reserve(kt_jets.size());
    for (const auto& j : kt_jets) {
      if (std::fabs(j.eta()) >= rhoEtaMax) continue;
      const double a = j.area();
      if (a <= 0) continue;
      pT_over_A.push_back(j.pt() / a);
    }
    double rho = 0.0, sigma = 0.0;
    if (pT_over_A.size() > 2u) {
      std::sort(pT_over_A.begin(), pT_over_A.end(), std::greater<double>());
      pT_over_A.erase(pT_over_A.begin(), pT_over_A.begin() + 2);
      std::sort(pT_over_A.begin(), pT_over_A.end());
      const size_t n = pT_over_A.size();
      rho = (n % 2 == 0) ? 0.5 * (pT_over_A[n/2 - 1] + pT_over_A[n/2]) : pT_over_A[n/2];
      double s2 = 0; for (double v : pT_over_A) s2 += (v - rho) * (v - rho);
      sigma = std::sqrt(s2 / (double)n);
    }
    h_rho   [ic]->Fill(rho,   weight);
    h_rhoSig[ic]->Fill(sigma, weight);
    h2_rho_vs_ncoll[ic]->Fill(nColl, rho, weight);

    // ICS event subtraction — give it the same scalar ρ
    ics.set_scalar_background_density(rho, 0.0);
    auto subtracted = ics.subtract_event(particles);
    fj::ClusterSequence cs_ics(subtracted, jet_def);
    auto ics_jets = fj::sorted_by_pt(cs_ics.inclusive_jets(0.0));

    // Per-jet methods
    for (const auto& jet : signal_jets) {
      if (std::fabs(jet.eta()) >= jetEtaMax) continue;
      const double jpt   = jet.pt();
      const double jeta  = jet.eta();
      const double jphi  = jet.phi();
      const double jarea = jet.area();

      h2_jetArea_vs_jetpt[ic]->Fill(jpt, jarea, weight);
      h_jetpt_raw         [ic]->Fill(jpt, weight);

      // (1) ρ * A_jet
      const double ueRhoA = rho * jarea;
      h2_ueRhoA_vs_jetpt[ic]->Fill(jpt, ueRhoA, weight);
      h_jetpt_rhoA      [ic]->Fill(jpt - ueRhoA, weight);

      // (2) Perpendicular cones (avg of phi +/- pi/2)
      double sumPerp = 0;
      for (int sign : {+1, -1}) {
        const double phi_perp = jphi + sign * 0.5 * M_PI;
        for (const auto& p : particles) {
          const double dphi = dphi_pi(p.phi(), phi_perp);
          const double deta = p.eta() - jeta;
          if (dphi * dphi + deta * deta < jetR * jetR) sumPerp += p.pt();
        }
      }
      const double uePerp = 0.5 * sumPerp;
      h2_uePerp_vs_jetpt[ic]->Fill(jpt, uePerp, weight);

      // (3) ICS-matched jet
      double bestDR2 = 1e9;
      const fj::PseudoJet* bestMatch = nullptr;
      for (const auto& ij : ics_jets) {
        if (std::fabs(ij.eta()) >= jetEtaMax + 0.1) continue;
        const double dphi = dphi_pi(ij.phi(), jphi);
        const double deta = ij.eta() - jeta;
        const double dR2  = dphi * dphi + deta * deta;
        if (dR2 < bestDR2) { bestDR2 = dR2; bestMatch = &ij; }
      }
      if (bestMatch && bestDR2 < 0.1 * 0.1) {
        const double pt_ics = bestMatch->pt();
        h_jetpt_ics      [ic]->Fill(pt_ics,        weight);
        h2_ueICS_vs_jetpt[ic]->Fill(jpt, jpt - pt_ics, weight);
      }
    }

    // (4) Random cones (per event)
    for (int ir = 0; ir < nRandConePerEv; ++ir) {
      const double rc_eta = rnd.Uniform(-jetEtaMax, jetEtaMax);
      const double rc_phi = rnd.Uniform(0.0, 2.0 * M_PI);
      bool veto = false;
      for (const auto& jet : signal_jets) {
        if (jet.pt() < randVetoPtMin) continue;
        const double dphi = dphi_pi(jet.phi(), rc_phi);
        const double deta = jet.eta() - rc_eta;
        if (dphi * dphi + deta * deta < randVetoDR * randVetoDR) { veto = true; break; }
      }
      if (veto) continue;
      double sumRC = 0;
      for (const auto& p : particles) {
        const double dphi = dphi_pi(p.phi(), rc_phi);
        const double deta = p.eta() - rc_eta;
        if (dphi * dphi + deta * deta < jetR * jetR) sumRC += p.pt();
      }
      h_randCone           [ic]->Fill(sumRC,       weight);
      h2_randCone_vs_ncoll[ic]->Fill(nColl, sumRC, weight);
    }
  }

  // ---- Write ----
  wf->cd();
  TH1D* hcountmb = new TH1D("hcountmb", ";cent;sumW", nCent, 0, nCent);
  for (int ic = 0; ic < nCent; ++ic) hcountmb->SetBinContent(ic + 1, countMB[ic]);

  for (int ic = 0; ic < nCent; ++ic) {
    h_rho   [ic]->Write();
    h_rhoSig[ic]->Write();
    h2_rho_vs_ncoll[ic]->Write();

    h2_ueRhoA_vs_jetpt[ic]->Write();
    h2_uePerp_vs_jetpt[ic]->Write();
    h2_ueICS_vs_jetpt [ic]->Write();
    h2_jetArea_vs_jetpt[ic]->Write();

    h_jetpt_raw [ic]->Write();
    h_jetpt_rhoA[ic]->Write();
    h_jetpt_ics [ic]->Write();

    h_randCone           [ic]->Write();
    h2_randCone_vs_ncoll[ic]->Write();
    h_ncoll[ic]->Write();
  }
  h_ncollall->Write();
  hcountmb  ->Write();

  wf->Close();
  std::cout << "Done. nEvent=" << nEvent << "  job=" << jobIndex << "\n";
  return 0;
}
