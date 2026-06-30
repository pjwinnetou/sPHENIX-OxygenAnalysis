// test_b59vz_purity.C
// Computes purity/efficiency using backup_59's vz reweight histogram
// instead of our h_vz_ratio. Everything else identical to makeunfolding_pp.
// Usage: root -l -b -q 'test_b59vz_purity.C(true)'  (ptrecoweight1)
//        root -l -b -q 'test_b59vz_purity.C(false)' (ptrecoweight0)

#include <algorithm>
#include <cmath>
#include <iostream>
#include <vector>

#include "TF1.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TRandom3.h"
#include "TTree.h"

#include "../Headers/basicplotutils.h"
#include "unfolding_workflow_pp.h"

static const float  kMatchDR   = 0.3f;
static const int    kMCMaxJets = 300;
static const float  kEtaCutB59 = 0.7f;

namespace {
  TRandom3 gJetSmear(1234);

  double get_hist_w(TH1* h, double x) {
    if (!h) return 1.0;
    int bin = h->FindBin(x);
    if (bin < 1 || bin > h->GetNbinsX()) return 1.0;
    double y = h->GetBinContent(bin);
    return (y > 0.0) ? y : 1.0;
  }
  double get_fit_w(TF1* f, double x) {
    if (!f) return 1.0;
    double y = f->Eval(x);
    return (y > 0.0) ? y : 1.0;
  }
  float smear_pt(float pt) {
    double s = pt * (1.0 + gJetSmear.Gaus(0.0, kAdditionalJERSmear));
    return (s > 0.0) ? (float)s : 0.0f;
  }
  float dphi_wrap(float p1, float p2) {
    float d = p1 - p2;
    while (d >  M_PI) d -= 2.f*M_PI;
    while (d < -M_PI) d += 2.f*M_PI;
    return d;
  }
  float dR_nom(float e1, float p1, float e2, float p2, float vz) {
    float de = e1-e2, dp = dphi_wrap(p1,p2);
    if (vz > -990.f) return std::sqrt(de*de + dp*dp);
    de /= 3.f;
    return std::sqrt(de*de + dp*dp);
  }
}

struct Pair { int ir=-1, it=-1; float dr=999.f; };

void test_b59vz_purity(bool apply_reco_pt_reweight = true)
{
  // --- Load backup_59's vz reweight histogram ---
  TFile* fb59 = TFile::Open("b59_input_zvertexreweight.root", "READ");
  if (!fb59 || fb59->IsZombie()) {
    std::cerr << "Cannot open b59_input_zvertexreweight.root" << std::endl;
    return;
  }
  TH1* h_b59_vz_in = static_cast<TH1*>(fb59->Get("h_zvertex_reweight"));
  if (!h_b59_vz_in) {
    std::cerr << "Cannot find h_zvertex_reweight in b59 file" << std::endl;
    fb59->Close(); return;
  }
  TH1D* h_b59_vz = static_cast<TH1D*>(h_b59_vz_in->Clone("h_b59_vz"));
  h_b59_vz->SetDirectory(nullptr);
  fb59->Close();
  std::cout << "Loaded b59 vz reweight: " << h_b59_vz->GetNbinsX() << " bins ["
            << h_b59_vz->GetXaxis()->GetXmin() << ", " << h_b59_vz->GetXaxis()->GetXmax() << "]" << std::endl;

  // --- Load pt ratio (from our weights file, same as production) ---
  TF1* f_pt_ratio = nullptr;
  if (apply_reco_pt_reweight) {
    TFile* fw = TFile::Open(UnfoldingWorkflowPP::weights_file(apply_reco_pt_reweight), "READ");
    if (!fw || fw->IsZombie()) { std::cerr << "Cannot open weights file" << std::endl; return; }
    TF1* f = static_cast<TF1*>(fw->Get("f_pt_ratio_all_best"));
    if (!f) f = static_cast<TF1*>(fw->Get("f_pt_ratio_all_pol1"));
    if (!f) { std::cerr << "Missing pt ratio fit" << std::endl; fw->Close(); return; }
    f_pt_ratio = static_cast<TF1*>(f->Clone("f_pt_ratio_b59vz"));
    fw->Close();
  }

  // --- Load prior weights ---
  TFile* fprior = TFile::Open(UnfoldingWorkflowPP::option_root("baseline_prior_weights", apply_reco_pt_reweight).c_str(), "READ");
  if (!fprior || fprior->IsZombie()) { std::cerr << "Cannot open prior weights" << std::endl; return; }
  TH1D* h_prior_in = static_cast<TH1D*>(fprior->Get("h_prior_weight_all"));
  TF1*  f_prior_in = static_cast<TF1*>(fprior->Get("f_prior_weight_all_sigmoid"));
  TH1D* h_prior = h_prior_in ? static_cast<TH1D*>(h_prior_in->Clone("h_prior_b59vz")) : nullptr;
  TF1*  f_prior = f_prior_in ? static_cast<TF1*>(f_prior_in->Clone("f_prior_b59vz"))  : nullptr;
  if (h_prior) h_prior->SetDirectory(nullptr);
  fprior->Close();

  auto get_prior = [&](double pt) -> double {
    if (f_prior) { double v=f_prior->Eval(pt); return (v>1e-6)?v:1e-6; }
    if (h_prior) { int b=h_prior->FindBin(pt); double v=h_prior->GetBinContent(b); return (v>1e-6)?v:1.0; }
    return 1.0;
  };

  // --- Histograms (reco bins only for purity comparison) ---
  auto mkr = [](const char* n) {
    TH1D* h = new TH1D(n,"",n_ptbinjet_calib_jettrig_pp,ptbinjet_calib_jettrig_pp);
    h->Sumw2(); return h;
  };
  auto mkt = [](const char* n) {
    TH1D* h = new TH1D(n,"",n_ptbinjet_truth_pp,ptbinjet_truth_pp);
    h->Sumw2(); return h;
  };

  TH1D* h_reco_tot  = mkr("h_reco_total_b59vz");
  TH1D* h_reco_mat  = mkr("h_reco_matched_b59vz");
  TH1D* h_reco_sw2  = mkr("h_reco_sw2_b59vz");
  TH1D* h_truth_tot = mkt("h_truth_total_b59vz");
  TH1D* h_truth_mat = mkt("h_truth_matched_b59vz");
  TH1D* h_truth_sw2 = mkt("h_truth_sw2_b59vz");

  // --- Open MC tree ---
  TFile* fmc = TFile::Open(UnfoldingWorkflowPP::mc_tree_file(), "READ");
  if (!fmc || fmc->IsZombie()) { std::cerr << "Cannot open MC tree" << std::endl; return; }
  TTree* tree = static_cast<TTree*>(fmc->Get("tree"));
  if (!tree) { std::cerr << "No tree" << std::endl; fmc->Close(); return; }

  Float_t  mc_vz=0, mc_truthvz=0;
  Double_t mc_weight=1.0;
  Int_t    nJetsReco=0, nJetsTruth=0;
  Float_t  jet_reco_e[kMCMaxJets]={0}, jet_reco_pt[kMCMaxJets]={0};
  Float_t  jet_reco_pt_calib[kMCMaxJets]={0}, jet_reco_eta[kMCMaxJets]={0}, jet_reco_phi[kMCMaxJets]={0};
  Float_t  jet_truth_pt[kMCMaxJets]={0}, jet_truth_eta[kMCMaxJets]={0}, jet_truth_phi[kMCMaxJets]={0};

  tree->SetBranchStatus("*",0);
  tree->SetBranchStatus("vz",1);                tree->SetBranchAddress("vz",&mc_vz);
  tree->SetBranchStatus("truthvz",1);           tree->SetBranchAddress("truthvz",&mc_truthvz);
  tree->SetBranchStatus("weight",1);            tree->SetBranchAddress("weight",&mc_weight);
  tree->SetBranchStatus("nJetsReco",1);         tree->SetBranchAddress("nJetsReco",&nJetsReco);
  tree->SetBranchStatus("jet_reco_e",1);        tree->SetBranchAddress("jet_reco_e",jet_reco_e);
  tree->SetBranchStatus("jet_reco_pt",1);       tree->SetBranchAddress("jet_reco_pt",jet_reco_pt);
  tree->SetBranchStatus("jet_reco_pt_calib",1); tree->SetBranchAddress("jet_reco_pt_calib",jet_reco_pt_calib);
  tree->SetBranchStatus("jet_reco_eta",1);      tree->SetBranchAddress("jet_reco_eta",jet_reco_eta);
  tree->SetBranchStatus("jet_reco_phi",1);      tree->SetBranchAddress("jet_reco_phi",jet_reco_phi);
  tree->SetBranchStatus("nJetsTruth",1);        tree->SetBranchAddress("nJetsTruth",&nJetsTruth);
  tree->SetBranchStatus("jet_truth_pt",1);      tree->SetBranchAddress("jet_truth_pt",jet_truth_pt);
  tree->SetBranchStatus("jet_truth_eta",1);     tree->SetBranchAddress("jet_truth_eta",jet_truth_eta);
  tree->SetBranchStatus("jet_truth_phi",1);     tree->SetBranchAddress("jet_truth_phi",jet_truth_phi);

  const double reco_pt_lo  = ptbinjet_calib_jettrig_pp[0];
  const double reco_pt_hi  = ptbinjet_calib_jettrig_pp[n_ptbinjet_calib_jettrig_pp];
  const double truth_pt_lo = ptbinjet_truth_pp[0];
  const double truth_pt_hi = ptbinjet_truth_pp[n_ptbinjet_truth_pp];

  Float_t jet_reco_pt_smeared[kMCMaxJets]={0};
  const Long64_t nentries = tree->GetEntries();
  std::cout << "test_b59vz_purity: " << nentries << " entries" << std::endl;

  for (Long64_t i = 0; i < nentries; ++i) {
    tree->GetEntry(i);
    for (int j=0; j<nJetsReco && j<kMCMaxJets; ++j)
      jet_reco_pt_smeared[j] = smear_pt(jet_reco_pt_calib[j]);
    if (i%200000==0) std::cout << "  entry " << i << " / " << nentries << std::endl;

    // Use backup_59's vz histogram (keyed on truthvz)
    const double w_vz    = get_hist_w(h_b59_vz, (double)mc_truthvz);
    const double w_event = mc_weight * w_vz;
    if (w_event <= 0.0) continue;

    // truth_ok
    std::vector<int> truth_ok;
    truth_ok.reserve(nJetsTruth);
    for (int j=0; j<nJetsTruth && j<kMCMaxJets; ++j) {
      if (std::abs((double)jet_truth_eta[j]) >= (double)kEtaCutB59) continue;
      if (jet_truth_pt[j] < truth_pt_lo || jet_truth_pt[j] >= truth_pt_hi) continue;
      truth_ok.push_back(j);
      double tp = jet_truth_pt[j];
      double w  = w_event * get_prior(tp);
      h_truth_tot->Fill(tp, w);
      h_truth_sw2->Fill(tp, w*w);
    }

    if (nJetsReco == 0) continue;

    const float vz_for_etacut = (mc_vz < -990.f) ? 0.f : mc_vz;

    std::vector<int> reco_ok;
    reco_ok.reserve(nJetsReco);
    for (int j=0; j<nJetsReco && j<kMCMaxJets; ++j) {
      if (jet_reco_e[j] < 0.f) continue;
      if (std::abs((double)jet_reco_eta[j]) >= (double)kEtaCutB59) continue;
      if (check_bad_jet_eta(jet_reco_eta[j], vz_for_etacut, 0.4f)) continue;
      double pt_s = jet_reco_pt_smeared[j];
      if (pt_s < reco_pt_lo || pt_s >= reco_pt_hi) continue;
      reco_ok.push_back(j);
    }

    // Match
    std::vector<Pair> pairs;
    for (int ir : reco_ok)
      for (int it : truth_ok) {
        float dr = dR_nom(jet_reco_eta[ir],jet_reco_phi[ir],jet_truth_eta[it],jet_truth_phi[it],mc_vz);
        if (dr < kMatchDR) pairs.push_back({ir,it,dr});
      }
    std::sort(pairs.begin(),pairs.end(),[](const Pair& a,const Pair& b){return a.dr<b.dr;});

    std::vector<bool> ru(nJetsReco,false), tu(nJetsTruth,false);
    std::vector<Pair> sel;
    for (auto& p : pairs) {
      if (ru[p.ir]||tu[p.it]) continue;
      ru[p.ir]=tu[p.it]=true;
      sel.push_back(p);
    }

    // Matched reco
    for (auto& p : sel) {
      double rp = jet_reco_pt_smeared[p.ir];
      double tp = jet_truth_pt[p.it];
      double w_reco = apply_reco_pt_reweight ? get_fit_w(f_pt_ratio, rp) : 1.0;
      double w_r = w_event * w_reco;
      h_reco_tot->Fill(rp, w_r);
      h_reco_sw2->Fill(rp, w_r*w_r);
      h_reco_mat->Fill(rp, w_r);
      double w = w_event * get_prior(tp);
      h_truth_mat->Fill(tp, w);
    }

    // Unmatched reco
    for (int ir : reco_ok) {
      if (ru[ir]) continue;
      double rp = jet_reco_pt_smeared[ir];
      double w_reco = apply_reco_pt_reweight ? get_fit_w(f_pt_ratio, rp) : 1.0;
      double w_r = w_event * w_reco;
      h_reco_tot->Fill(rp, w_r);
      h_reco_sw2->Fill(rp, w_r*w_r);
    }
  }
  fmc->Close();

  // Compute and print purity
  std::cout << "\n=== PURITY (b59 vz reweight, ptrecoweight=" << apply_reco_pt_reweight << ") ===" << std::endl;
  std::cout << "Bin\t\tPurity" << std::endl;
  for (int ib=1; ib<=h_reco_tot->GetNbinsX(); ++ib) {
    double lo  = h_reco_tot->GetXaxis()->GetBinLowEdge(ib);
    double hi  = h_reco_tot->GetXaxis()->GetBinUpEdge(ib);
    double tot = h_reco_tot->GetBinContent(ib);
    double mat = h_reco_mat->GetBinContent(ib);
    double pur = (tot>0) ? mat/tot : 0;
    std::cout << lo << "-" << hi << "\t" << pur << std::endl;
  }

  std::cout << "\n=== EFFICIENCY (b59 vz reweight) ===" << std::endl;
  for (int ib=1; ib<=h_truth_tot->GetNbinsX(); ++ib) {
    double lo  = h_truth_tot->GetXaxis()->GetBinLowEdge(ib);
    double hi  = h_truth_tot->GetXaxis()->GetBinUpEdge(ib);
    double tot = h_truth_tot->GetBinContent(ib);
    double mat = h_truth_mat->GetBinContent(ib);
    double eff = (tot>0) ? mat/tot : 0;
    std::cout << lo << "-" << hi << "\t" << eff << std::endl;
  }

  // Save output
  const std::string tag = apply_reco_pt_reweight ? "ptrecoweight1" : "ptrecoweight0";
  const std::string outname = "test_b59vz_purity_" + tag + ".root";
  TFile* fout = TFile::Open(outname.c_str(), "RECREATE");
  h_reco_tot->Write(); h_reco_mat->Write(); h_reco_sw2->Write();
  h_truth_tot->Write(); h_truth_mat->Write(); h_truth_sw2->Write();
  fout->Close();
  std::cout << "Saved -> " << outname << std::endl;
}
