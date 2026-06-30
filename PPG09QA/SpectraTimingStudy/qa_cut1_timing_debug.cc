#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TLegend.h>
#include <TMath.h>
#include <TPad.h>
#include <TStyle.h>
#include <TTree.h>

#include <cmath>
#include <iostream>
#include <utility>

using namespace std;

namespace {

static const int kMaxJets = 2048;

float wrapped_dphi(const float phi1, const float phi2)
{
  float dphi = std::abs(phi1 - phi2);
  if (dphi > TMath::Pi()) dphi = 2 * TMath::Pi() - dphi;
  return dphi;
}

bool passes_shifted_time_cut(const float jet_t)
{
  return std::fabs(jet_t + 2) < 6;
}

pair<int, int> find_leading_subleading_by_et(const int jet_n, const float jet_et[])
{
  int lead = -1;
  int sub = -1;

  for (int i = 0; i < jet_n; ++i) {
    if (lead < 0 || jet_et[i] > jet_et[lead]) {
      sub = lead;
      lead = i;
    } else if (sub < 0 || jet_et[i] > jet_et[sub]) {
      sub = i;
    }
  }

  return {lead, sub};
}

}  // namespace

void qa_cut1_timing_debug(const char* input_name = "outree_skim_trigger22_merged.root",
                          const char* output_pdf = "qa_cut1_timing_debug.pdf",
                          double lead_pt_min = 30.0,
                          double lead_pt_max = 40.0,
                          int sample_mod = 100,
                          Long64_t max_sampled_events = 100000)
{
  TFile* fin = TFile::Open(input_name, "READ");
  if (!fin || fin->IsZombie()) {
    cerr << "ERROR: cannot open input file " << input_name << endl;
    return;
  }

  TTree* tree = static_cast<TTree*>(fin->Get("jet_tree"));
  if (!tree) {
    cerr << "ERROR: cannot find jet_tree in " << input_name << endl;
    fin->Close();
    return;
  }

  Int_t jet_n = 0;
  Float_t jet_et[kMaxJets] = {0};
  Float_t jet_pt[kMaxJets] = {0};
  Float_t jet_t[kMaxJets] = {0};
  Float_t jet_eta[kMaxJets] = {0};
  Float_t jet_phi[kMaxJets] = {0};

  tree->SetBranchStatus("*", 0);
  tree->SetBranchStatus("jet_n", 1);
  tree->SetBranchStatus("jet_et", 1);
  tree->SetBranchStatus("jet_pt", 1);
  tree->SetBranchStatus("jet_t", 1);
  tree->SetBranchStatus("jet_eta", 1);
  tree->SetBranchStatus("jet_phi", 1);

  tree->SetBranchAddress("jet_n", &jet_n);
  tree->SetBranchAddress("jet_et", jet_et);
  tree->SetBranchAddress("jet_pt", jet_pt);
  tree->SetBranchAddress("jet_t", jet_t);
  tree->SetBranchAddress("jet_eta", jet_eta);
  tree->SetBranchAddress("jet_phi", jet_phi);

  TH1D* h_lead_t = new TH1D("h_lead_t", ";leading jet t;Events", 80, -20.0, 20.0);
  TH1D* h_lead_t_shifted = new TH1D("h_lead_t_shifted", ";leading jet t + 2;Events", 80, -20.0, 20.0);
  TH1D* h_delta_t = new TH1D("h_delta_t", ";leading jet t - subleading jet t;Events", 80, -10.0, 10.0);
  TH1D* h_lead_pt = new TH1D("h_lead_pt", ";leading jet p_{T} [GeV];Events", 50, 0.0, 100.0);

  const Long64_t nentries = tree->GetEntries();
  Long64_t n_sampled = 0;
  Long64_t n_pass_cut1 = 0;
  Long64_t n_in_pt_window = 0;

  for (Long64_t ievt = 0; ievt < nentries; ++ievt) {
    if (sample_mod > 1 && (ievt % sample_mod) != 0) continue;
    ++n_sampled;
    if (max_sampled_events > 0 && n_sampled > max_sampled_events) break;

    tree->GetEntry(ievt);
    if (jet_n < 0 || jet_n > kMaxJets) continue;

    const pair<int, int> leading_pair = find_leading_subleading_by_et(jet_n, jet_et);
    const int lead_idx = leading_pair.first;
    const int sub_idx = leading_pair.second;
    if (lead_idx < 0 || sub_idx < 0) continue;

    int n_jets_et_gt5 = 0;
    for (int i = 0; i < jet_n; ++i) {
      if (jet_et[i] > 5) ++n_jets_et_gt5;
    }
    if (n_jets_et_gt5 >= 10) continue;
    if (!passes_shifted_time_cut(jet_t[lead_idx])) continue;
    if (std::abs(jet_t[lead_idx] - jet_t[sub_idx]) >= 3) continue;
    if (wrapped_dphi(jet_phi[lead_idx], jet_phi[sub_idx]) < 3 * TMath::Pi() / 4) continue;
    if (jet_et[lead_idx] <= 0 || jet_et[sub_idx] / jet_et[lead_idx] < 0.3) continue;

    ++n_pass_cut1;
    h_lead_pt->Fill(jet_pt[lead_idx]);

    if (jet_pt[lead_idx] < lead_pt_min || jet_pt[lead_idx] >= lead_pt_max) continue;

    ++n_in_pt_window;
    h_lead_t->Fill(jet_t[lead_idx]);
    h_lead_t_shifted->Fill(jet_t[lead_idx] + 2);
    h_delta_t->Fill(jet_t[lead_idx] - jet_t[sub_idx]);
  }

  gStyle->SetOptStat(0);

  h_lead_t->SetLineColor(kBlack);
  h_lead_t->SetMarkerColor(kBlack);
  h_lead_t->SetMarkerStyle(20);
  h_lead_t->SetLineWidth(2);

  h_lead_t_shifted->SetLineColor(kBlue + 1);
  h_lead_t_shifted->SetMarkerColor(kBlue + 1);
  h_lead_t_shifted->SetMarkerStyle(21);
  h_lead_t_shifted->SetLineWidth(2);

  h_delta_t->SetLineColor(kRed + 1);
  h_delta_t->SetMarkerColor(kRed + 1);
  h_delta_t->SetMarkerStyle(20);
  h_delta_t->SetLineWidth(2);

  h_lead_pt->SetLineColor(kGreen + 2);
  h_lead_pt->SetMarkerColor(kGreen + 2);
  h_lead_pt->SetMarkerStyle(20);
  h_lead_pt->SetLineWidth(2);

  TCanvas* c = new TCanvas("c_qa_cut1_timing_debug", "", 900, 800);
  c->Divide(2, 2);

  c->cd(1);
  h_lead_t->Draw("E1");

  c->cd(2);
  h_lead_t_shifted->Draw("E1");

  c->cd(3);
  h_delta_t->Draw("E1");

  c->cd(4);
  h_lead_pt->Draw("E1");

  c->SaveAs(output_pdf);

  cout << "Sampled events: " << n_sampled << " out of " << nentries << endl;
  cout << "Sampled events passing Cut1: " << n_pass_cut1 << endl;
  cout << "Sampled events passing Cut1 with leading jet pT in ["
       << lead_pt_min << ", " << lead_pt_max << "): " << n_in_pt_window << endl;
  cout << "Wrote QA PDF to " << output_pdf << endl;

  delete c;
  delete h_lead_t;
  delete h_lead_t_shifted;
  delete h_delta_t;
  delete h_lead_pt;
  fin->Close();
}
