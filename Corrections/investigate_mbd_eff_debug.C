#include <iostream>
#include <vector>
#include <cmath>

#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"

namespace {
  constexpr int kMaxJets = 300;
  constexpr int kNPtBins = 100;
  constexpr double kPtMin = 0.0;
  constexpr double kPtMax = 100.0;
  constexpr double kPtBinWidth = (kPtMax - kPtMin) / kNPtBins;

  inline bool pass_mbd(float vz, short nhN, short nhS) {
    return vz > -990 && nhN > 0 && nhS > 0;
  }

  inline bool pass_jet(float eta, float dt) {
    return std::abs(eta) < 0.7 && std::abs(dt) < 8.0;
  }

  inline int pt_bin(double pt) {
    if(pt < kPtMin || pt >= kPtMax) return -1;
    const int b = static_cast<int>((pt - kPtMin) / kPtBinWidth);
    return (b >= 0 && b < kNPtBins) ? b : -1;
  }
}

void investigate_mbd_eff_debug(const char* infile = "Skimmer/outree_skimjet_data_for_trigger_jet12_merged.root",
                               const char* outroot = "mbd_eff_debug.root")
{
  TFile *f = TFile::Open(infile, "READ");
  if(!f || f->IsZombie()){
    std::cerr << "Failed to open " << infile << std::endl;
    return;
  }

  TTree *t = static_cast<TTree*>(f->Get("tree"));
  if(!t){
    std::cerr << "Failed to get tree from " << infile << std::endl;
    f->Close();
    return;
  }

  t->SetBranchStatus("*", 0);
  t->SetBranchStatus("vz", 1);
  t->SetBranchStatus("mbd_nhits_north", 1);
  t->SetBranchStatus("mbd_nhits_south", 1);
  t->SetBranchStatus("leading_subjet_e", 1);
  t->SetBranchStatus("leading_subjet_pt", 1);
  t->SetBranchStatus("leading_subjet_eta", 1);
  t->SetBranchStatus("leading_subjet_mbd_time", 1);
  t->SetBranchStatus("nJetsSub", 1);
  t->SetBranchStatus("jet_sub_e", 1);
  t->SetBranchStatus("jet_sub_pt", 1);
  t->SetBranchStatus("jet_sub_eta", 1);
  t->SetBranchStatus("jet_sub_mbd_time", 1);

  Float_t vz = 0;
  Short_t mbd_nhits_north = 0, mbd_nhits_south = 0, nJetsSub = 0;
  Float_t leading_subjet_e = 0, leading_subjet_pt = 0, leading_subjet_eta = 0, leading_subjet_mbd_time = 0;
  Float_t jet_sub_e[kMaxJets], jet_sub_pt[kMaxJets], jet_sub_eta[kMaxJets], jet_sub_mbd_time[kMaxJets];

  t->SetBranchAddress("vz", &vz);
  t->SetBranchAddress("mbd_nhits_north", &mbd_nhits_north);
  t->SetBranchAddress("mbd_nhits_south", &mbd_nhits_south);
  t->SetBranchAddress("leading_subjet_e", &leading_subjet_e);
  t->SetBranchAddress("leading_subjet_pt", &leading_subjet_pt);
  t->SetBranchAddress("leading_subjet_eta", &leading_subjet_eta);
  t->SetBranchAddress("leading_subjet_mbd_time", &leading_subjet_mbd_time);
  t->SetBranchAddress("nJetsSub", &nJetsSub);
  t->SetBranchAddress("jet_sub_e", jet_sub_e);
  t->SetBranchAddress("jet_sub_pt", jet_sub_pt);
  t->SetBranchAddress("jet_sub_eta", jet_sub_eta);
  t->SetBranchAddress("jet_sub_mbd_time", jet_sub_mbd_time);

  TH1D *h_all_den = new TH1D("h_all_den", ";subjet p_{T} [GeV];Jets", kNPtBins, kPtMin, kPtMax);
  TH1D *h_all_num = new TH1D("h_all_num", ";subjet p_{T} [GeV];Jets", kNPtBins, kPtMin, kPtMax);
  TH1D *h_leadpt_den = new TH1D("h_leadpt_den", ";leading accepted subjet p_{T} [GeV];Events", kNPtBins, kPtMin, kPtMax);
  TH1D *h_leadpt_num = new TH1D("h_leadpt_num", ";leading accepted subjet p_{T} [GeV];Events", kNPtBins, kPtMin, kPtMax);
  TH1D *h_unique_den = new TH1D("h_unique_den", ";subjet p_{T} [GeV];Jets", kNPtBins, kPtMin, kPtMax);
  TH1D *h_unique_num = new TH1D("h_unique_num", ";subjet p_{T} [GeV];Jets", kNPtBins, kPtMin, kPtMax);
  TH1D *h_nonlead_den = new TH1D("h_nonlead_den", ";subjet p_{T} [GeV];Jets", kNPtBins, kPtMin, kPtMax);
  TH1D *h_nonlead_num = new TH1D("h_nonlead_num", ";subjet p_{T} [GeV];Jets", kNPtBins, kPtMin, kPtMax);
  TH1D *h_samebin_count = new TH1D("h_samebin_count", ";subjet p_{T} [GeV];Average jets in same p_{T} bin per contributing event", kNPtBins, kPtMin, kPtMax);
  TH1D *h_allE_den = new TH1D("h_allE_den", ";subjet E [GeV];Jets", kNPtBins, kPtMin, kPtMax);
  TH1D *h_allE_num = new TH1D("h_allE_num", ";subjet E [GeV];Jets", kNPtBins, kPtMin, kPtMax);
  TH1D *h_leadE_den = new TH1D("h_leadE_den", ";leading accepted subjet E [GeV];Events", kNPtBins, kPtMin, kPtMax);
  TH1D *h_leadE_num = new TH1D("h_leadE_num", ";leading accepted subjet E [GeV];Events", kNPtBins, kPtMin, kPtMax);
  TH1D *h_nonleadE_den = new TH1D("h_nonleadE_den", ";subjet E [GeV];Jets", kNPtBins, kPtMin, kPtMax);
  TH1D *h_nonleadE_num = new TH1D("h_nonleadE_num", ";subjet E [GeV];Jets", kNPtBins, kPtMin, kPtMax);
  TH1D *h_samebinE_count = new TH1D("h_samebinE_count", ";subjet E [GeV];Average jets in same E bin per contributing event", kNPtBins, kPtMin, kPtMax);

  std::vector<double> sum_samebin(kNPtBins, 0.0);
  std::vector<double> n_events_with_bin(kNPtBins, 0.0);
  std::vector<double> sum_samebinE(kNPtBins, 0.0);
  std::vector<double> n_events_with_binE(kNPtBins, 0.0);

  Long64_t n_bad_leading_accept = 0;
  Long64_t n_leading_pt_mismatch = 0;
  Long64_t n_entries_truncated = 0;

  double jets40_den = 0, jets40_num = 0;
  double lead40_den = 0, lead40_num = 0;
  double unique40_den = 0, unique40_num = 0;
  double nonlead40_den = 0, nonlead40_num = 0;
  double events40 = 0, sumsame40 = 0;
  double jetsE40_den = 0, jetsE40_num = 0;
  double leadE40_den = 0, leadE40_num = 0;
  double nonleadE40_den = 0, nonleadE40_num = 0;
  double eventsE40 = 0, sumsameE40 = 0;

  const Long64_t nentries = t->GetEntries();
  for(Long64_t i = 0; i < nentries; ++i){
    t->GetEntry(i);
    if(i % 1000000 == 0){
      std::cout << "Processing entry " << i << "/" << nentries
                << " (" << 100.0 * static_cast<double>(i) / static_cast<double>(nentries) << "%)" << std::endl;
    }

    if(nJetsSub > kMaxJets) {
      ++n_entries_truncated;
    }
    const int nloop = std::min<int>(nJetsSub, kMaxJets);
    const bool mbd_ok = pass_mbd(vz, mbd_nhits_north, mbd_nhits_south);

    std::vector<int> accepted_idx;
    accepted_idx.reserve(nloop);
    std::vector<int> counts(kNPtBins, 0);
    std::vector<int> countsE(kNPtBins, 0);

    int lead_pt_idx = -1;
    double lead_pt_val = -1.0;
    int lead_e_idx = -1;
    double lead_e_val = -1.0;

    for(int j = 0; j < nloop; ++j){
      if(!pass_jet(jet_sub_eta[j], jet_sub_mbd_time[j])) continue;
      accepted_idx.push_back(j);
      if(jet_sub_pt[j] > lead_pt_val){
        lead_pt_val = jet_sub_pt[j];
        lead_pt_idx = j;
      }
      if(jet_sub_e[j] > lead_e_val){
        lead_e_val = jet_sub_e[j];
        lead_e_idx = j;
      }
      const int b = pt_bin(jet_sub_pt[j]);
      if(b >= 0) counts[b]++;
      const int be = pt_bin(jet_sub_e[j]);
      if(be >= 0) countsE[be]++;
    }

    if(std::abs(leading_subjet_eta) < 0.7 && std::abs(leading_subjet_mbd_time) < 8.0 && accepted_idx.empty()){
      ++n_bad_leading_accept;
    }
    if(lead_pt_idx >= 0 && std::abs(leading_subjet_pt - jet_sub_pt[lead_pt_idx]) > 1e-4){
      ++n_leading_pt_mismatch;
    }

    if(lead_pt_idx >= 0){
      h_leadpt_den->Fill(jet_sub_pt[lead_pt_idx]);
      if(mbd_ok) h_leadpt_num->Fill(jet_sub_pt[lead_pt_idx]);
      if(jet_sub_pt[lead_pt_idx] >= 40.0 && jet_sub_pt[lead_pt_idx] < 50.0){
        lead40_den += 1.0;
        if(mbd_ok) lead40_num += 1.0;
      }
    }
    if(lead_e_idx >= 0){
      h_leadE_den->Fill(jet_sub_e[lead_e_idx]);
      if(mbd_ok) h_leadE_num->Fill(jet_sub_e[lead_e_idx]);
      if(jet_sub_e[lead_e_idx] >= 40.0 && jet_sub_e[lead_e_idx] < 50.0){
        leadE40_den += 1.0;
        if(mbd_ok) leadE40_num += 1.0;
      }
    }

    for(int b = 0; b < kNPtBins; ++b){
      if(counts[b] <= 0) continue;
      sum_samebin[b] += counts[b];
      n_events_with_bin[b] += 1.0;
      if(b >= 40 && b < 50){
        sumsame40 += counts[b];
        events40 += 1.0;
      }
      if(countsE[b] > 0){
        sum_samebinE[b] += countsE[b];
        n_events_with_binE[b] += 1.0;
        if(b >= 40 && b < 50){
          sumsameE40 += countsE[b];
          eventsE40 += 1.0;
        }
      }
    }

    for(int j : accepted_idx){
      const double pt = jet_sub_pt[j];
      const int b = pt_bin(pt);
      if(b < 0) continue;
      h_all_den->Fill(pt);
      if(mbd_ok) h_all_num->Fill(pt);

      if(counts[b] == 1){
        h_unique_den->Fill(pt);
        if(mbd_ok) h_unique_num->Fill(pt);
      }

      if(j != lead_pt_idx){
        h_nonlead_den->Fill(pt);
        if(mbd_ok) h_nonlead_num->Fill(pt);
      }

      if(pt >= 40.0 && pt < 50.0){
        jets40_den += 1.0;
        if(mbd_ok) jets40_num += 1.0;
        if(counts[b] == 1){
          unique40_den += 1.0;
          if(mbd_ok) unique40_num += 1.0;
        }
        if(j != lead_pt_idx){
          nonlead40_den += 1.0;
          if(mbd_ok) nonlead40_num += 1.0;
        }
      }

      const double e = jet_sub_e[j];
      const int be = pt_bin(e);
      if(be < 0) continue;
      h_allE_den->Fill(e);
      if(mbd_ok) h_allE_num->Fill(e);
      if(j != lead_e_idx){
        h_nonleadE_den->Fill(e);
        if(mbd_ok) h_nonleadE_num->Fill(e);
      }
      if(e >= 40.0 && e < 50.0){
        jetsE40_den += 1.0;
        if(mbd_ok) jetsE40_num += 1.0;
        if(j != lead_e_idx){
          nonleadE40_den += 1.0;
          if(mbd_ok) nonleadE40_num += 1.0;
        }
      }
    }
  }

  TH1D *h_all_eff = static_cast<TH1D*>(h_all_num->Clone("h_all_eff"));
  TH1D *h_leadpt_eff = static_cast<TH1D*>(h_leadpt_num->Clone("h_leadpt_eff"));
  TH1D *h_unique_eff = static_cast<TH1D*>(h_unique_num->Clone("h_unique_eff"));
  TH1D *h_nonlead_eff = static_cast<TH1D*>(h_nonlead_num->Clone("h_nonlead_eff"));
  TH1D *h_allE_eff = static_cast<TH1D*>(h_allE_num->Clone("h_allE_eff"));
  TH1D *h_leadE_eff = static_cast<TH1D*>(h_leadE_num->Clone("h_leadE_eff"));
  TH1D *h_nonleadE_eff = static_cast<TH1D*>(h_nonleadE_num->Clone("h_nonleadE_eff"));
  h_all_eff->Divide(h_all_num, h_all_den, 1, 1, "B");
  h_leadpt_eff->Divide(h_leadpt_num, h_leadpt_den, 1, 1, "B");
  h_unique_eff->Divide(h_unique_num, h_unique_den, 1, 1, "B");
  h_nonlead_eff->Divide(h_nonlead_num, h_nonlead_den, 1, 1, "B");
  h_allE_eff->Divide(h_allE_num, h_allE_den, 1, 1, "B");
  h_leadE_eff->Divide(h_leadE_num, h_leadE_den, 1, 1, "B");
  h_nonleadE_eff->Divide(h_nonleadE_num, h_nonleadE_den, 1, 1, "B");

  for(int b = 1; b <= kNPtBins; ++b){
    if(n_events_with_bin[b-1] > 0){
      h_samebin_count->SetBinContent(b, sum_samebin[b-1] / n_events_with_bin[b-1]);
    }
    if(n_events_with_binE[b-1] > 0){
      h_samebinE_count->SetBinContent(b, sum_samebinE[b-1] / n_events_with_binE[b-1]);
    }
  }

  std::cout << "\n==== Debug summary ====\n";
  std::cout << "entries with nJetsSub > " << kMaxJets << " : " << n_entries_truncated << std::endl;
  std::cout << "events where stored leading passes eta/time but accepted array is empty: " << n_bad_leading_accept << std::endl;
  std::cout << "events where stored leading_subjet_pt != accepted-array leading-by-pt: " << n_leading_pt_mismatch << std::endl;
  std::cout << "\n40-50 GeV pT region\n";
  std::cout << "all jets efficiency: " << (jets40_den > 0 ? jets40_num / jets40_den : 0.0)
            << " (" << jets40_num << "/" << jets40_den << ")\n";
  std::cout << "leading accepted jet efficiency: " << (lead40_den > 0 ? lead40_num / lead40_den : 0.0)
            << " (" << lead40_num << "/" << lead40_den << ")\n";
  std::cout << "unique-in-bin jets efficiency: " << (unique40_den > 0 ? unique40_num / unique40_den : 0.0)
            << " (" << unique40_num << "/" << unique40_den << ")\n";
  std::cout << "non-leading accepted jets efficiency: " << (nonlead40_den > 0 ? nonlead40_num / nonlead40_den : 0.0)
            << " (" << nonlead40_num << "/" << nonlead40_den << ")\n";
  std::cout << "average same-bin multiplicity per event in 40-50: "
            << (events40 > 0 ? sumsame40 / events40 : 0.0) << std::endl;
  std::cout << "\n40-50 GeV energy region\n";
  std::cout << "all jets efficiency: " << (jetsE40_den > 0 ? jetsE40_num / jetsE40_den : 0.0)
            << " (" << jetsE40_num << "/" << jetsE40_den << ")\n";
  std::cout << "leading accepted jet by energy efficiency: " << (leadE40_den > 0 ? leadE40_num / leadE40_den : 0.0)
            << " (" << leadE40_num << "/" << leadE40_den << ")\n";
  std::cout << "non-leading accepted jets by energy efficiency: " << (nonleadE40_den > 0 ? nonleadE40_num / nonleadE40_den : 0.0)
            << " (" << nonleadE40_num << "/" << nonleadE40_den << ")\n";
  std::cout << "average same-bin multiplicity per event in energy 40-50: "
            << (eventsE40 > 0 ? sumsameE40 / eventsE40 : 0.0) << std::endl;

  TCanvas *c_eff = new TCanvas("c_eff_debug", "", 900, 700);
  h_all_eff->SetLineColor(kBlack);
  h_leadpt_eff->SetLineColor(kRed + 1);
  h_unique_eff->SetLineColor(kBlue + 1);
  h_nonlead_eff->SetLineColor(kGreen + 2);
  h_all_eff->SetMarkerColor(kBlack);
  h_leadpt_eff->SetMarkerColor(kRed + 1);
  h_unique_eff->SetMarkerColor(kBlue + 1);
  h_nonlead_eff->SetMarkerColor(kGreen + 2);
  h_all_eff->SetMarkerStyle(20);
  h_leadpt_eff->SetMarkerStyle(21);
  h_unique_eff->SetMarkerStyle(22);
  h_nonlead_eff->SetMarkerStyle(23);
  h_all_eff->SetMinimum(0.0);
  h_all_eff->SetMaximum(1.1);
  h_all_eff->Draw("E1");
  h_leadpt_eff->Draw("E1 SAME");
  h_unique_eff->Draw("E1 SAME");
  h_nonlead_eff->Draw("E1 SAME");
  TLegend *leg = new TLegend(0.5, 0.65, 0.88, 0.88);
  leg->SetBorderSize(0);
  leg->SetFillStyle(0);
  leg->AddEntry(h_all_eff, "All accepted subjets", "lp");
  leg->AddEntry(h_leadpt_eff, "Leading accepted subjet by p_{T}", "lp");
  leg->AddEntry(h_unique_eff, "Jets unique in same p_{T} bin", "lp");
  leg->AddEntry(h_nonlead_eff, "Non-leading accepted subjets", "lp");
  leg->Draw();

  TCanvas *c_mult = new TCanvas("c_samebin_count_debug", "", 900, 700);
  h_samebin_count->SetMinimum(0.0);
  h_samebin_count->Draw("HIST");
  TCanvas *c_effE = new TCanvas("c_effE_debug", "", 900, 700);
  h_allE_eff->SetLineColor(kBlack);
  h_leadE_eff->SetLineColor(kRed + 1);
  h_nonleadE_eff->SetLineColor(kGreen + 2);
  h_allE_eff->SetMarkerColor(kBlack);
  h_leadE_eff->SetMarkerColor(kRed + 1);
  h_nonleadE_eff->SetMarkerColor(kGreen + 2);
  h_allE_eff->SetMarkerStyle(20);
  h_leadE_eff->SetMarkerStyle(21);
  h_nonleadE_eff->SetMarkerStyle(23);
  h_allE_eff->SetMinimum(0.0);
  h_allE_eff->SetMaximum(1.1);
  h_allE_eff->Draw("E1");
  h_leadE_eff->Draw("E1 SAME");
  h_nonleadE_eff->Draw("E1 SAME");
  TLegend *legE = new TLegend(0.5, 0.68, 0.88, 0.88);
  legE->SetBorderSize(0);
  legE->SetFillStyle(0);
  legE->AddEntry(h_allE_eff, "All accepted subjets", "lp");
  legE->AddEntry(h_leadE_eff, "Leading accepted subjet by E", "lp");
  legE->AddEntry(h_nonleadE_eff, "Non-leading accepted subjets by E", "lp");
  legE->Draw();
  TCanvas *c_multE = new TCanvas("c_samebinE_count_debug", "", 900, 700);
  h_samebinE_count->SetMinimum(0.0);
  h_samebinE_count->Draw("HIST");

  TFile *fout = TFile::Open(outroot, "RECREATE");
  h_all_den->Write(); h_all_num->Write(); h_all_eff->Write();
  h_leadpt_den->Write(); h_leadpt_num->Write(); h_leadpt_eff->Write();
  h_unique_den->Write(); h_unique_num->Write(); h_unique_eff->Write();
  h_nonlead_den->Write(); h_nonlead_num->Write(); h_nonlead_eff->Write();
  h_samebin_count->Write();
  h_allE_den->Write(); h_allE_num->Write(); h_allE_eff->Write();
  h_leadE_den->Write(); h_leadE_num->Write(); h_leadE_eff->Write();
  h_nonleadE_den->Write(); h_nonleadE_num->Write(); h_nonleadE_eff->Write();
  h_samebinE_count->Write();
  c_eff->Write();
  c_mult->Write();
  c_effE->Write();
  c_multE->Write();
  fout->Close();

  f->Close();
}
