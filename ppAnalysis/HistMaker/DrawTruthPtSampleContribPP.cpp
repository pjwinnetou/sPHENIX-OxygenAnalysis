#include <algorithm>
#include <cmath>
#include <iostream>
#include <map>
#include <string>
#include <vector>

#include <sys/wait.h>
#include <unistd.h>

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TLine.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TTree.h"

namespace
{
constexpr int kMaxJets = 10000;
constexpr float kVzCut = 60.0f;
constexpr float kJetEtaCut = 0.7f;
const char *kInputPath = "../../TTrees/ppMC/outree_skimjet_thisana_inclusive_jet_merged.root";
const char *kTreeName = "tree";
const char *kOutputRoot = "truth_pt_sample_contrib_pp.root";
const char *kOutputPdf = "truth_pt_sample_contrib_pp.pdf";

const std::vector<std::pair<std::string, double>> kSampleWeights = {
    {"jet5", 13.8793879387939},
    {"jet12", 0.14903},
    {"jet20", 0.0062623},
    {"jet30", 0.00025298},
    {"jet40", 1.3553e-05},
    {"jet50", 7.3113e-07},
    {"jet60", 3.3261e-08},
};

int sample_index_from_weight(const double weight)
{
    int best_index = -1;
    double best_rel_diff = 1e100;
    for (int i = 0; i < static_cast<int>(kSampleWeights.size()); ++i) {
        const double ref = kSampleWeights[i].second;
        const double rel = std::abs(weight - ref) / std::max(std::abs(ref), 1e-30);
        if (rel < best_rel_diff) {
            best_rel_diff = rel;
            best_index = i;
        }
    }
    return (best_rel_diff < 1e-6) ? best_index : -1;
}

void worker_fill(Long64_t start, Long64_t end, int thread)
{
    TFile *fin = TFile::Open(kInputPath, "READ");
    if (!fin || fin->IsZombie()) {
        std::cerr << "ERROR: worker " << thread << " cannot open " << kInputPath << std::endl;
        _exit(1);
    }
    TTree *t = static_cast<TTree *>(fin->Get(kTreeName));
    if (!t) {
        std::cerr << "ERROR: worker " << thread << " cannot find tree " << kTreeName << std::endl;
        fin->Close();
        _exit(1);
    }

    Float_t vz = 0;
    Short_t mbd_nhits_north = 0;
    Short_t mbd_nhits_south = 0;
    Double_t weight = 0;
    Bool_t isdijet = false;
    Int_t nJetsTruth = 0;
    Float_t jet_truth_pt[kMaxJets] = {0};
    Float_t jet_truth_eta[kMaxJets] = {0};

    t->SetBranchStatus("*", 0);
    t->SetBranchStatus("vz", 1);
    t->SetBranchStatus("mbd_nhits_north", 1);
    t->SetBranchStatus("mbd_nhits_south", 1);
    t->SetBranchStatus("weight", 1);
    t->SetBranchStatus("isdijet", 1);
    t->SetBranchStatus("nJetsTruth", 1);
    t->SetBranchStatus("jet_truth_pt", 1);
    t->SetBranchStatus("jet_truth_eta", 1);

    t->SetBranchAddress("vz", &vz);
    t->SetBranchAddress("mbd_nhits_north", &mbd_nhits_north);
    t->SetBranchAddress("mbd_nhits_south", &mbd_nhits_south);
    t->SetBranchAddress("weight", &weight);
    t->SetBranchAddress("isdijet", &isdijet);
    t->SetBranchAddress("nJetsTruth", &nJetsTruth);
    t->SetBranchAddress("jet_truth_pt", jet_truth_pt);
    t->SetBranchAddress("jet_truth_eta", jet_truth_eta);

    const std::string outname = Form("truth_pt_sample_contrib_pp_thread%d.root", thread);
    TFile *fout = TFile::Open(outname.c_str(), "RECREATE");
    std::vector<TH1D*> hists;
    hists.reserve(kSampleWeights.size());
    for (const auto &sample : kSampleWeights) {
        TH1D *h = new TH1D(Form("h_truth_pt_%s", sample.first.c_str()),
                           Form(";Truth jet p_{T} [GeV];Weighted jets"), 100, 0, 100);
        h->Sumw2();
        hists.push_back(h);
    }

    Long64_t processed = 0;
    const Long64_t total = end - start;
    for (Long64_t i = start; i < end; ++i) {
        t->GetEntry(i);
        if (processed % 100000 == 0) {
            std::cout << "Truth-pt worker " << thread << ": " << processed
                      << " / " << total << " (" << Form("%.2f", 100. * processed / std::max<Long64_t>(1, total)) << "%)" << std::endl;
        }
        ++processed;

        if (!isdijet) continue;
        if (std::abs(vz) >= kVzCut) continue;

        const int isample = sample_index_from_weight(weight);
        if (isample < 0) continue;

        for (int j = 0; j < nJetsTruth; ++j) {
            if (std::abs(jet_truth_eta[j]) >= kJetEtaCut) continue;
            hists[isample]->Fill(jet_truth_pt[j], weight);
        }
    }

    for (TH1D *h : hists) h->Write();
    fout->Close();
    fin->Close();
}
}

void DrawTruthPtSampleContribPP(int nthreads = 4)
{
    gStyle->SetOptStat(0);
    TFile *fin = TFile::Open(kInputPath, "READ");
    if (!fin || fin->IsZombie()) {
        std::cerr << "ERROR: cannot open " << kInputPath << std::endl;
        return;
    }
    TTree *t = static_cast<TTree *>(fin->Get(kTreeName));
    if (!t) {
        std::cerr << "ERROR: tree not found in merged pp MC skim" << std::endl;
        fin->Close();
        return;
    }
    const Long64_t nentries = t->GetEntries();
    fin->Close();

    if (nthreads < 1) nthreads = 1;
    if (nthreads > nentries) nthreads = static_cast<int>(nentries);

    const Long64_t chunk = (nentries + nthreads - 1) / nthreads;
    std::vector<pid_t> pids;
    std::vector<std::string> partfiles;
    for (int thread = 0; thread < nthreads; ++thread) {
        const Long64_t start = thread * chunk;
        const Long64_t end = std::min(nentries, start + chunk);
        if (start >= end) break;
        const pid_t pid = fork();
        if (pid == 0) {
            worker_fill(start, end, thread);
            _exit(0);
        }
        if (pid < 0) {
            std::cerr << "fork failed for worker " << thread << std::endl;
            return;
        }
        pids.push_back(pid);
        partfiles.push_back(Form("truth_pt_sample_contrib_pp_thread%d.root", thread));
    }

    bool failed = false;
    for (pid_t pid : pids) {
        int status = 0;
        if (waitpid(pid, &status, 0) < 0 || !WIFEXITED(status) || WEXITSTATUS(status) != 0) failed = true;
    }
    if (failed) {
        std::cerr << "One or more truth-pt workers failed." << std::endl;
        return;
    }

    std::string hadd_cmd = Form("hadd -f %s", kOutputRoot);
    for (const auto &partfile : partfiles) hadd_cmd += " " + partfile;
    if (gSystem->Exec(hadd_cmd.c_str()) != 0) {
        std::cerr << "hadd failed for " << kOutputRoot << std::endl;
        return;
    }
    for (const auto &partfile : partfiles) gSystem->Unlink(partfile.c_str());

    TFile *fmerged = TFile::Open(kOutputRoot, "READ");
    if (!fmerged || fmerged->IsZombie()) {
        std::cerr << "ERROR: cannot reopen " << kOutputRoot << std::endl;
        return;
    }

    const int colors[] = {kBlack, kRed + 1, kBlue + 1, kGreen + 2, kMagenta + 1, kOrange + 7, kCyan + 2};
    std::vector<TH1D*> hists;
    std::vector<std::string> labels;
    TH1D *hTotal = nullptr;
    for (int i = 0; i < static_cast<int>(kSampleWeights.size()); ++i) {
        TH1D *h = static_cast<TH1D*>(fmerged->Get(Form("h_truth_pt_%s", kSampleWeights[i].first.c_str())));
        if (!h) continue;
        h = static_cast<TH1D*>(h->Clone(Form("h_truth_pt_%s_draw", kSampleWeights[i].first.c_str())));
        h->SetDirectory(nullptr);
        h->SetLineColor(colors[i]);
        h->SetMarkerColor(colors[i]);
        h->SetLineWidth(2);
        hists.push_back(h);
        labels.push_back(kSampleWeights[i].first);
        if (!hTotal) {
            hTotal = static_cast<TH1D*>(h->Clone("h_truth_pt_total_draw"));
            hTotal->SetDirectory(nullptr);
        } else {
            hTotal->Add(h);
        }
    }
    fmerged->Close();

    if (!hTotal) {
        std::cerr << "ERROR: no sample truth-pt histograms found in " << kOutputRoot << std::endl;
        return;
    }

    hTotal->SetLineColor(kGray + 2);
    hTotal->SetLineWidth(3);
    hTotal->SetTitle("");
    hTotal->GetXaxis()->SetTitle("Truth jet p_{T} [GeV]");
    hTotal->GetYaxis()->SetTitle("Weighted jets");
    hTotal->GetXaxis()->CenterTitle();
    hTotal->GetYaxis()->CenterTitle();

    TCanvas *c = new TCanvas("c_truth_pt_sample_contrib_pp", "", 850, 700);
    c->SetTicks(1, 1);
    c->SetLeftMargin(0.14);
    c->SetRightMargin(0.04);
    c->SetBottomMargin(0.12);
    c->SetTopMargin(0.08);
    c->SetLogy();

    double ymax = hTotal->GetMaximum();
    if (ymax <= 0) ymax = 1.;
    hTotal->GetYaxis()->SetRangeUser(1e-3, 20. * ymax);
    hTotal->Draw("HIST");
    for (TH1D *h : hists) h->Draw("HIST SAME");

    TLegend *leg = new TLegend(0.58, 0.50, 0.88, 0.86);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.03);
    leg->AddEntry(hTotal, "Total", "l");
    for (int i = 0; i < static_cast<int>(hists.size()); ++i) {
        leg->AddEntry(hists[i], labels[i].c_str(), "l");
    }
    leg->Draw();

    c->SaveAs(kOutputPdf);

    delete leg;
    delete c;
    delete hTotal;
    for (TH1D *h : hists) delete h;

    std::cout << "Saved " << kOutputPdf << " and " << kOutputRoot << std::endl;
}
