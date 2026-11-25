
#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TLine.h"
#include "TNtuple.h"
#include "TPad.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TTree.h"
#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include <sys/wait.h>
#include <unistd.h>

#include "/sphenix/user/jpark4/Utility/commonUtility.h"
#include "/sphenix/user/jpark4/Utility/Style_jaebeom.h"
#include "../Headers/analysiscuts.h"
#include "../Headers/basicplotutils.h"
#include "../Headers/jettreesetup.h"
#include "../Headers/truth_sumet_weight.h"

namespace
{
    constexpr int kR04Idx = 1;

    double get_vz_weight(TH1D *h, double vz)
    {
        if (!h) return 1.;
        const double w = h->GetBinContent(h->FindBin(vz));
        return (w > 0.) ? w : 1.;
    }

    // Draw a standard ratio+main canvas, save as pdf
    void draw_and_save(TH1D *hd, TH1D *hm, const char *xtitle,
                       const char *outfile, const char *plot_dir,
                       const double jet_pt_cut)
    {
        const double sphenixposx = 0.55, sphenixposy = 0.87, sphenix_ydiff = 0.07;
        const double xpos = 0.55, ypos = 0.73, ydiff = 0.06;

        TH1D *ratio = static_cast<TH1D *>(hd->Clone(Form("ratio_%s", hd->GetName())));
        ratio->SetDirectory(nullptr);
        ratio->Divide(hm);

        hd->SetTitle("");
        hd->SetMarkerStyle(kFullCircle); hd->SetMarkerColor(kBlack);
        hd->SetLineColor(kBlack);        hd->SetLineWidth(2);

        hm->SetTitle("");
        hm->SetMarkerStyle(kOpenSquare); hm->SetMarkerColor(kRed+1);
        hm->SetLineColor(kRed+1);        hm->SetLineWidth(2);

        ratio->SetTitle("");
        ratio->SetMarkerStyle(kFullCircle); ratio->SetMarkerColor(kBlack);
        ratio->SetLineColor(kBlack);        ratio->SetLineWidth(2);

        TCanvas *c = new TCanvas(Form("c_%s", hd->GetName()), "", 600, 700);
        TPad *pad1 = new TPad(Form("pad1_%s", hd->GetName()), "", 0., 0.30, 1., 1.);
        TPad *pad2 = new TPad(Form("pad2_%s", hd->GetName()), "", 0., 0.,   1., 0.30);
        pad1->SetBottomMargin(0.02); pad1->SetTopMargin(0.06);
        pad1->SetLeftMargin(0.13);   pad1->SetRightMargin(0.05);
        pad2->SetTopMargin(0.02);    pad2->SetBottomMargin(0.30);
        pad2->SetLeftMargin(0.13);   pad2->SetRightMargin(0.05);
        pad1->SetLogy(); pad1->SetTicks(1, 1); pad2->SetTicks(1, 1);
        pad1->Draw(); pad2->Draw();

        pad1->cd();
        hd->GetXaxis()->SetLabelSize(0);
        hd->GetYaxis()->SetTitle("Normalized counts");
        hd->GetYaxis()->CenterTitle();
        const double ymax = std::max(hd->GetMaximum(), hm->GetMaximum());
        const double ymin = std::min(hd->GetMinimum(1e-9), hm->GetMinimum(1e-9));
        hd->GetYaxis()->SetRangeUser(ymin * 0.3, ymax * 1e+02);
        hd->Draw("Hist E");
        hm->Draw("Hist E same");


        TLegend *leg = new TLegend(0.59, 0.55, 0.92, 0.65);
        leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.038);
        leg->AddEntry(hd, "Data", "pl");
        leg->AddEntry(hm, "MC",   "pl");
        leg->Draw();

        drawText("#bf{#it{sPHENIX}} Internal", sphenixposx, sphenixposy, 1, 21);
        drawText("O+O #kern[-0.34]{#sqrt{s_{NN}}} = 200 GeV", sphenixposx, sphenixposy - sphenix_ydiff, 1, 21);
        drawText(Form("p_{T}^{calib} > %.0f GeV, |#eta| < %.1f", jet_pt_cut, jet_eta_cut), xpos, ypos, 1, 16);
        drawText(Form("|v_{z}| < %.0f cm", vzcut), xpos, ypos - ydiff, 1, 16);

        pad2->cd();
        ratio->GetXaxis()->SetTitle(xtitle);
        ratio->GetYaxis()->SetTitle("Data/MC");
        ratio->GetXaxis()->CenterTitle(); ratio->GetYaxis()->CenterTitle();
        ratio->GetYaxis()->SetRangeUser(0., 20.);
        ratio->GetXaxis()->SetTitleSize(0.11); ratio->GetXaxis()->SetLabelSize(0.09);
        ratio->GetYaxis()->SetTitleSize(0.10); ratio->GetYaxis()->SetLabelSize(0.09);
        ratio->GetYaxis()->SetTitleOffset(0.55); ratio->GetYaxis()->SetNdivisions(504);
        ratio->Draw("Hist E");
        TLine *line = new TLine(ratio->GetXaxis()->GetXmin(), 1.,
                                ratio->GetXaxis()->GetXmax(), 1.);
        line->SetLineStyle(2); line->SetLineColor(kGray+1); line->Draw();

        c->SaveAs(Form("%s/%s.pdf", plot_dir, outfile));
        std::cout << "Saved to " << plot_dir << "/" << outfile << ".pdf" << std::endl;

        delete ratio;
        delete c;
    }
}

namespace
{
    void cmpevt_entry_range(const Long64_t n, const int ithread, const int nthreads, Long64_t &start, Long64_t &end)
    {
        const Long64_t per = n / nthreads;
        start = ithread * per;
        end = (ithread == nthreads - 1) ? n : (ithread + 1) * per;
    }
}

static bool compareEventQuantityJetEvents_worker(const int ithread, const int nthreads, const std::string &partial)
{
    const double jet_pt_cut      = 19.0;
    const double mbd_pileup_cut  = 250.;
    (void)mbd_pileup_cut;

    //  Load data centrality map
    std::vector<float> data_cent_low, data_cent_high;
    {
        TFile *fmap = TFile::Open("../globalmaterial/mbdana_npart_82400.root", "READ");
        if (!fmap || fmap->IsZombie()) {
            std::cerr << "Error: cannot open mbdana_npart_82400.root" << std::endl; return false;
        }
        TNtuple *tn = static_cast<TNtuple *>(fmap->Get("tn_npart"));
        if (!tn) { std::cerr << "Error: tn_npart not found" << std::endl; fmap->Close(); return false; }
        Float_t cl = 0, ch = 0;
        tn->SetBranchAddress("cent_low",  &cl);
        tn->SetBranchAddress("cent_high", &ch);
        for (Long64_t i = 0; i < tn->GetEntries(); ++i) {
            tn->GetEntry(i);
            data_cent_low.push_back(cl);
            data_cent_high.push_back(ch);
        }
        fmap->Close();
        std::cout << "Data cent map: " << data_cent_low.size() << " bins" << std::endl;
    }
    const int nDataCentBins = static_cast<int>(data_cent_low.size());

    //  Load MC centrality map
    std::vector<double> mc_edge;
    {
        std::ifstream fin("../globalmaterial/centrality_bounds_1pct.txt");
        if (!fin.is_open()) {
            std::cerr << "Error: cannot open centrality_bounds_1pct.txt" << std::endl; return false;
        }
        std::string line;
        while (std::getline(fin, line)) {
            if (line.empty() || line[0] == '#') continue;
            std::istringstream ss(line);
            int lo, hi; double edge;
            ss >> lo >> hi >> edge;
            mc_edge.push_back(edge);
        }
        std::cout << "MC cent map: " << mc_edge.size() << " bins" << std::endl;
    }
    const int nMcCentBins = static_cast<int>(mc_edge.size());

    auto getDataCentBin = [&](double q) -> int {
        for (int i = 0; i < nDataCentBins; ++i)
            if (q >= data_cent_low[i] && q < data_cent_high[i]) return i;
        return -1;
    };
    auto getMcCentBin = [&](double q) -> int {
        for (int i = 0; i < nMcCentBins; ++i)
            if (q >= mc_edge[i]) return i;
        return -1;
    };

    TH1D *hd_mbd  = new TH1D("hd_mbd",  ";MBD charge sum;Normalized counts",     45,   0, 250);
    TH1D *hm_mbd  = new TH1D("hm_mbd",  ";MBD charge sum;Normalized counts",     45,   0, 250);
    // Centrality
    TH1D *hd_cent = new TH1D("hd_cent", ";Centrality [%];Normalized counts",    100,   0, 100);
    TH1D *hm_cent = new TH1D("hm_cent", ";Centrality [%];Normalized counts",    100,   0, 100);
    TH1D *hd_cent_tree = new TH1D("hd_cent_tree", ";Centrality [%] (tree centbin);Normalized counts", 100, 0, 100);
    TH1D *hm_cent_tree = new TH1D("hm_cent_tree", ";Centrality [%] (tree centbin);Normalized counts", 100, 0, 100);
    // Total calo ET
    TH1D *hd_et   = new TH1D("hd_et",   ";Total calo E_{T} [GeV];Normalized counts", 80, 0, 400);
    TH1D *hm_et   = new TH1D("hm_et",   ";Total calo E_{T} [GeV];Normalized counts", 80, 0, 400);

    for (TH1D *h : {hd_mbd, hm_mbd, hd_cent, hm_cent, hd_et, hm_et, hd_cent_tree, hm_cent_tree}) h->Sumw2();

    //  DATA loop
    {
        TFile *fd = TFile::Open("../Skimmer/outree_skimjet_data_trigger_jet12_merged.root", "READ");
        if (!fd || fd->IsZombie()) {
            std::cerr << "Error: cannot open data file" << std::endl; return false;
        }
        TTree *t = static_cast<TTree *>(fd->Get("tree"));
        if (!t) { std::cerr << "Error: tree not found in data file" << std::endl; fd->Close(); return false; }
        jettreesetup(t, /*isMC=*/false);

        Long64_t start = 0, end = 0;
        cmpevt_entry_range(t->GetEntries(), ithread, nthreads, start, end);
        for (Long64_t i = start; i < end; ++i) {
            t->GetEntry(i);
            if ((i - start) % 200000 == 0)
                std::cout << "Thread " << ithread << " Data: " << (i - start) << " / " << (end - start) << std::endl;

            if (!PassAnalysisEventCut(vz, mbd_nhits_south, mbd_nhits_north, mbd_charge_sum)) continue;

            bool pass = false;
            for (int j = 0; j < nJetsSub[kR04Idx]; ++j) {
                if (jet_sub_pt[kR04Idx][j] < jet_lead_pt_cut_jettrig) continue;
                if (std::abs(jet_sub_eta[kR04Idx][j]) >= jet_eta_cut) continue;
                if (!PassJetMbdTimingCut(jet_sub_mbd_time[kR04Idx][j])) continue;
                if (ApplyOOInSituJESCorrection(jet_sub_calib_pt[kR04Idx][j], kR04Idx) >= jet_pt_cut) { pass = true; break; }
            }
            if (!pass) continue;

            hd_mbd->Fill(mbd_charge_sum);
            hd_et->Fill(totalcalo_et);

            const int cb = getDataCentBin(mbd_charge_sum);
            if (cb >= 0) hd_cent->Fill(cb + 0.5);
            if (centbin >= 0 && centbin < 100) hd_cent_tree->Fill(centbin + 0.5);
        }
        fd->Close();
        std::cout << "Data: filled " << hd_mbd->GetEntries() << " events" << std::endl;
    }

    //  MC loop
    {
        TH1D *h_vz_ratio = nullptr;
        TFile *fvz = TFile::Open("weightoutput/out_weights_datamc_vzweight_dijet0.root", "READ");
        if (fvz && !fvz->IsZombie()) {
            TH1D *tmp = dynamic_cast<TH1D *>(fvz->Get("h_vz_ratio"));
            if (tmp) {
                h_vz_ratio = static_cast<TH1D *>(tmp->Clone("h_vz_ratio_clone"));
                h_vz_ratio->SetDirectory(nullptr);
            }
            fvz->Close();
        }
        if (!h_vz_ratio)
            std::cerr << "Warning: no vz weight; proceeding without" << std::endl;

        TFile *fm = TFile::Open("../TTrees/MC/outree_skimjet_inclusive_merged.root", "READ");
        if (!fm || fm->IsZombie()) {
            std::cerr << "Error: cannot open MC file" << std::endl; return false;
        }
        TTree *t = static_cast<TTree *>(fm->Get("tree"));
        if (!t) { std::cerr << "Error: tree not found in MC file" << std::endl; fm->Close(); return false; }
        jettreesetup(t, /*isMC=*/true);

        const double mbd_scale   = GetMbdChargeSumScaleMC();
        std::cout << "MC MBD scale = " << mbd_scale
                  << ", calo ET scale disabled, calo ET reweight disabled" << std::endl;

        Long64_t start = 0, end = 0;
        cmpevt_entry_range(t->GetEntries(), ithread, nthreads, start, end);
        for (Long64_t i = start; i < end; ++i) {
            t->GetEntry(i);
            if ((i - start) % 200000 == 0)
                std::cout << "Thread " << ithread << " MC: " << (i - start) << " / " << (end - start) << std::endl;

            if (!PassAnalysisEventCut(vz, mbd_nhits_south, mbd_nhits_north, mbd_charge_sum)) continue;

            bool pass = false;
            for (int j = 0; j < nJetsReco[kR04Idx]; ++j) {
                if (std::abs(jet_reco_eta[kR04Idx][j]) >= jet_eta_cut) continue;
                if (jet_reco_pt_calib[kR04Idx][j] >= jet_pt_cut) { pass = true; break; }
            }
            if (!pass) continue;

            const double w_calo = GetTruthSumETSmearWeight(totaltruth_et);
            double wtot = weight * w_calo;
            wtot *= get_vz_weight(h_vz_ratio, vz);
            if (wtot <= 0.) continue;

            const double q_scaled = mbd_charge_sum * mbd_scale;
            hm_mbd->Fill(q_scaled, wtot);
            hm_et->Fill(totalcalo_et, wtot);

            const int cb = getMcCentBin(q_scaled);
            if (cb >= 0) hm_cent->Fill(cb + 0.5, wtot);
            if (centbin >= 0 && centbin < 100) hm_cent_tree->Fill(centbin + 0.5, wtot);
        }
        fm->Close();
        if (h_vz_ratio) delete h_vz_ratio;
        std::cout << "MC: mbd integral = " << hm_mbd->Integral() << std::endl;
    }

    TFile fout(partial.c_str(), "RECREATE");
    for (TH1D *h : {hd_mbd, hm_mbd, hd_cent, hm_cent, hd_et, hm_et, hd_cent_tree, hm_cent_tree}) h->Write();
    fout.Close();
    return true;
}

void compareEventQuantityJetEvents(int nthreads = 1)
{
    gStyle->SetOptStat(0);
    const char *plot_dir = "plots_jet_centrality";
    gSystem->mkdir(plot_dir, true);
    const double jet_pt_cut = 19.0;
    if (nthreads < 1) nthreads = 1;

    // fork the workers
    const std::string prefix = Form("%s/tmp_cmpevt", plot_dir);
    const std::string merged = prefix + "_merged.root";
    std::vector<pid_t> pids;
    for (int i = 0; i < nthreads; ++i) {
        const pid_t pid = fork();
        if (pid == 0) {
            const bool ok = compareEventQuantityJetEvents_worker(i, nthreads, Form("%s_thread%d.root", prefix.c_str(), i));
            _exit(ok ? 0 : 1);
        } else if (pid < 0) {
            std::cerr << "Fork failed!" << std::endl; return;
        }
        pids.push_back(pid);
    }
    bool all_success = true;
    for (pid_t pid : pids) {
        int status = 0;
        if (waitpid(pid, &status, 0) == -1 || !WIFEXITED(status) || WEXITSTATUS(status) != 0) {
            std::cerr << "Process " << pid << " exited with error!" << std::endl;
            all_success = false;
        }
    }
    if (!all_success) { std::cerr << "One or more threads failed..." << std::endl; return; }
    const std::string merge_cmd = Form("hadd -d $TMPDIR -f %s %s_thread*.root", merged.c_str(), prefix.c_str());
    std::cout << "Merging output files with command: " << merge_cmd << std::endl;
    if (system(merge_cmd.c_str()) != 0) { std::cerr << "Error merging files!" << std::endl; return; }
    system(Form("rm %s_thread*.root", prefix.c_str()));

    // read back the merged histograms
    TFile *fmerged = TFile::Open(merged.c_str(), "READ");
    auto get = [&](const char *name) -> TH1D * {
        TH1D *h = static_cast<TH1D *>(fmerged->Get(name));
        if (!h) { std::cerr << "Missing " << name << " in merged file" << std::endl; return nullptr; }
        h = static_cast<TH1D *>(h->Clone(name));
        h->SetDirectory(nullptr);
        return h;
    };
    TH1D *hd_mbd = get("hd_mbd"), *hm_mbd = get("hm_mbd");
    TH1D *hd_cent = get("hd_cent"), *hm_cent = get("hm_cent");
    TH1D *hd_cent_tree = get("hd_cent_tree"), *hm_cent_tree = get("hm_cent_tree");
    TH1D *hd_et = get("hd_et"), *hm_et = get("hm_et");
    fmerged->Close();
    gSystem->Unlink(merged.c_str());
    if (!hd_mbd || !hm_mbd || !hd_cent || !hm_cent || !hd_cent_tree || !hm_cent_tree || !hd_et || !hm_et) return;
    std::cout << "Data: filled " << hd_mbd->GetEntries() << " events; MC: mbd integral = " << hm_mbd->Integral() << std::endl;

    //  Normalize and draw
    auto normalize = [](TH1D *hd, TH1D *hm) {
        if (hd->Integral() > 0) hd->Scale(1. / hd->Integral());
        if (hm->Integral() > 0) hm->Scale(1. / hm->Integral());
    };

    normalize(hd_mbd,  hm_mbd);
    normalize(hd_cent, hm_cent);
    normalize(hd_cent_tree, hm_cent_tree);
    normalize(hd_et,   hm_et);

    draw_and_save(hd_mbd,  hm_mbd,  "MBD charge sum",         "c_jet_mbd_charge_sum", plot_dir, jet_pt_cut);
    draw_and_save(hd_cent, hm_cent, "Centrality [%]",          "c_jet_centrality",     plot_dir, jet_pt_cut);
    draw_and_save(hd_cent_tree, hm_cent_tree, "Centrality [%] (tree centbin)", "c_jet_centbin_tree", plot_dir, jet_pt_cut);
    draw_and_save(hd_et,   hm_et,   "Total calo E_{T} [GeV]",  "c_jet_totalcalo_et",   plot_dir, jet_pt_cut);

    {
        const int nb = hd_mbd->GetNbinsX();
        TH1D *ratio_mbd = new TH1D("h_ratio_mbd_charge_sum",
                                   ";MBD charge sum;Data/MC",
                                   nb,
                                   hd_mbd->GetXaxis()->GetXmin(),
                                   hd_mbd->GetXaxis()->GetXmax());
        ratio_mbd->SetDirectory(nullptr);
        ratio_mbd->Sumw2();
        for (int i = 1; i <= nb; ++i) {
            const double d  = hd_mbd->GetBinContent(i);
            const double m  = hm_mbd->GetBinContent(i);
            const double ed = hd_mbd->GetBinError(i);
            const double em = hm_mbd->GetBinError(i);
            if (m <= 0.) continue;
            const double r  = d / m;
            const double er = r * std::sqrt((ed/d)*(ed/d) + (em/m)*(em/m));
            ratio_mbd->SetBinContent(i, r);
            ratio_mbd->SetBinError(i, er);
        }
        TH1D *ratio_cent = new TH1D("h_ratio_cent",
                                    ";Centrality [%] (tree centbin);Data/MC",
                                    100, 0, 100);
        ratio_cent->SetDirectory(nullptr);
        ratio_cent->Sumw2();
        for (int i = 1; i <= 100; ++i) {
            const double d  = hd_cent_tree->GetBinContent(i);
            const double m  = hm_cent_tree->GetBinContent(i);
            const double ed = hd_cent_tree->GetBinError(i);
            const double em = hm_cent_tree->GetBinError(i);
            if (m <= 0.) continue;
            const double r  = d / m;
            const double er = (d > 0.) ? r * std::sqrt((ed/d)*(ed/d) + (em/m)*(em/m)) : 0.;
            ratio_cent->SetBinContent(i, r);
            ratio_cent->SetBinError(i, er);
        }
        TFile *fout = TFile::Open(Form("%s/ratio_mbd_charge_sum.root", plot_dir), "RECREATE");
        ratio_mbd->Write();
        ratio_cent->Write();
        fout->Close();
        delete ratio_mbd;
        delete ratio_cent;
        std::cout << "Saved MBD ratio to " << plot_dir << "/ratio_mbd_charge_sum.root" << std::endl;
    }
}
