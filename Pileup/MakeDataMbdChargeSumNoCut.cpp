#include <cmath>
#include <cstdlib>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include <sys/wait.h>
#include <unistd.h>

#include "TChain.h"
#include "TFile.h"
#include "TH1D.h"
#include "TSystem.h"
#include "TTree.h"

using namespace std;

namespace {

constexpr int    kNBins = 200;
constexpr double kXmin  = 0.;
constexpr double kXmax  = 650.;

bool CountRange(const std::vector<std::string>& inputs, Long64_t start, Long64_t end, int worker,
                std::vector<double>& bins, Long64_t& npass)
{
    TChain* t = new TChain("towerntup");
    for (const auto& s : inputs) t->Add(s.c_str());

    Float_t vz=0., qS=0., qN=0.;
    Short_t nS=0, nN=0;
    Bool_t  trig[64];
    t->SetBranchStatus("*", 0);
    t->SetBranchStatus("vz", 1);                t->SetBranchAddress("vz", &vz);
    t->SetBranchStatus("mbd_nhits_south", 1);   t->SetBranchAddress("mbd_nhits_south", &nS);
    t->SetBranchStatus("mbd_nhits_north", 1);   t->SetBranchAddress("mbd_nhits_north", &nN);
    t->SetBranchStatus("mbd_charge_south", 1);  t->SetBranchAddress("mbd_charge_south", &qS);
    t->SetBranchStatus("mbd_charge_north", 1);  t->SetBranchAddress("mbd_charge_north", &qN);
    t->SetBranchStatus("ScaledTriggerBit", 1);  t->SetBranchAddress("ScaledTriggerBit", trig);

    const double dx = (kXmax - kXmin) / kNBins;
    bins.assign(kNBins, 0.);
    npass = 0;

    const Long64_t total = end - start;
    cout << "Worker " << worker << " range " << start << "-" << end << " (" << total << " ev)" << endl;
    for (Long64_t i = start; i < end; ++i) {
        if ((i - start) % 2000000 == 0) {
            cout << "Worker " << worker << " " << (i-start) << "/" << total << endl;
        }
        t->GetEntry(i);
        if (trig[14] != 1)  continue;
        if (std::abs(vz) > 60.) continue;
        const double q = qS + qN;
        if (q < kXmin || q >= kXmax) continue;
        int ib = (int) ((q - kXmin) / dx);
        if (ib >= kNBins) ib = kNBins - 1;
        bins[ib] += 1.0;
        ++npass;
    }
    delete t;
    return true;
}

string TmpFile(int w) { return Form("tmp_data_mbdchargesum_nocut_%02d.txt", w); }

bool Write(const string& p, const std::vector<double>& b, Long64_t npass)
{
    ofstream o(p);
    if (!o) return false;
    o << npass;
    for (double v : b) o << ' ' << v;
    o << '\n';
    return true;
}

bool Read(const string& p, std::vector<double>& b, Long64_t& npass)
{
    ifstream in(p);
    if (!in) return false;
    in >> npass;
    b.assign(kNBins, 0.);
    for (int i = 0; i < kNBins; ++i) in >> b[i];
    return (bool) in;
}

} // namespace

void MakeDataMbdChargeSumNoCut(int nproc = 32)
{
    if (nproc < 1) nproc = 1;

    std::vector<std::string> inputs = {
        "/sphenix/tg/tg01/jets/jpark4/Run25OO/TTrees/DATA/merged/outtree_MBOnly_merged_part01.root",
        "/sphenix/tg/tg01/jets/jpark4/Run25OO/TTrees/DATA/merged/outtree_MBOnly_merged_part02.root",
        "/sphenix/tg/tg01/jets/jpark4/Run25OO/TTrees/DATA/merged/outtree_MBOnly_merged_part03.root",
        "/sphenix/tg/tg01/jets/jpark4/Run25OO/TTrees/DATA/merged/outtree_MBOnly_merged_part04.root",
        "/sphenix/tg/tg01/jets/jpark4/Run25OO/TTrees/DATA/merged/outtree_MBOnly_merged_part05.root",
        "/sphenix/tg/tg01/jets/jpark4/Run25OO/TTrees/DATA/merged/outtree_MBOnly_merged_part06.root",
        "/sphenix/tg/tg01/jets/jpark4/Run25OO/TTrees/DATA/merged/outtree_MBOnly_merged_part07.root",
        "/sphenix/tg/tg01/jets/jpark4/Run25OO/TTrees/DATA/merged/outtree_MBOnly_merged_part08.root",
        "/sphenix/tg/tg01/jets/jpark4/Run25OO/TTrees/DATA/merged/outtree_MBOnly_merged_part09.root",
        "/sphenix/tg/tg01/jets/jpark4/Run25OO/TTrees/DATA/merged/outtree_MBOnly_merged_part10.root",
        "/sphenix/tg/tg01/jets/jpark4/Run25OO/TTrees/DATA/merged/outtree_MBOnly_merged_part11.root",
        "/sphenix/tg/tg01/jets/jpark4/Run25OO/TTrees/DATA/merged/outtree_MBOnly_merged_part12.root",
    };

    TChain* tprobe = new TChain("towerntup");
    for (const auto& s : inputs) tprobe->Add(s.c_str());
    const Long64_t nentries = tprobe->GetEntries();
    delete tprobe;
    cout << "Total entries across " << inputs.size() << " files: " << nentries << endl;

    if (nentries <= 0) { cerr << "ERR: no entries" << endl; return; }
    if (nproc > nentries) nproc = (int) nentries;
    const Long64_t per = (nentries + nproc - 1) / nproc;

    vector<pid_t> pids; pids.reserve(nproc);
    for (int ip = 0; ip < nproc; ++ip) {
        const Long64_t s = ip * per;
        const Long64_t e = std::min(s + per, nentries);
        if (s >= e) break;
        pid_t pid = fork();
        if (pid == 0) {
            vector<double> b; Long64_t np = 0;
            bool ok = CountRange(inputs, s, e, ip, b, np) && Write(TmpFile(ip), b, np);
            _exit(ok ? 0 : 1);
        }
        if (pid < 0) { cerr << "ERR: fork " << ip << endl; break; }
        pids.push_back(pid);
    }
    for (pid_t pid : pids) {
        int st = 0;
        if (waitpid(pid, &st, 0) == -1) { cerr << "ERR: waitpid " << pid << endl; }
        else if (!WIFEXITED(st) || WEXITSTATUS(st) != 0) { cerr << "ERR: worker " << pid << endl; }
    }

    vector<double> sum(kNBins, 0.);
    Long64_t total_pass = 0;
    for (int ip = 0; ip < (int) pids.size(); ++ip) {
        vector<double> b; Long64_t np = 0;
        if (!Read(TmpFile(ip), b, np)) { cerr << "ERR: read tmp " << ip << endl; return; }
        for (int i = 0; i < kNBins; ++i) sum[i] += b[i];
        total_pass += np;
        gSystem->Unlink(TmpFile(ip).c_str());
    }

    TH1D* h = new TH1D("h_mbd_charge_sum", ";MBD charge sum;Events", kNBins, kXmin, kXmax);
    h->SetDirectory(nullptr);
    for (int i = 0; i < kNBins; ++i) {
        h->SetBinContent(i + 1, sum[i]);
        h->SetBinError(i + 1, std::sqrt(sum[i]));
    }

    TFile* wf = new TFile("data_mbd_charge_sum_nocut.root", "RECREATE");
    h->Write();
    wf->Close();
    cout << "Pass: " << total_pass << " events, integral = " << h->Integral() << endl;
    cout << "Wrote Pileup/data_mbd_charge_sum_nocut.root" << endl;
}
