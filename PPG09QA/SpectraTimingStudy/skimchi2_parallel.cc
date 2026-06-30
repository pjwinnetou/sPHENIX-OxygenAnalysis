#include <TChain.h>
#include <TFile.h>
#include <TFileMerger.h>
#include <TString.h>
#include <TTree.h>
#include <TSystem.h>

#include <algorithm>
#include <fstream>
#include <glob.h>
#include <iostream>
#include <string>
#include <sys/wait.h>
#include <unistd.h>
#include <vector>

using namespace std;

static const Long64_t kMergeMaxTreeSize = 1000LL * 1024 * 1024 * 1024;
static const int kMaxJets = 2048;

vector<string> read_run_list(const string& run_list_path)
{
    ifstream fin(run_list_path);
    if (!fin) {
        cerr << "ERROR: cannot open run list " << run_list_path << endl;
        return {};
    }

    vector<string> runs;
    string run;
    while (fin >> run) {
        if (!run.empty() && run[0] != '#') runs.push_back(run);
    }

    return runs;
}

vector<string> build_input_files(const string& run_list_path)
{
    const vector<string> runs = read_run_list(run_list_path);
    vector<string> files;

    for (const string& run : runs) {
        const string pattern = Form("/sphenix/tg/tg01/jets/jocl/chi2/%s/events_20260407*.root",
                                    run.c_str());
        glob_t matches{};
        const int glob_status = glob(pattern.c_str(), 0, nullptr, &matches);
        if (glob_status != 0 || matches.gl_pathc == 0) {
            cerr << "WARNING: no files matched " << pattern << endl;
            globfree(&matches);
            continue;
        }

        for (size_t i = 0; i < matches.gl_pathc; ++i) {
            files.emplace_back(matches.gl_pathv[i]);
        }
        globfree(&matches);
    }

    sort(files.begin(), files.end());
    return files;
}

static bool skimchi2_thread(const vector<string>& files, int thread_id, const string& thread_output)
{
    TChain chain("jet_tree");
    size_t n_valid_files = 0;
    for (const string& path : files) {
        TFile* fin = TFile::Open(path.c_str(), "READ");
        if (!fin || fin->IsZombie()) {
            cerr << "WARNING: thread " << thread_id
                 << " cannot open " << path << ", skipping." << endl;
            delete fin;
            continue;
        }

        TObject* tree_obj = fin->Get("jet_tree");
        fin->Close();
        delete fin;

        if (!tree_obj) {
            cerr << "WARNING: thread " << thread_id
                 << " found no jet_tree in " << path << ", skipping." << endl;
            continue;
        }

        chain.Add(path.c_str());
        ++n_valid_files;
    }

    if (n_valid_files == 0) {
        cerr << "WARNING: thread " << thread_id << " found no valid input files, skipping."
             << endl;
        return true;
    }

    Float_t in_zvtx = 0;
    ULong64_t in_triggervec = 0;
    Int_t in_jet_n = 0;
    Int_t in_calib_jet_n = 0;
    Float_t in_alljetfrcoh[kMaxJets] = {0};
    Float_t in_alljetfrcem[kMaxJets] = {0};
    Float_t in_jet_et[kMaxJets] = {0};
    Float_t in_jet_pt[kMaxJets] = {0};
    Float_t in_jet_t[kMaxJets] = {0};
    Float_t in_jet_pt_calib[kMaxJets] = {0};
    Float_t in_jet_eta[kMaxJets] = {0};
    Float_t in_jet_phi[kMaxJets] = {0};

    chain.SetBranchStatus("*", 0);
    chain.SetBranchStatus("triggervec", 1);
    chain.SetBranchStatus("zvtx", 1);
    chain.SetBranchStatus("jet_n", 1);
    chain.SetBranchStatus("calib_jet_n", 1);
    chain.SetBranchStatus("alljetfrcoh", 1);
    chain.SetBranchStatus("alljetfrcem", 1);
    chain.SetBranchStatus("jet_et", 1);
    chain.SetBranchStatus("jet_pt", 1);
    chain.SetBranchStatus("jet_t", 1);
    chain.SetBranchStatus("jet_pt_calib", 1);
    chain.SetBranchStatus("jet_eta", 1);
    chain.SetBranchStatus("jet_phi", 1);

    chain.SetBranchAddress("triggervec", &in_triggervec);
    chain.SetBranchAddress("zvtx", &in_zvtx);
    chain.SetBranchAddress("jet_n", &in_jet_n);
    chain.SetBranchAddress("calib_jet_n", &in_calib_jet_n);
    chain.SetBranchAddress("alljetfrcoh", in_alljetfrcoh);
    chain.SetBranchAddress("alljetfrcem", in_alljetfrcem);
    chain.SetBranchAddress("jet_et", in_jet_et);
    chain.SetBranchAddress("jet_pt", in_jet_pt);
    chain.SetBranchAddress("jet_t", in_jet_t);
    chain.SetBranchAddress("jet_pt_calib", in_jet_pt_calib);
    chain.SetBranchAddress("jet_eta", in_jet_eta);
    chain.SetBranchAddress("jet_phi", in_jet_phi);

    const Long64_t n_entries = chain.GetEntries();
    cout << "Thread " << thread_id << ": " << n_valid_files << " valid files out of "
         << files.size()
         << " files, " << n_entries << " entries." << endl;

    TFile* fout = TFile::Open(thread_output.c_str(), "RECREATE");
    if (!fout || fout->IsZombie()) {
        cerr << "ERROR: thread " << thread_id << " cannot create " << thread_output << endl;
        return false;
    }

    fout->cd();
    TTree* out_tree = new TTree("jet_tree", "chi2 skim with trigger bit 22");
    out_tree->SetAutoSave(0);
    out_tree->SetMaxTreeSize(kMergeMaxTreeSize);

    Float_t out_zvtx = 0;
    Int_t out_jet_n = 0;
    Int_t out_calib_jet_n = 0;
    Float_t out_alljetfrcoh[kMaxJets] = {0};
    Float_t out_alljetfrcem[kMaxJets] = {0};
    Float_t out_jet_et[kMaxJets] = {0};
    Float_t out_jet_pt[kMaxJets] = {0};
    Float_t out_jet_t[kMaxJets] = {0};
    Float_t out_jet_pt_calib[kMaxJets] = {0};
    Float_t out_jet_eta[kMaxJets] = {0};
    Float_t out_jet_phi[kMaxJets] = {0};

    out_tree->Branch("zvtx", &out_zvtx, "zvtx/F");
    out_tree->Branch("jet_n", &out_jet_n, "jet_n/I");
    out_tree->Branch("calib_jet_n", &out_calib_jet_n, "calib_jet_n/I");
    out_tree->Branch("alljetfrcoh", out_alljetfrcoh, "alljetfrcoh[jet_n]/F");
    out_tree->Branch("alljetfrcem", out_alljetfrcem, "alljetfrcem[jet_n]/F");
    out_tree->Branch("jet_et", out_jet_et, "jet_et[jet_n]/F");
    out_tree->Branch("jet_pt", out_jet_pt, "jet_pt[jet_n]/F");
    out_tree->Branch("jet_t", out_jet_t, "jet_t[jet_n]/F");
    out_tree->Branch("jet_pt_calib", out_jet_pt_calib, "jet_pt_calib[calib_jet_n]/F");
    out_tree->Branch("jet_eta", out_jet_eta, "jet_eta[jet_n]/F");
    out_tree->Branch("jet_phi", out_jet_phi, "jet_phi[jet_n]/F");

    Long64_t n_kept = 0;
    for (Long64_t i = 0; i < n_entries; ++i) {
        if (i % 500000 == 0) {
            cout << "Thread " << thread_id << ": " << i << "/" << n_entries
                 << " (" << Form("%.1f", 100.0 * i / n_entries) << "%)" << endl;
        }

        chain.GetEntry(i);
        if (((in_triggervec >> 22) & 1ULL) == 0) continue;
        if (in_jet_n < 0 || in_jet_n > kMaxJets) continue;
        if (in_calib_jet_n < 0 || in_calib_jet_n > kMaxJets) continue;

        out_zvtx = in_zvtx;
        out_jet_n = in_jet_n;
        out_calib_jet_n = in_calib_jet_n;

        for (int j = 0; j < out_jet_n; ++j) {
            out_alljetfrcoh[j] = in_alljetfrcoh[j];
            out_alljetfrcem[j] = in_alljetfrcem[j];
            out_jet_et[j] = in_jet_et[j];
            out_jet_pt[j] = in_jet_pt[j];
            out_jet_t[j] = in_jet_t[j];
            out_jet_eta[j] = in_jet_eta[j];
            out_jet_phi[j] = in_jet_phi[j];
        }

        for (int j = 0; j < out_calib_jet_n; ++j) {
            out_jet_pt_calib[j] = in_jet_pt_calib[j];
        }

        out_tree->Fill();
        ++n_kept;
    }

    cout << "Thread " << thread_id << ": keeping " << n_kept
         << " / " << n_entries << " entries." << endl;

    out_tree->Write("", TObject::kOverwrite);
    delete out_tree;
    fout->Close();

    delete fout;
    return true;
}

void skimchi2_parallel(int nthreads = 8,const char* run_list_path = "Full_ppGoldenRunList_Version3.list", const char* output_name = "outree_skim_trigger22_merged.root")
{
    vector<string> all_files = build_input_files(run_list_path);
    if (all_files.empty()) {
        cerr << "ERROR: no input files found from run list " << run_list_path << endl;
        return;
    }

    if (nthreads < 1) nthreads = 1;
    if (nthreads > static_cast<int>(all_files.size())) {
        nthreads = static_cast<int>(all_files.size());
    }

    cout << "Found " << all_files.size() << " files from " << run_list_path
         << ", splitting across " << nthreads << " processes." << endl;

    const string output_stem = string(output_name);
    const size_t dot_pos = output_stem.rfind(".root");
    const string thread_prefix =
        (dot_pos == string::npos) ? output_stem : output_stem.substr(0, dot_pos);

    const int files_per_thread = (all_files.size() + nthreads - 1) / nthreads;

    vector<pid_t> pids;
    for (int i = 0; i < nthreads; ++i) {
        const int start = i * files_per_thread;
        const int end = min(static_cast<int>(all_files.size()), start + files_per_thread);
        if (start >= static_cast<int>(all_files.size())) break;

        vector<string> my_files(all_files.begin() + start, all_files.begin() + end);
        const string thread_output = Form("%s_thread%d.root", thread_prefix.c_str(), i);

        const pid_t pid = fork();
        if (pid == 0) {
            _exit(skimchi2_thread(my_files, i, thread_output) ? 0 : 1);
        }
        if (pid < 0) {
            cerr << "ERROR: fork failed for thread " << i << endl;
            break;
        }

        pids.push_back(pid);
    }

    bool all_ok = true;
    for (pid_t pid : pids) {
        int status = 0;
        if (waitpid(pid, &status, 0) == -1) {
            cerr << "ERROR: waitpid failed for pid " << pid << endl;
            all_ok = false;
        } else if (!WIFEXITED(status) || WEXITSTATUS(status) != 0) {
            cerr << "ERROR: process " << pid << " exited with failure." << endl;
            all_ok = false;
        }
    }

    if (!all_ok) {
        cerr << "ERROR: one or more skim workers failed." << endl;
        return;
    }

    cout << "Merging thread files into " << output_name << endl;
    TTree::SetMaxTreeSize(kMergeMaxTreeSize);
    TFileMerger merger(kFALSE, kFALSE);
    merger.OutputFile(output_name, "RECREATE");
    for (int i = 0; i < nthreads; ++i) {
        const string thread_output = Form("%s_thread%d.root", thread_prefix.c_str(), i);
        if (gSystem->AccessPathName(thread_output.c_str())) continue;
        merger.AddFile(thread_output.c_str());
    }
    if (!merger.Merge()) {
        cerr << "ERROR: merge failed." << endl;
        return;
    }

    const string cleanup_cmd = Form("rm -f %s_thread*.root", thread_prefix.c_str());
    cout << "Cleaning up: " << cleanup_cmd << endl;
    if (system(cleanup_cmd.c_str()) != 0) {
        cerr << "WARNING: failed to remove temporary thread files." << endl;
    }

    cout << "Finished. Output written to " << output_name << endl;
}
