#ifndef BKGREMOVAL_WORKFLOW_H
#define BKGREMOVAL_WORKFLOW_H

// Drop-in replacement for namespace UnfoldingWorkflow used by the bkg-removal
// cross-check. Output filenames get an extra "_bkgremoved" suffix so they live
// alongside (but never overwrite) the nominal Unfolding/FinalSpectra outputs.
// Input file paths are rebased for execution from CrossChecks/BkgRemoval/:
//   - histmaker_inputdata_file → local bkg-removed file
//   - everything else under ../../<subsystem>/... so we still read the nominal
//     corrections / MC inputs.

#include <cstdlib>
#include <string>
#include "TString.h"

#include "../../Unfolding/unfolding_workflow.h"

namespace BkgRemovalWorkflow
{
  // Suffix selectable via env var BKGREMOVAL_SUFFIX (default "_bkgremoved").
  // Set BKGREMOVAL_SUFFIX=_nobkgremoved to run the no-bkg-subtraction cross-check
  // through the same chain scripts, producing parallel _nobkgremoved outputs.
  inline std::string suffix_tag()
  {
    const char* env = std::getenv("BKGREMOVAL_SUFFIX");
    return (env && env[0] != '\0') ? std::string(env) : std::string("_bkgremoved");
  }

  inline std::string option_tag(const bool apply_reco_pt_reweight, const bool applyDijetCut,
                                const bool applyEmcalFracCut = false,
                                const bool applyEmcalFracCutNoUpper = false,
                                const bool applyTimeShiftCorrection = true)
  {
    return UnfoldingWorkflow::option_tag(apply_reco_pt_reweight, applyDijetCut,
                                          applyEmcalFracCut, applyEmcalFracCutNoUpper,
                                          applyTimeShiftCorrection) + suffix_tag();
  }

  inline std::string option_dir(const char* base, const bool apply_reco_pt_reweight, const bool applyDijetCut,
                                const bool applyEmcalFracCut = false,
                                const bool applyEmcalFracCutNoUpper = false,
                                const bool applyTimeShiftCorrection = true)
  {
    return Form("%s_%s", base,
                option_tag(apply_reco_pt_reweight, applyDijetCut, applyEmcalFracCut,
                           applyEmcalFracCutNoUpper, applyTimeShiftCorrection).c_str());
  }

  inline std::string option_root(const char* stem, const bool apply_reco_pt_reweight, const bool applyDijetCut,
                                 const bool applyEmcalFracCut = false,
                                 const bool applyEmcalFracCutNoUpper = false,
                                 const bool applyTimeShiftCorrection = true)
  {
    return Form("%s_%s.root", stem,
                option_tag(apply_reco_pt_reweight, applyDijetCut, applyEmcalFracCut,
                           applyEmcalFracCutNoUpper, applyTimeShiftCorrection).c_str());
  }

  inline std::string histmaker_inputdata_file(const bool /*applyDijetCut*/,
                                              const bool /*applyEmcalFracCut*/ = false,
                                              const bool /*applyEmcalFracCutNoUpper*/ = false,
                                              const bool /*applyTimeShiftCorrection*/ = true)
  {
    return std::string("inputdatarecohist_jet_isMB0_dijet0") + suffix_tag() + ".root";
  }

  inline std::string histmaker_hist_file(const bool applyDijetCut,
                                         const bool applyEmcalFracCut = false,
                                         const bool applyEmcalFracCutNoUpper = false,
                                         const bool applyTimeShiftCorrection = true)
  {
    // pass through, but rebased for CrossChecks/BkgRemoval/ cwd
    const std::string emf = UnfoldingWorkflow::emfrac_suffix(applyEmcalFracCut, applyEmcalFracCutNoUpper);
    const std::string ts  = UnfoldingWorkflow::timeshift_suffix(applyTimeShiftCorrection);
    return Form("../../HistMaker/histjet_isMC0_isMB0_dijet%d%s%s.root",
                static_cast<int>(applyDijetCut), emf.c_str(), ts.c_str());
  }

  inline std::string corrections_weight_file(const bool applyDijetCut,
                                             const bool applyEmcalFracCut = false,
                                             const bool applyEmcalFracCutNoUpper = false,
                                             const bool applyTimeShiftCorrection = true)
  {
    const std::string emf = UnfoldingWorkflow::emfrac_suffix(applyEmcalFracCut, applyEmcalFracCutNoUpper);
    const std::string ts  = UnfoldingWorkflow::timeshift_suffix(applyTimeShiftCorrection);
    return Form("../../Corrections/weightoutput/out_weights_datamc_vzweight_dijet%d%s%s.root",
                static_cast<int>(applyDijetCut), emf.c_str(), ts.c_str());
  }
}

#endif
