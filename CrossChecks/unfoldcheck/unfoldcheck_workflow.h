#ifndef UNFOLDCHECK_WORKFLOW_H
#define UNFOLDCHECK_WORKFLOW_H

// Drop-in replacement for namespace UnfoldingWorkflow used by the full-response
// unfolding cross-check. Output filenames get an extra "_fullresp" suffix so
// they live alongside (but never overwrite) the nominal Unfolding/FinalSpectra
// outputs. Inputs are rebased for execution from CrossChecks/unfoldcheck/.

#include <string>
#include "TString.h"

#include "../../Unfolding/unfolding_workflow.h"

namespace UnfoldCheckWorkflow
{
  inline std::string option_tag(const bool apply_reco_pt_reweight, const bool applyDijetCut,
                                const bool applyEmcalFracCut = false,
                                const bool applyEmcalFracCutNoUpper = false,
                                const bool applyTimeShiftCorrection = true)
  {
    return UnfoldingWorkflow::option_tag(apply_reco_pt_reweight, applyDijetCut,
                                         applyEmcalFracCut, applyEmcalFracCutNoUpper,
                                         applyTimeShiftCorrection) + "_fullresp";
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

  inline std::string histmaker_inputdata_file(const bool applyDijetCut,
                                              const bool applyEmcalFracCut = false,
                                              const bool applyEmcalFracCutNoUpper = false,
                                              const bool applyTimeShiftCorrection = true)
  {
    const std::string emf = UnfoldingWorkflow::emfrac_suffix(applyEmcalFracCut, applyEmcalFracCutNoUpper);
    const std::string ts  = UnfoldingWorkflow::timeshift_suffix(applyTimeShiftCorrection);
    return Form("../../HistMaker/inputdatarecohist_jet_isMB0_dijet%d%s%s.root",
                static_cast<int>(applyDijetCut), emf.c_str(), ts.c_str());
  }

  inline std::string histmaker_hist_file(const bool applyDijetCut,
                                         const bool applyEmcalFracCut = false,
                                         const bool applyEmcalFracCutNoUpper = false,
                                         const bool applyTimeShiftCorrection = true)
  {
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
