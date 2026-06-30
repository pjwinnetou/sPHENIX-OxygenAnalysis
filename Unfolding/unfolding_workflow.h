#ifndef UNFOLDING_WORKFLOW_H
#define UNFOLDING_WORKFLOW_H

#include <string>

namespace UnfoldingWorkflow
{
  inline std::string timeshift_suffix(const bool applyTimeShiftCorrection = true)
  {
    return applyTimeShiftCorrection ? "" : "_notimeshift";
  }

  inline std::string emfrac_suffix(const bool applyEmcalFracCut = false,
                                   const bool applyEmcalFracCutNoUpper = false)
  {
    if (applyEmcalFracCutNoUpper) return "_emfracgt015";
    if (applyEmcalFracCut) return "_emfraccut";
    return "";
  }

  inline std::string option_tag(const bool apply_reco_pt_reweight, const bool applyDijetCut,
                                const bool applyEmcalFracCut = false,
                                const bool applyEmcalFracCutNoUpper = false,
                                const bool applyTimeShiftCorrection = true)
  {
    const std::string emf = emfrac_suffix(applyEmcalFracCut, applyEmcalFracCutNoUpper);
    const std::string ts = timeshift_suffix(applyTimeShiftCorrection);
    return Form("dijet%d%s%s_ptrecoweight%d", static_cast<int>(applyDijetCut), emf.c_str(), ts.c_str(),
                static_cast<int>(apply_reco_pt_reweight));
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
    const std::string emf = emfrac_suffix(applyEmcalFracCut, applyEmcalFracCutNoUpper);
    const std::string ts = timeshift_suffix(applyTimeShiftCorrection);
    return Form("../HistMaker/inputdatarecohist_jet_isMB0_dijet%d%s%s.root",
                static_cast<int>(applyDijetCut), emf.c_str(), ts.c_str());
  }

  inline std::string histmaker_hist_file(const bool applyDijetCut,
                                         const bool applyEmcalFracCut = false,
                                         const bool applyEmcalFracCutNoUpper = false,
                                         const bool applyTimeShiftCorrection = true)
  {
    const std::string emf = emfrac_suffix(applyEmcalFracCut, applyEmcalFracCutNoUpper);
    const std::string ts = timeshift_suffix(applyTimeShiftCorrection);
    return Form("../HistMaker/histjet_isMC0_isMB0_dijet%d%s%s.root",
                static_cast<int>(applyDijetCut), emf.c_str(), ts.c_str());
  }

  inline std::string corrections_weight_file(const bool applyDijetCut,
                                             const bool applyEmcalFracCut = false,
                                             const bool applyEmcalFracCutNoUpper = false,
                                             const bool applyTimeShiftCorrection = true)
  {
    const std::string emf = emfrac_suffix(applyEmcalFracCut, applyEmcalFracCutNoUpper);
    const std::string ts = timeshift_suffix(applyTimeShiftCorrection);
    return Form("../Corrections/weightoutput/out_weights_datamc_vzweight_dijet%d%s%s.root",
                static_cast<int>(applyDijetCut), emf.c_str(), ts.c_str());
  }
}

#endif
