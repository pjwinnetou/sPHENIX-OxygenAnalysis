#ifndef UNFOLDING_WORKFLOW_PP_H
#define UNFOLDING_WORKFLOW_PP_H
#include <string>
#include "TString.h"

namespace UnfoldingWorkflowPP {

  inline std::string option_tag(const bool apply_reco_pt_reweight) {
    return Form("ptrecoweight%d", (int)apply_reco_pt_reweight);
  }

  inline std::string variant_tag(const bool apply_reco_pt_reweight,
                                 const bool apply_reco_emfrac_cut = false) {
    std::string tag = option_tag(apply_reco_pt_reweight);
    if (apply_reco_emfrac_cut) tag += "_recoemfrac09";
    return tag;
  }

  inline std::string option_root(const char* stem, const bool apply_reco_pt_reweight,
                                 const bool apply_reco_emfrac_cut = false) {
    return Form("%s_pp_%s.root", stem, variant_tag(apply_reco_pt_reweight, apply_reco_emfrac_cut).c_str());
  }

  inline std::string option_dir(const char* base, const bool apply_reco_pt_reweight,
                                const bool apply_reco_emfrac_cut = false) {
    return Form("%s_pp_%s", base, variant_tag(apply_reco_pt_reweight, apply_reco_emfrac_cut).c_str());
  }

  inline const char* mc_tree_file() {
    return "../TTrees/ppMC/outree_skimjet_inclusive_jet_merged.root";
  }

  inline const char* data_tree_file() {
    // pp data is already dijet-selected by Skimmer/skimppjet_parallel.cc.
    return "../Skimmer/outree_skimppjet_merged.root";
  }

  inline const char* weights_file(const bool apply_reco_pt_reweight,
                                  const bool apply_reco_emfrac_cut = false) {
    return Form("out_weights_pp_%s.root", variant_tag(apply_reco_pt_reweight, apply_reco_emfrac_cut).c_str());
  }

  inline const char* inputdata_file(const bool apply_reco_emfrac_cut = false) {
    return apply_reco_emfrac_cut ? "inputdatarecohist_jet_pp_recoemfrac09.root"
                                 : "inputdatarecohist_jet_pp.root";
  }

  inline const char* basichistdata_file(const bool apply_reco_emfrac_cut = false) {
    return apply_reco_emfrac_cut ? "histjet_pp_data_recoemfrac09.root"
                                 : "histjet_pp_data.root";
  }

  inline std::string variant_tag_truthsmear(const bool apply_reco_pt_reweight,
                                            const bool apply_reco_emfrac_cut = false) {
    return variant_tag(apply_reco_pt_reweight, apply_reco_emfrac_cut) + "_truthsmear";
  }

  inline std::string option_root_truthsmear(const char* stem, const bool apply_reco_pt_reweight,
                                            const bool apply_reco_emfrac_cut = false) {
    return Form("%s_pp_%s.root", stem, variant_tag_truthsmear(apply_reco_pt_reweight, apply_reco_emfrac_cut).c_str());
  }

} // namespace UnfoldingWorkflowPP

#endif // UNFOLDING_WORKFLOW_PP_H
