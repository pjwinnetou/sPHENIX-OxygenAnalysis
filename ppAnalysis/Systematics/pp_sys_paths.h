#ifndef PP_SYS_PATHS_H
#define PP_SYS_PATHS_H

// Paths used by ppAnalysis/Systematics/{JES,JER}/ macros.
//
// All relative to ppAnalysis/Systematics/{Family}/ — i.e. ONE directory
// level deeper than ppAnalysis/Unfolding/, so every PPUnfolding helper
// path needs one extra "../" added.

namespace PPSysPaths
{
inline const char* mc_tree_path()
{
  return "../../../TTrees/ppMC/outree_skimjet_thisana_inclusive_jet_merged.root";
}

inline const char* vz_weight_path()
{
  return "../../Corrections/weightoutput/out_weights_datamc_vzweight.root";
}

inline const char* data_hist_path()
{
  return "../../HistMaker/inputdatarecohist_pp.root";
}

inline const char* jer_lookup_path()
{
  return "../../../JER/jer_lookup.root";
}
}

#endif
