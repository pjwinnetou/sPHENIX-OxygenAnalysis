#ifndef JER_SYSTEMATICS_H
#define JER_SYSTEMATICS_H

// JER smearing values for the nominal analysis and the JER systematic variations.
//
// Nominal JER for sPHENIX O+O is 10.4% (= 0.104). Systematic variation is
// ±1.8% absolute on the smearing amplitude:
//   up   = 0.104 + 0.018 = 0.122
//   down = 0.104 - 0.018 = 0.086
//
// These values are passed positionally to the JER systematic macros:
//   Systematics/JER/makeunfolding_baseline_jer.cc(jer_tag, jer_smear, ...)
//   Systematics/JER/makeunfolding_jer.cc(jer_tag, jer_smear, ...)

constexpr double kJERNominalSmear      = 0.104;
constexpr double kJERSysFractionalShift = 0.018;
constexpr double kJERSmearUp           = kJERNominalSmear + kJERSysFractionalShift;  // 0.122
constexpr double kJERSmearDown         = kJERNominalSmear - kJERSysFractionalShift;  // 0.086

#endif  // JER_SYSTEMATICS_H
