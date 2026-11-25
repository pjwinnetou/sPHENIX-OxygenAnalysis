#ifndef JER_SYSTEMATICS_H
#define JER_SYSTEMATICS_H

constexpr double kJERNominalSmear      = 0.104;
constexpr double kJERSysFractionalShift = 0.018;
constexpr double kJERSmearUp           = kJERNominalSmear + kJERSysFractionalShift;  // 0.122
constexpr double kJERSmearDown         = kJERNominalSmear - kJERSysFractionalShift;  // 0.086

#endif  // JER_SYSTEMATICS_H
