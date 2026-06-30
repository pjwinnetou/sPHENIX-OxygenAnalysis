#ifndef BOOTSTRAP_UTILS_H
#define BOOTSTRAP_UTILS_H

#include "TH1D.h"
#include "TSystem.h"

// Auto-load libBootstrapGenerator at cling PARSE time so TH1DBootstrap / BootstrapGenerator
// symbols are available before the rest of the macro is processed. Without this, any macro
// that includes this header would need an explicit -e 'gSystem->Load(...)' on the root
// command line, which is fragile.
#ifdef __CLING__
R__LOAD_LIBRARY(/sphenix/user/jpark4/sPHENIX_software/BootstrapGenerator/install/lib/libBootstrapGenerator.so)
#endif

#include "/sphenix/user/jpark4/sPHENIX_software/BootstrapGenerator/install/include/BootstrapGenerator/BootstrapGenerator.h"
#include "/sphenix/user/jpark4/sPHENIX_software/BootstrapGenerator/install/include/BootstrapGenerator/TH1Bootstrap.h"

constexpr int kNReplicas = 1000;

inline void EnsureBootstrapLoaded()
{
    static bool loaded = false;
    if (loaded) return;
    gSystem->Load("/sphenix/user/jpark4/sPHENIX_software/BootstrapGenerator/install/lib/libBootstrapGenerator.so");
    loaded = true;
}

inline void MultiplyBootstrapByTH1(TH1DBootstrap* bs, TH1D* h)
{
    static_cast<TH1D*>(bs->GetNominal())->Multiply(h);
    for (int r = 0; r < bs->GetNReplica(); ++r) {
        static_cast<TH1D*>(bs->GetReplica(r))->Multiply(h);
    }
}

inline void DivideBootstrapByTH1(TH1DBootstrap* bs, TH1D* h)
{
    static_cast<TH1D*>(bs->GetNominal())->Divide(h);
    for (int r = 0; r < bs->GetNReplica(); ++r) {
        static_cast<TH1D*>(bs->GetReplica(r))->Divide(h);
    }
}

#endif
