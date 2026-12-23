#ifndef CIBART_RUN_SAMPLER_HPP
#define CIBART_RUN_SAMPLER_HPP

// include after <dbarts/dbarts.h> with DBARTS_USE_STUBS defined

#include <cstddef> // size_t

namespace cibart {
  // One run of a dbarts sampler, raising unless it succeeded outright: a
  // failure or an interrupt as dbarts states it, and a run a hook or callback
  // stopped early, whose results are not to be used, as an error. The raise
  // jumps through the caller's frames (transientStorage.hpp).
  inline void runSampler(::dbarts_sampler* fit, std::size_t numBurnIn, std::size_t numSamples,
                         ::dbarts_results* results)
  {
    const dbarts_status status = dbarts_sampler_run(fit, numBurnIn, numSamples, results);
    DBARTS_R_CHECK(status);
    if (status != DBARTS_OK) Rf_error("the BART sampler stopped before it finished");
  }
} // namespace cibart

#endif // CIBART_RUN_SAMPLER_HPP
