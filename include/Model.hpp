#pragma once

#include <cstddef>
#include <vector>

#include "MarketDataContext.hpp"
#include "State.hpp"

// A state-space description of the dynamics. Deliberately more general than a
// single spot process, so that multi-factor models (stochastic volatility,
// two-factor Bergomi) fit the same interface later.
//
// The model never draws random numbers itself: the caller supplies nFactors()
// standard normal draws per step. That keeps the RNG, and therefore
// reproducibility and variance reduction, entirely in the engine's hands.
class Model {
public:
    virtual ~Model() = default;

    // How many independent N(0,1) draws one evolve() step consumes.
    virtual std::size_t nFactors() const = 0;

    // State at t = 0, built from market data.
    virtual State initialState(const MarketDataContext& market) const = 0;

    // Advance `state` in place by dt, consuming nFactors() draws from z.
    virtual void evolve(State& state, double t, double dt,
                        const std::vector<double>& z,
                        const MarketDataContext& market) const = 0;

    // Project the internal state onto what a product is allowed to see.
    virtual std::vector<double> observables(const State& state) const = 0;
};
