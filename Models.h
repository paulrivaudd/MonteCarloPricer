#pragma once

#include <vector>

#include "MarketDataContext.h"

struct State {
    std::vector<double> values;
};

class Model {
public:
    virtual ~Model() = default;
    virtual int nFactors() const = 0;
    virtual State initialState(const MarketDataContext& market) const = 0;
    virtual void evolve(State& state, double t, double dt,
        const std::vector<double>& z, const MarketDataContext& market) const = 0;
    virtual std::vector<double> observables(const State& state) const = 0;
};
