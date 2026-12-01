#pragma once

#include <cstddef>
#include <vector>

#include "MarketDataContext.hpp"
#include "Model.hpp"
#include "State.hpp"

// One-factor geometric Brownian motion under the risk-neutral measure,
// integrated exactly (log-Euler), so the step carries no discretization bias.
class BlackScholesModel final : public Model {
public:
    explicit BlackScholesModel(double volatility);

    std::size_t nFactors() const override;
    State initialState(const MarketDataContext& market) const override;
    void evolve(State& state, double t, double dt,
                const std::vector<double>& z,
                const MarketDataContext& market) const override;
    std::vector<double> observables(const State& state) const override;

private:
    double volatility_;
};
