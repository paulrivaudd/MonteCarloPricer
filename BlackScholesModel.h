#pragma once

#include <vector>

#include "MarketDataContext.h"
#include "Models.h"

class BlackScholesModel final : public Model {
public:
    explicit BlackScholesModel(double volatility);

    int nFactors() const override;
    State initialState(const MarketDataContext& market) const override;
    void evolve(State& state, double t, double dt,
        const std::vector<double>& z,
        const MarketDataContext& market) const override;
    std::vector<double> observables(const State& state) const override;

private:
    double m_volatility;
};
