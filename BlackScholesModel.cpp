#include "BlackScholesModel.h"

#include <cmath>

BlackScholesModel::BlackScholesModel(double volatility)
    : m_volatility(volatility) {}

int BlackScholesModel::nFactors() const {
    return 1;
}

State BlackScholesModel::initialState(const MarketDataContext& market) const {
    return {{market.getSpotPrice()}};
}

void BlackScholesModel::evolve(State& state, double /*t*/, double dt,
        const std::vector<double>& z,
        const MarketDataContext& market) const {
    const double spotPrice = state.values[0];
    const double drift = market.getInterestRate() - market.getDividendYield();
    const double vol = m_volatility;

    state.values[0] = spotPrice * std::exp((drift - 0.5 * vol * vol) * dt
                                           + vol * std::sqrt(dt) * z[0]);
}

std::vector<double> BlackScholesModel::observables(const State& state) const {
    return state.values;
}
