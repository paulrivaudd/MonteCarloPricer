#include "BlackScholesModel.hpp"

#include <cmath>
#include <stdexcept>

BlackScholesModel::BlackScholesModel(double volatility)
    : volatility_(volatility) {
    if (!std::isfinite(volatility) || volatility < 0.0) {
        throw std::invalid_argument("BlackScholesModel: volatility must be finite and >= 0");
    }
}

std::size_t BlackScholesModel::nFactors() const {
    return 1;
}

State BlackScholesModel::initialState(const MarketDataContext& market) const {
    return State{{market.spot()}};
}

void BlackScholesModel::evolve(State& state, double /*t*/, double dt,
                               const std::vector<double>& z,
                               const MarketDataContext& market) const {
    if (!std::isfinite(dt) || dt < 0.0) {
        throw std::invalid_argument("BlackScholesModel::evolve: dt must be finite and >= 0");
    }
    if (z.size() < nFactors()) {
        throw std::invalid_argument("BlackScholesModel::evolve: need one normal draw");
    }
    if (state.values.empty()) {
        throw std::invalid_argument("BlackScholesModel::evolve: state must hold the spot");
    }

    // Exact solution of dS/S = (r - q) dt + sigma dW, not a discretization:
    //   S_{t+dt} = S_t * exp[(r - q - sigma^2/2) dt + sigma sqrt(dt) Z]
    const double spot = state.values[0];
    const double drift = market.rate() - market.dividend();
    const double vol = volatility_;

    state.values[0] = spot * std::exp((drift - 0.5 * vol * vol) * dt
                                      + vol * std::sqrt(dt) * z[0]);
}

std::vector<double> BlackScholesModel::observables(const State& state) const {
    return state.values;
}
