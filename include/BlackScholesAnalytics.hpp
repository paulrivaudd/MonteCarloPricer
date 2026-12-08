#pragma once

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "MarketDataContext.hpp"
#include "Option.hpp"  // OptionType

// Closed-form Black-Scholes price, kept deliberately independent of
// BlackScholesModel: the reference must be able to disagree with the
// simulation, so a mistake in the diffusion cannot cancel against an
// identical mistake here.

// Standard normal CDF, via erfc so that the far left tail stays accurate
// instead of cancelling against 1.
inline double normalCdf(double x) {
    if (!std::isfinite(x)) {
        throw std::invalid_argument("normalCdf: x must be finite");
    }
    return 0.5 * std::erfc(-x / std::sqrt(2.0));
}

// Call  = S0 exp(-qT) N(d1) - K exp(-rT) N(d2)
// Put   = Call - S0 exp(-qT) + K exp(-rT)      (put-call parity)
// sigma = 0 collapses to the discounted payoff of the forward.
inline double blackScholesPrice(const MarketDataContext& market, double strike,
                                double maturity, double sigma, OptionType type) {
    if (!std::isfinite(strike) || strike <= 0.0) {
        throw std::invalid_argument("blackScholesPrice: strike must be finite and positive");
    }
    if (!std::isfinite(maturity) || maturity <= 0.0) {
        throw std::invalid_argument("blackScholesPrice: maturity must be finite and positive");
    }
    if (!std::isfinite(sigma) || sigma < 0.0) {
        throw std::invalid_argument("blackScholesPrice: sigma must be finite and non-negative");
    }

    const double spot = market.spot();
    const double rate = market.rate();
    const double dividend = market.dividend();

    // Degenerate case: no diffusion, so S_T is known.
    if (sigma == 0.0) {
        const double terminalSpot = spot * std::exp((rate - dividend) * maturity);
        const double payoff = (type == OptionType::Call)
            ? std::max(terminalSpot - strike, 0.0)
            : std::max(strike - terminalSpot, 0.0);
        return market.discount(maturity) * payoff;
    }

    const double stdDev = sigma * std::sqrt(maturity);
    const double d1 = (std::log(spot / strike)
                       + (rate - dividend + 0.5 * sigma * sigma) * maturity) / stdDev;
    const double d2 = d1 - stdDev;

    const double forwardValue = spot * std::exp(-dividend * maturity);
    const double discountedStrike = strike * market.discount(maturity);

    const double call = forwardValue * normalCdf(d1) - discountedStrike * normalCdf(d2);
    if (type == OptionType::Call) {
        return call;
    }
    return call - forwardValue + discountedStrike;
}
