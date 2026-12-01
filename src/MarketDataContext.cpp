#include "MarketDataContext.hpp"

#include <cmath>
#include <stdexcept>

MarketDataContext::MarketDataContext(double spot, double rate, double dividend)
    : spot_(spot), rate_(rate), dividend_(dividend) {
    // Negative rates and dividend yields are legitimate; a non-finite input
    // or a non-positive spot is not.
    if (!std::isfinite(spot) || !std::isfinite(rate) || !std::isfinite(dividend)) {
        throw std::invalid_argument("MarketDataContext: parameters must be finite");
    }
    if (spot <= 0.0) {
        throw std::invalid_argument("MarketDataContext: spot must be positive");
    }
}

double MarketDataContext::spot() const {
    return spot_;
}

double MarketDataContext::rate() const {
    return rate_;
}

double MarketDataContext::dividend() const {
    return dividend_;
}

double MarketDataContext::discount(double t) const {
    if (!std::isfinite(t) || t < 0.0) {
        throw std::invalid_argument("MarketDataContext::discount: t must be finite and >= 0");
    }
    return std::exp(-rate_ * t);
}
