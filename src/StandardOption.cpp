#include "StandardOption.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

StandardOption::StandardOption(double maturity, double strike, OptionType type)
    : maturity_(maturity), strike_(strike), type_(type) {
    if (!std::isfinite(maturity) || maturity <= 0.0) {
        throw std::invalid_argument("StandardOption: maturity must be finite and > 0");
    }
    if (!std::isfinite(strike) || strike <= 0.0) {
        throw std::invalid_argument("StandardOption: strike must be finite and > 0");
    }
}

std::vector<double> StandardOption::observationTimes() const {
    return {maturity_};
}

std::vector<Cashflow> StandardOption::cashflows(const Path& path) const {
    // Throws std::out_of_range if the path was not simulated on maturity.
    const double terminalSpot = path.spotAt(maturity_);

    const double amount = (type_ == OptionType::Call)
        ? std::max(terminalSpot - strike_, 0.0)
        : std::max(strike_ - terminalSpot, 0.0);

    return {Cashflow{maturity_, amount}};
}
