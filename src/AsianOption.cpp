#include "AsianOption.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>

AsianOption::AsianOption(double strike, std::vector<double> observationTimes,
                         OptionType type) {
    if (!std::isfinite(strike) || strike <= 0.0) {
        throw std::invalid_argument("AsianOption: strike must be finite and > 0");
    }
    if (observationTimes.empty()) {
        throw std::invalid_argument("AsianOption: observationTimes must be non-empty");
    }
    for (double t : observationTimes) {
        if (!std::isfinite(t) || t <= 0.0) {
            throw std::invalid_argument("AsianOption: observationTimes must be finite and > 0");
        }
    }
    if (!std::is_sorted(observationTimes.begin(), observationTimes.end())) {
        throw std::invalid_argument("AsianOption: observationTimes must be sorted in ascending order");
    }
    if (std::adjacent_find(observationTimes.begin(), observationTimes.end()) != observationTimes.end()) {
        throw std::invalid_argument("AsianOption: observationTimes must not contain duplicates");
    }

    strike_ = strike;
    times_ = std::move(observationTimes);
    type_ = type;
}

std::vector<double> AsianOption::observationTimes() const {
    return times_;
}

std::vector<Cashflow> AsianOption::cashflows(const Path& path) const {
    // Average over the observation dates only -- never S0, which is why t = 0
    // is refused in the constructor.
    double sum = 0.0;
    for (double t : times_) {
        // Throws std::out_of_range if the path was not simulated on this date.
        sum += path.spotAt(t, 0);
    }
    const double average = sum / static_cast<double>(times_.size());

    const double amount = (type_ == OptionType::Call)
        ? std::max(average - strike_, 0.0)
        : std::max(strike_ - average, 0.0);

    // One payment, at the last observation date.
    return {Cashflow{times_.back(), amount}};
}