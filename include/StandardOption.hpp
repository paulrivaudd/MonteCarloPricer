#pragma once

#include <vector>

#include "Cashflow.hpp"
#include "Option.hpp"
#include "Path.hpp"

// European call or put: one observation, one cashflow, both at maturity.
class StandardOption final : public Option {
public:
    StandardOption(double maturity, double strike, OptionType type);

    std::vector<double> observationTimes() const override;
    std::vector<Cashflow> cashflows(const Path& path) const override;

private:
    double maturity_;
    double strike_;
    OptionType type_;
};
