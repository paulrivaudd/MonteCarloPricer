#pragma once

#include <vector>

#include "Cashflow.hpp"
#include "Option.hpp"
#include "Path.hpp"

// Arithmetic-average Asian call or put: the average runs over the observation
// dates only -- never S0 -- and the single cashflow is paid at the last of them.

class AsianOption final : public Option { 
public: 
    AsianOption(double strike, std::vector<double> observationTimes,
                OptionType type = OptionType::Call);
    std::vector<double> observationTimes() const override; 
    std::vector<Cashflow> cashflows(const Path& path) const override; 

private: 
    double strike_; 
    std::vector<double> times_;
    OptionType type_;

};