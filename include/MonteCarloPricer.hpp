#pragma once
#include "MarketDataContext.hpp"
#include "Model.hpp"
#include "Option.hpp"
#include <cstddef>
#include <cstdint>

struct PricingResult {
    double price;
    double standardError;
    std::size_t nPaths;
};

class MonteCarloPricer {
public:
    MonteCarloPricer(const MarketDataContext& market,
        const Option& option, const Model& model,
        std::size_t nPaths, std::uint64_t seed, double maxDt);
    PricingResult price() const;
private:
    const MarketDataContext& m_market;
    const Option& m_option;
    const Model& m_model;
    std::size_t m_nPaths;
    std::uint64_t m_seed;
    double m_maxDt;
};
