#pragma once

#include <cstddef>
#include <vector>
#include <random>
#include <cstdint>

#include "MarketDataContext.hpp"
#include "Model.hpp"
#include "Path.hpp"


class PathGenerator {
public:
    PathGenerator(const Model& model,
        const MarketDataContext& market,
        std::vector<double> grid, std::uint64_t seed);
    Path nextPath();
private:
    const Model& model_;
    const MarketDataContext& market_;
    std::vector<double> grid_;
    std::mt19937_64 rng_;
    std::normal_distribution<double> normal_{0.0, 1.0};
};

