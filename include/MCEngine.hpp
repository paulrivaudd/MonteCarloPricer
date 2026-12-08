#pragma once
#include "PathGenerator.hpp"
#include "PathPricer.hpp"
#include "Statistics.hpp"
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <vector>

class MCEngine {
public:
    // Fewer than 2 paths leaves the sample variance undefined, so the engine
    // refuses the count up front rather than failing later in Statistics.
    explicit MCEngine(std::size_t nPaths): m_nPaths(nPaths) {
        if (nPaths < 2) {
            throw std::invalid_argument("MCEngine: nPaths must be at least 2");
        }
    }
    Statistics run(const Model& model, const MarketDataContext& market,
        const std::vector<double>& grid,
        const PathPricer& pathPricer, std::uint64_t seed) const {
            PathGenerator gen(model, market, grid, seed);
            Statistics stat;
            for (std::size_t i = 0; i< m_nPaths; ++i) {
                stat.add(pathPricer.presentValue(gen.nextPath()));
            }
        return stat;
        }
private:
    std::size_t m_nPaths;
};

