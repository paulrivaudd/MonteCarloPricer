#include "PathGenerator.hpp"

#include <stdexcept>
#include <algorithm>

PathGenerator::PathGenerator(const Model& model,
                             const MarketDataContext& market,
                             std::vector<double> grid,
                             std::uint64_t seed)
    : model_(model),
      market_(market),
      grid_(std::move(grid)),
      rng_(seed) {
    if (grid_.size() < 2 or grid_.front() != 0.0 ) {
        throw std::invalid_argument("PathGenerator: grid must be non-empty and start with 0.0"); 
    };
    if (std::is_sorted(grid_.begin(), grid_.end()) == false) {
        throw std::invalid_argument("PathGenerator: grid must be sorted in ascending order");
    };
    if (std::adjacent_find(grid_.begin(), grid_.end()) != grid_.end()) {
        throw std::invalid_argument("PathGenerator: grid must not contain duplicates");
    };
};
      
Path PathGenerator::nextPath() {
    const std::size_t nSteps = grid_.size() - 1;
    const std::size_t nFactors = model_.nFactors();
    std::vector<double> z(nFactors);
    State state = model_.initialState(market_);
    Path path;
    path.times = grid_;
    path.spots.resize(nSteps + 1);
    path.spots[0] = model_.observables(state);
    for (std::size_t i = 0; i < nSteps; ++i) {
        const double t = grid_[i];
        const double dt = grid_[i + 1] - t;
        z.clear();
        for (std::size_t j = 0; j < nFactors; ++j) {
            z.push_back(normal_(rng_));
        };
        model_.evolve(state, t, dt, z, market_);
        path.spots[i + 1] = model_.observables(state);
    };
    return path;
};