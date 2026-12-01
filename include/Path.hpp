#pragma once

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

// A simulated path: the observable prices only, never the model's internal
// state. times are increasing and include t = 0; spots.size() == times.size().
// The first (and, for a single-asset model, only) asset is index 0.
struct Path {
    std::vector<double> times;
    std::vector<std::vector<double>> spots;  // spots[date][asset]

    // Spot of `asset` at `time`. Matches a time within 1e-10, so a caller may
    // pass an observation time straight through without worrying about the
    // exact bit pattern the grid stored.
    double spotAt(double time, std::size_t asset = 0) const {
        if (spots.size() != times.size()) {
            throw std::invalid_argument("Path: spots and times must have the same size");
        }
        for (std::size_t j = 0; j < times.size(); ++j) {
            if (std::fabs(times[j] - time) <= 1e-10) {
                if (asset >= spots[j].size()) {
                    throw std::out_of_range("Path::spotAt: asset index out of range");
                }
                return spots[j][asset];
            }
        }
        throw std::out_of_range("Path::spotAt: time not found in path");
    }
};
