#pragma once

#include <cstddef>
#include <vector>
#include <stdexcept>
#include <algorithm>
#include <cmath>
#include <limits>




inline std::vector<double> buildTimeGrid(
    std::vector<double> observationTimes, double maxDt) {
        if (observationTimes.empty()) {
            throw std::invalid_argument("Observation times must be non-empty"); };  
        if (maxDt <= 0.0) {
            throw std::invalid_argument("maxDt must be positive"); };
        if (std::isfinite(maxDt) == false) {
            throw std::invalid_argument("maxDt must be finite"); };
        for (std::size_t i = 0; i < observationTimes.size(); i++) {
            if (std::isfinite(observationTimes[i]) == false or observationTimes[i] <= 0.0) {
                throw std::invalid_argument("observationTimes must be finite and positive"); };
        };
        
    
        std::sort(observationTimes.begin(), observationTimes.end());
        observationTimes.erase(std::unique(observationTimes.begin(), observationTimes.end()), observationTimes.end());
        std::vector<double> grid;
        grid.push_back(0.0);
        double prevTime = 0.0;
        for (const auto& obsTime : observationTimes) {
            int nSteps = static_cast<int>(std::ceil((obsTime - prevTime) / maxDt));
            for (int step = 1; step < nSteps; ++step) {
                double timePoint = prevTime + step * (obsTime - prevTime) / nSteps;
                grid.push_back(timePoint);

            };
            grid.push_back(obsTime);
            prevTime = obsTime;
        };
        return grid;
        };