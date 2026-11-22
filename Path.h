#pragma once

#include <chrono>
#include <vector>

struct Path {
    std::vector<std::chrono::year_month_day> dates;
    std::vector<double> spots;
};
