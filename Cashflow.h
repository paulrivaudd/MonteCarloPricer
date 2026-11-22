#pragma once

#include <chrono>

struct Cashflow {
    std::chrono::year_month_day paymentDate;
    double amount;
};
