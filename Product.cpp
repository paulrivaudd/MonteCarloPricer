#include "Product.h"

#include <algorithm>
#include <stdexcept>

std::vector<std::chrono::year_month_day> StandardOption::observationTimes() const {
    return { m_maturityDate };
}

std::vector<Cashflow> StandardOption::cashflows(const Path& path) const {
    if (path.spots.size() != path.dates.size()) {
        throw std::invalid_argument("Path dates and spots must have the same size");
    }

    for (std::size_t i = 0; i < path.dates.size(); ++i) {
        if (path.dates[i] == m_maturityDate) {
            double spotPrice = path.spots[i];
            double amount = 0.0;
            if (m_optionType == OptionType::Call) {
                amount = std::max(spotPrice - m_strike, 0.0);
            } else {
                amount = std::max(m_strike - spotPrice, 0.0);
            }
            return { Cashflow{m_maturityDate, amount} };
        }
    }
    throw std::runtime_error("Maturity date not found in path");
}
