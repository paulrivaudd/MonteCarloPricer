#pragma once

#include <chrono>
#include <vector>

#include "Path.h"
#include "Cashflow.h"

enum class OptionType { Call, Put };

class Product {
    public:
        virtual ~Product() = default;
        virtual std::vector<std::chrono::year_month_day> observationTimes() const = 0;
        virtual std::vector<Cashflow> cashflows(const Path& path) const = 0;
};

class StandardOption : public Product {
    public:
        StandardOption(double strike, OptionType optionType, std::chrono::year_month_day maturityDate)
            : m_maturityDate(maturityDate), m_strike(strike), m_optionType(optionType) {}

        std::vector<std::chrono::year_month_day> observationTimes() const override;
        std::vector<Cashflow> cashflows(const Path& path) const override;

    private:
        std::chrono::year_month_day m_maturityDate;
        double m_strike;
        OptionType m_optionType;
};
