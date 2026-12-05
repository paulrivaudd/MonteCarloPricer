#pragma once
#include "MarketDataContext.hpp"
#include "Option.hpp"
#include <cmath>
#include <stdexcept>

class PathPricer {
public:
    PathPricer(const Option& option, const MarketDataContext& market): m_option (option), m_market (market){}
    double presentValue(const Path& path) const {
        double pv = 0.0;
        for (const Cashflow& cf : m_option.cashflows(path)) {
            pv += cf.amount*m_market.discount(cf.paymentTime);
        }
        return pv;
    }
private:
    const Option& m_option;
    const MarketDataContext& m_market;    
};
