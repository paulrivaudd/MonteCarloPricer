#include "MarketDataContext.h"
#include <stdexcept>

MarketDataContext::MarketDataContext(double spotPrice, double volatility, double interestRate, double dividendYield)
    {
        if (spotPrice <= 0.0) {
            throw std::invalid_argument("Spot price must be positive.");
        }
        if (volatility < 0.0) {
            throw std::invalid_argument("Volatility must be non-negative.");
        }
           
        m_spotPrice = spotPrice;
        m_volatility = volatility;
        m_interestRate = interestRate;
        m_dividendYield = dividendYield;
    }

double MarketDataContext::getSpotPrice() const
    {
        return m_spotPrice;
    }

double MarketDataContext::getVolatility() const
    {
        return m_volatility;
    }

double MarketDataContext::getInterestRate() const
    {
        return m_interestRate;
    }

double MarketDataContext::getDividendYield() const
    {
        return m_dividendYield;
    }

