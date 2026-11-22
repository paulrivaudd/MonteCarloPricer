#pragma once

class MarketDataContext {
    private :
        double m_spotPrice;
        double m_volatility;
        double m_interestRate;
        double m_dividendYield;
    
    public :
        MarketDataContext(double spotPrice, double volatility, double interestRate, double dividendYield);
        double getSpotPrice() const;
        double getVolatility() const;
        double getInterestRate() const;
        double getDividendYield() const;
};
