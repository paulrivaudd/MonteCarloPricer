#pragma once

// Market inputs for pricing: spot, rate and dividend yield.
// The interface is immutable: every accessor is const and nothing mutates the
// object after construction. Volatility deliberately does NOT live here -- it
// belongs to the model, since a stochastic-volatility model has no single
// volatility number to store.
class MarketDataContext {
public:
    MarketDataContext(double spot, double rate, double dividend);

    double spot() const;
    double rate() const;
    double dividend() const;

    // exp(-rate * t). Requires t finite and >= 0; discount(0) == 1.
    double discount(double t) const;

private:
    double spot_;
    double rate_;
    double dividend_;
};
