#pragma once
#include <cmath>
#include <cstddef>
#include <stdexcept>

// Running mean and variance of an independent sample, accumulated with
// Welford's method: one pass, no stored observations, and no catastrophic
// cancellation from subtracting two large sums of squares.
class Statistics {
public:
    Statistics() : m_n(0), m_mean(0.0), m_meansquare(0.0) {}

    void add(double x) {
        if (!std::isfinite(x)) {
            throw std::invalid_argument("Statistics::add: observation must be finite");
        }
        ++m_n;
        const double delta = x - m_mean;
        m_mean += delta / static_cast<double>(m_n);
        m_meansquare += delta * (x - m_mean); //Welford's method
    }

    std::size_t count() const {
        return m_n;
    }

    double mean() const {
        if (m_n == 0) {
            throw std::logic_error("Statistics::mean: no observation");
        }
        return m_mean;
    }

    double sampleVariance() const {
        if (m_n < 2) {
            throw std::logic_error("Statistics::sampleVariance: needs at least 2 observations");
        }
        return m_meansquare / static_cast<double>(m_n - 1);
    }

    double standardError() const {
        if (m_n < 2) {
            throw std::logic_error("Statistics::standardError: needs at least 2 observations");
        }
        return std::sqrt(sampleVariance() / static_cast<double>(m_n));
    }

private:
    std::size_t m_n;
    double m_mean;
    double m_meansquare;  // Sum of squared deviations from the running mean
};
