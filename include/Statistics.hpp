#pragma once
#include <cmath>
#include <cstddef>
#include <stdexcept>

class Statistics {
public:
    Statistics() : m_n(0.0), m_mean(0.0), m_meansquare(0.0){};
    void add(double x) {
        m_n ++;
        m_mean = m_mean + (x - m_mean)/m_n;
        m_meansquare = m_meansquare + (x - m_mean)* (x - m_mean);
    };
    std::size_t count() const {
        return m_n;
    };
    double mean() const {
        return m_mean;
    };
    double sampleVariance() const {
        return m_meansquare/(m_n - 1);
    };
    double standardError() const {
        return std::sqrt(sampleVariance()/m_n);
    };
private:
    std::size_t m_n;
    double m_mean;
    double m_meansquare;
};
