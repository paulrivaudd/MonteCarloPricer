#include "MonteCarloPricer.hpp"
#include "MCEngine.hpp"
#include "PathPricer.hpp"
#include "TimeGrid.hpp"
#include "Option.hpp"
#include "Model.hpp"
#include "PathGenerator.hpp"
#include "Path.hpp"
#include "State.hpp"

MonteCarloPricer::MonteCarloPricer(const MarketDataContext& market,
        const Option& option, const Model& model,
        std::size_t nPaths, std::uint64_t seed, double maxDt)
        : m_market(market), m_option(option),
        m_model(model), m_nPaths(nPaths), m_seed(seed), m_maxDt(maxDt) {}


PricingResult MonteCarloPricer::price() const {
    const auto grid=buildTimeGrid(m_option.observationTimes(), m_maxDt);
    const PathPricer pathpricer(m_option, m_market);
    const MCEngine engine(m_nPaths);
    const Statistics stat = engine.run(m_model, m_market, grid, pathpricer, m_seed);
    return {stat.mean(), stat.standardError(), stat.count()};
}