// Tests for BlackScholesModel: checks the GBM evolution against known
// closed-form results. No test framework needed -- run the executable and
// check the exit code (0 = all passed).

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <random>
#include <string>
#include <vector>

#include "BlackScholesModel.h"
#include "MarketDataContext.h"
#include "Product.h"

namespace {

int g_failures = 0;
int g_checks = 0;

void check(bool condition, const std::string& name) {
    ++g_checks;
    if (condition) {
        std::printf("  [ ok ] %s\n", name.c_str());
    } else {
        ++g_failures;
        std::printf("  [FAIL] %s\n", name.c_str());
    }
}

void checkClose(double got, double expected, double tol, const std::string& name) {
    ++g_checks;
    const double diff = std::fabs(got - expected);
    if (diff <= tol) {
        std::printf("  [ ok ] %-40s got %12.6f  expected %12.6f\n",
                    name.c_str(), got, expected);
    } else {
        ++g_failures;
        std::printf("  [FAIL] %-40s got %12.6f  expected %12.6f  (diff %.6f > tol %.6f)\n",
                    name.c_str(), got, expected, diff, tol);
    }
}

// Standard normal CDF.
double normalCdf(double x) {
    return 0.5 * std::erfc(-x / std::sqrt(2.0));
}

// Closed-form Black-Scholes price, used as the reference for the Monte Carlo.
double blackScholesPrice(double spot, double strike, double rate, double dividend,
                         double vol, double maturity, OptionType type) {
    const double stdDev = vol * std::sqrt(maturity);
    const double d1 = (std::log(spot / strike)
                       + (rate - dividend + 0.5 * vol * vol) * maturity) / stdDev;
    const double d2 = d1 - stdDev;

    const double discountedSpot = spot * std::exp(-dividend * maturity);
    const double discountedStrike = strike * std::exp(-rate * maturity);

    if (type == OptionType::Call) {
        return discountedSpot * normalCdf(d1) - discountedStrike * normalCdf(d2);
    }
    return discountedStrike * normalCdf(-d2) - discountedSpot * normalCdf(-d1);
}

// Simulate to maturity in nSteps steps and return the mean discounted payoff.
double monteCarloPrice(const BlackScholesModel& model, const MarketDataContext& market,
                       double strike, double maturity, OptionType type,
                       int nPaths, int nSteps, std::uint64_t seed) {
    std::mt19937_64 rng(seed);
    std::normal_distribution<double> gaussian(0.0, 1.0);

    const double dt = maturity / nSteps;
    std::vector<double> z(static_cast<std::size_t>(model.nFactors()));
    double payoffSum = 0.0;

    for (int path = 0; path < nPaths; ++path) {
        State state = model.initialState(market);
        for (int step = 0; step < nSteps; ++step) {
            for (double& value : z) {
                value = gaussian(rng);
            }
            model.evolve(state, step * dt, dt, z, market);
        }

        const double terminalSpot = model.observables(state)[0];
        const double payoff = (type == OptionType::Call)
            ? std::max(terminalSpot - strike, 0.0)
            : std::max(strike - terminalSpot, 0.0);
        payoffSum += payoff;
    }

    return std::exp(-market.getInterestRate() * maturity) * payoffSum / nPaths;
}

}  // namespace

int main() {
    const double spot = 100.0;
    const double vol = 0.20;
    const double rate = 0.05;
    const double dividend = 0.02;
    const double maturity = 1.0;

    const MarketDataContext market(spot, vol, rate, dividend);
    const BlackScholesModel model(vol);

    std::printf("1. Basic interface\n");
    check(model.nFactors() == 1, "nFactors() == 1 for one-factor GBM");

    State initial = model.initialState(market);
    check(initial.values.size() == 1, "initialState has one component");
    checkClose(initial.values[0], spot, 1e-12, "initialState starts at market spot");
    checkClose(model.observables(initial)[0], spot, 1e-12, "observables exposes the spot");

    std::printf("\n2. Deterministic evolution (exact, no Monte Carlo)\n");
    {
        // With z = 0 the exact log-Euler step is S * exp((r - q - sigma^2/2) * dt).
        State state = model.initialState(market);
        const std::vector<double> z{0.0};
        model.evolve(state, 0.0, maturity, z, market);
        const double expected = spot * std::exp((rate - dividend - 0.5 * vol * vol) * maturity);
        checkClose(state.values[0], expected, 1e-10, "z = 0 gives the median path");
    }
    {
        // Zero volatility must grow the spot at exactly the risk-free drift.
        const BlackScholesModel deterministic(0.0);
        State state = deterministic.initialState(market);
        const std::vector<double> z{1.5};  // shock must be ignored when vol = 0
        deterministic.evolve(state, 0.0, maturity, z, market);
        const double expected = spot * std::exp((rate - dividend) * maturity);
        checkClose(state.values[0], expected, 1e-10, "vol = 0 grows at r - q, ignores z");
    }
    {
        // dt = 0 must leave the state untouched.
        State state = model.initialState(market);
        const std::vector<double> z{2.0};
        model.evolve(state, 0.0, 0.0, z, market);
        checkClose(state.values[0], spot, 1e-12, "dt = 0 is a no-op");
    }
    {
        // The spot can never go negative under GBM, even on a huge down shock.
        State state = model.initialState(market);
        const std::vector<double> z{-10.0};
        model.evolve(state, 0.0, maturity, z, market);
        check(state.values[0] > 0.0, "spot stays positive on a -10 sigma shock");
    }

    std::printf("\n3. Martingale property (discounted forward)\n");
    {
        // E[S_T] must equal the forward S_0 * exp((r - q) * T).
        std::mt19937_64 rng(20261128);
        std::normal_distribution<double> gaussian(0.0, 1.0);
        const int nPaths = 400000;
        double spotSum = 0.0;
        for (int path = 0; path < nPaths; ++path) {
            State state = model.initialState(market);
            const std::vector<double> z{gaussian(rng)};
            model.evolve(state, 0.0, maturity, z, market);
            spotSum += state.values[0];
        }
        const double forward = spot * std::exp((rate - dividend) * maturity);
        checkClose(spotSum / nPaths, forward, 0.20, "E[S_T] matches the forward price");
    }

    std::printf("\n4. Monte Carlo vs closed-form Black-Scholes\n");
    {
        const int nPaths = 200000;
        struct Case { double strike; OptionType type; const char* label; };
        const Case cases[] = {
            {100.0, OptionType::Call, "ATM call"},
            {100.0, OptionType::Put,  "ATM put"},
            { 80.0, OptionType::Call, "ITM call (K = 80)"},
            {120.0, OptionType::Call, "OTM call (K = 120)"},
            {120.0, OptionType::Put,  "ITM put (K = 120)"},
        };

        for (const Case& testCase : cases) {
            const double mc = monteCarloPrice(model, market, testCase.strike, maturity,
                                              testCase.type, nPaths, 1, 42);
            const double analytic = blackScholesPrice(spot, testCase.strike, rate, dividend,
                                                      vol, maturity, testCase.type);
            checkClose(mc, analytic, 0.12, testCase.label);
        }
    }

    std::printf("\n5. Step-size independence (exact scheme, no discretization bias)\n");
    {
        const int nPaths = 200000;
        const double analytic = blackScholesPrice(spot, 100.0, rate, dividend, vol,
                                                  maturity, OptionType::Call);
        for (int nSteps : {1, 12, 252}) {
            const double mc = monteCarloPrice(model, market, 100.0, maturity,
                                              OptionType::Call, nPaths, nSteps, 7);
            checkClose(mc, analytic, 0.12,
                       "ATM call with " + std::to_string(nSteps) + " step(s)");
        }
    }

    std::printf("\n6. End-to-end through Path and StandardOption\n");
    {
        using namespace std::chrono;
        const year_month_day maturityDate = 2027y / November / 28d;
        const StandardOption option(100.0, OptionType::Call, maturityDate);

        State state = model.initialState(market);
        const std::vector<double> z{1.0};
        model.evolve(state, 0.0, maturity, z, market);

        Path path;
        path.dates = {maturityDate};
        path.spots = {model.observables(state)[0]};

        const std::vector<Cashflow> cashflows = option.cashflows(path);
        check(cashflows.size() == 1, "one cashflow at maturity");
        checkClose(cashflows[0].amount, std::max(path.spots[0] - 100.0, 0.0), 1e-12,
                   "cashflow equals the call payoff");
        check(cashflows[0].paymentDate == maturityDate, "cashflow dated at maturity");
    }

    std::printf("\n%s  (%d checks, %d failed)\n",
                g_failures == 0 ? "ALL TESTS PASSED" : "TESTS FAILED",
                g_checks, g_failures);
    return g_failures == 0 ? 0 : 1;
}
