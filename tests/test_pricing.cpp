// Tests for the pricing library. No test framework needed -- run the
// executable and check the exit code (0 = all passed).
//
// Tolerances on the Monte Carlo sections are roughly 3x the standard error for
// the given path count, and every seed is fixed, so the suite is
// deterministic. Reducing the path counts means widening the tolerances.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

#include "BlackScholesModel.hpp"
#include "MarketDataContext.hpp"
#include "Path.hpp"
#include "PathGenerator.hpp"
#include "StandardOption.hpp"
#include "TimeGrid.hpp"
#include "MonteCarloPricer.hpp"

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

// The brief requires non-finite parameters, inconsistent dimensions and
// invalid dates to raise a C++ exception, so that is worth asserting directly.
template <typename Callable>
void checkThrows(Callable&& callable, const std::string& name) {
    ++g_checks;
    bool threw = false;
    try {
        callable();
    } catch (const std::exception&) {
        threw = true;
    }
    if (threw) {
        std::printf("  [ ok ] %s\n", name.c_str());
    } else {
        ++g_failures;
        std::printf("  [FAIL] %s  (expected an exception, none thrown)\n", name.c_str());
    }
}

// Standard normal CDF.
double normalCdf(double x) {
    return 0.5 * std::erfc(-x / std::sqrt(2.0));
}

// Closed-form Black-Scholes price, used as the reference for the Monte Carlo.
// Implemented independently of the model, so that a mistake in the simulation
// cannot cancel against an identical mistake in the reference.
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
// This is the loop MCEngine takes over in exercise 5.
double monteCarloPrice(const BlackScholesModel& model, const MarketDataContext& market,
                       double strike, double maturity, OptionType type,
                       int nPaths, int nSteps, std::uint64_t seed) {
    std::mt19937_64 rng(seed);
    std::normal_distribution<double> gaussian(0.0, 1.0);

    const double dt = maturity / nSteps;
    std::vector<double> z(model.nFactors());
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

    return market.discount(maturity) * payoffSum / nPaths;
}

}  // namespace
int main() {
const BlackScholesModel BSM(0.2);
const StandardOption call(1,100, OptionType::Call);
const MarketDataContext mdc(100, 0.0, 0.0);
const auto result = MonteCarloPricer(mdc, call, BSM, 10000, 8, 0.1).price();
std::printf("%f\n", result.price);
}




/*
int main() {
    const double spot = 100.0;
    const double vol = 0.20;
    const double rate = 0.05;
    const double dividend = 0.02;
    const double maturity = 1.0;

    const MarketDataContext market(spot, rate, dividend);
    const BlackScholesModel model(vol);

    std::printf("1. MarketDataContext contract\n");
    checkClose(market.spot(), spot, 1e-12, "spot() returns S0");
    checkClose(market.rate(), rate, 1e-12, "rate() returns r");
    checkClose(market.dividend(), dividend, 1e-12, "dividend() returns q");
    checkClose(market.discount(0.0), 1.0, 1e-12, "discount(0) == 1");
    checkClose(market.discount(2.0), std::exp(-rate * 2.0), 1e-12,
               "discount(t) == exp(-r t)");
    {
        // Negative rates and dividend yields are legitimate market inputs.
        const MarketDataContext negative(100.0, -0.01, -0.005);
        checkClose(negative.discount(1.0), std::exp(0.01), 1e-12,
                   "negative rate allowed, discount > 1");
    }
    checkThrows([] { MarketDataContext(0.0, 0.05, 0.02); }, "spot <= 0 throws");
    checkThrows([] { MarketDataContext(100.0, std::nan(""), 0.02); },
                "non-finite rate throws");
    checkThrows([&market] { market.discount(-1.0); }, "discount(t < 0) throws");

    std::printf("\n2. Basic model interface\n");
    check(model.nFactors() == 1u, "nFactors() == 1 for one-factor GBM");

    State initial = model.initialState(market);
    check(initial.values.size() == 1, "initialState has one component");
    checkClose(initial.values[0], spot, 1e-12, "initialState starts at market spot");
    checkClose(model.observables(initial)[0], spot, 1e-12, "observables exposes the spot");

    std::printf("\n3. Deterministic evolution (exact, no Monte Carlo)\n");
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
    {
        State state = model.initialState(market);
        const std::vector<double> none;
        checkThrows([&] { model.evolve(state, 0.0, maturity, none, market); },
                    "evolve with too few normal draws throws");
    }

    std::printf("\n4. Martingale property (discounted forward)\n");
    {
        // E[S_T] must equal the forward S_0 * exp((r - q) * T). This is what
        // catches a missing or sign-flipped Ito correction.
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

    std::printf("\n5. Monte Carlo vs closed-form Black-Scholes\n");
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

    std::printf("\n6. Step-size independence (exact scheme, no discretization bias)\n");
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

    std::printf("\n7. Path lookup\n");
    {
        const Path path{{0.0, 0.5, 1.0}, {{100.0}, {104.0}, {110.0}}};
        checkClose(path.spotAt(0.0), 100.0, 1e-12, "spotAt finds t = 0");
        checkClose(path.spotAt(1.0), 110.0, 1e-12, "spotAt finds the last date");
        checkClose(path.spotAt(0.5 + 1e-11), 104.0, 1e-12, "spotAt tolerates 1e-11 drift");
        checkThrows([&] { path.spotAt(0.75); }, "spotAt on a missing date throws");
        checkThrows([&] { path.spotAt(1.0, 1); }, "spotAt on a missing asset throws");

        const Path ragged{{0.0, 0.5}, {{100.0}}};
        checkThrows([&] { ragged.spotAt(0.0); }, "inconsistent dimensions throw");
    }

    std::printf("\n8. End-to-end through Path and StandardOption\n");
    {
        const StandardOption call(maturity, 100.0, OptionType::Call);
        check(call.observationTimes().size() == 1, "one observation date");
        checkClose(call.observationTimes()[0], maturity, 1e-12, "observed at maturity");

        State state = model.initialState(market);
        const std::vector<double> z{1.0};
        model.evolve(state, 0.0, maturity, z, market);
        const double terminalSpot = model.observables(state)[0];

        const Path path{{maturity}, {{terminalSpot}}};
        const std::vector<Cashflow> cashflows = call.cashflows(path);
        check(cashflows.size() == 1, "one cashflow at maturity");
        checkClose(cashflows[0].amount, std::max(terminalSpot - 100.0, 0.0), 1e-12,
                   "cashflow equals the call payoff");
        checkClose(cashflows[0].paymentTime, maturity, 1e-12, "cashflow dated at maturity");

        // A put on the same path must pay the mirrored payoff.
        const StandardOption put(maturity, 100.0, OptionType::Put);
        checkClose(put.cashflows(path)[0].amount, std::max(100.0 - terminalSpot, 0.0), 1e-12,
                   "put pays the mirrored payoff");

        // A product must refuse a path that was not simulated on its dates.
        const Path wrongDates{{0.5}, {{terminalSpot}}};
        checkThrows([&] { call.cashflows(wrongDates); },
                    "cashflows on a path missing maturity throws");
    }

    std::printf("\n9. Time grid\n");
    {
        const double daily = 1.0 / 252;

        // The structural invariants hold whatever the input, so they are
        // asserted through one helper applied to several schedules.
        const auto checkGrid = [](const std::vector<double>& observations,
                                  double maxDt, const std::string& label) {
            const std::vector<double> grid = buildTimeGrid(observations, maxDt);

            check(!grid.empty() && grid.front() == 0.0, label + ": starts at exactly 0");

            bool increasing = true;
            double worstGap = 0.0;
            for (std::size_t i = 1; i < grid.size(); ++i) {
                if (grid[i] <= grid[i - 1]) increasing = false;
                worstGap = std::max(worstGap, grid[i] - grid[i - 1]);
            }
            check(increasing, label + ": strictly increasing");
            // Relative slack of 1e-12 only to absorb one ULP on the subtraction.
            check(worstGap <= maxDt * (1.0 + 1e-12), label + ": every gap <= maxDt");

            // "Preserve the observation dates exactly" means bit-exact. Testing
            // this with a tolerance would let a computed endpoint pass and leave
            // spotAt's 1e-10 window carrying the difference.
            bool allExact = true;
            for (double t : observations) {
                bool found = false;
                for (double g : grid) {
                    if (g == t) { found = true; break; }
                }
                if (!found) allExact = false;
            }
            check(allExact, label + ": observation times preserved bit-exactly");
        };

        checkGrid({1.0}, daily, "single date");
        checkGrid({1.0, 0.5, 1.5, 0.5}, daily, "unsorted with duplicate");
        checkGrid({0.5, 1.0, 1.5, 2.0, 2.5, 3.0}, daily, "autocall schedule");
        // Deliberately awkward values: these are what expose an endpoint produced
        // by arithmetic instead of copied from the input.
        checkGrid({0.35694979686039968, 0.72534153469919271, 2.9173}, daily,
                  "irregular dates");
        checkGrid({0.1234567}, 0.013, "maxDt not dividing the gap");

        // Exact sizes, on cases small enough to state by hand.
        const std::vector<double> coarse = buildTimeGrid({1.0}, 2.0);
        check(coarse.size() == 2, "maxDt beyond the horizon gives just {0, T}");
        check(coarse[1] == 1.0, "coarse grid ends exactly at T");

        const std::vector<double> oneYear = buildTimeGrid({1.0}, daily);
        check(oneYear.size() == 253, "1 year at 1/252 gives 253 points");
        check(oneYear.back() == 1.0, "daily grid ends exactly at T");

        const std::vector<double> autocall =
            buildTimeGrid({0.5, 1.0, 1.5, 2.0, 2.5, 3.0}, daily);
        check(autocall.size() == 757, "3-year autocall schedule gives 757 points");

        // Duplicates collapse to one entry.
        const std::vector<double> deduped = buildTimeGrid({0.5, 0.5, 0.5}, daily);
        int halves = 0;
        for (double g : deduped) {
            if (g == 0.5) ++halves;
        }
        check(halves == 1, "a repeated observation time appears once");

        // Rejected inputs.
        checkThrows([&] { buildTimeGrid({}, daily); }, "empty observation times throws");
        checkThrows([&] { buildTimeGrid({1.0}, 0.0); }, "maxDt == 0 throws");
        checkThrows([&] { buildTimeGrid({1.0}, -0.1); }, "negative maxDt throws");
        checkThrows([&] { buildTimeGrid({1.0}, std::nan("")); }, "non-finite maxDt throws");
        checkThrows([&] { buildTimeGrid({-1.0}, daily); },
                    "negative observation time throws");
        checkThrows([&] { buildTimeGrid({0.0}, daily); },
                    "observation time at 0 throws");
        checkThrows([&] { buildTimeGrid({std::nan("")}, daily); },
                    "non-finite observation time throws");
    }

    std::printf("\n10. Path generation\n");
    {
        const double daily = 1.0 / 252;
        const std::vector<double> grid = buildTimeGrid({maturity}, daily);

        // Shape: a path must be a complete, well-formed table of observables.
        {
            PathGenerator generator(model, market, grid, 42);
            const Path path = generator.nextPath();

            check(path.times.size() == grid.size(), "times has one entry per grid point");
            check(path.spots.size() == path.times.size(),
                  "spots.size() == times.size()");
            check(path.times.back() == maturity,
                  "the grid's observation time survives into the path");

            // resize() leaves default-constructed rows behind, so an unwritten
            // step shows up here as an empty row rather than as a wrong number.
            bool rowsWellFormed = true;
            for (const std::vector<double>& row : path.spots) {
                if (row.size() != 1) rowsWellFormed = false;
            }
            check(rowsWellFormed, "every row holds exactly one asset, none empty");

            check(path.spots.front()[0] == spot, "the path starts at the market spot");

            bool valuesSane = true;
            for (const std::vector<double>& row : path.spots) {
                if (!std::isfinite(row[0]) || row[0] <= 0.0) valuesSane = false;
            }
            check(valuesSane, "every simulated spot is finite and positive");

            bool resolved = true;
            try {
                path.spotAt(maturity);
            } catch (const std::exception&) {
                resolved = false;
            }
            check(resolved, "spotAt finds the observation time on a generated path");
        }

        // With vol = 0 the path is deterministic: S(t) = S0*exp((r-q)t) at EVERY
        // grid point. This validates the whole stepping loop -- the t and dt
        // extraction, and that no interval is skipped or walked twice -- with no
        // Monte Carlo noise to hide behind.
        {
            const BlackScholesModel deterministic(0.0);
            PathGenerator generator(deterministic, market, grid, 7);
            const Path path = generator.nextPath();

            double worst = 0.0;
            for (std::size_t j = 0; j < path.times.size(); ++j) {
                const double expected =
                    spot * std::exp((rate - dividend) * path.times[j]);
                worst = std::max(worst, std::fabs(path.spots[j][0] - expected));
            }
            checkClose(worst, 0.0, 1e-9, "vol = 0 matches the forward at every point");
        }

        // Seeding: reproducible, and the stream must advance between calls.
        {
            PathGenerator a(model, market, grid, 123);
            PathGenerator b(model, market, grid, 123);
            PathGenerator c(model, market, grid, 999);

            const double firstA = a.nextPath().spots.back()[0];
            const double firstB = b.nextPath().spots.back()[0];
            const double firstC = c.nextPath().spots.back()[0];
            const double secondA = a.nextPath().spots.back()[0];

            check(firstA == firstB, "the same seed reproduces the same path");
            check(firstA != firstC, "a different seed gives a different path");
            check(firstA != secondA, "successive nextPath() calls advance the stream");
        }

        // Martingale through the generator: E[S_T] must equal the forward. A
        // mis-sized dt or a dropped step shows up as a biased mean. Monthly grid
        // and a fixed seed keep this cheap and deterministic.
        {
            const std::vector<double> monthly = buildTimeGrid({maturity}, 1.0 / 12);
            PathGenerator generator(model, market, monthly, 2024);
            const int nPaths = 20000;
            double terminalSum = 0.0;
            for (int i = 0; i < nPaths; ++i) {
                terminalSum += generator.nextPath().spots.back()[0];
            }
            const double forward = spot * std::exp((rate - dividend) * maturity);
            checkClose(terminalSum / nPaths, forward, 0.5,
                       "E[S_T] from generated paths matches the forward");
        }

        // Rejected grids.
        checkThrows([&] { PathGenerator(model, market, {0.0}, 1); },
                    "grid of a single point throws");
        checkThrows([&] { PathGenerator(model, market, {0.5, 1.0}, 1); },
                    "grid not starting at 0 throws");
        checkThrows([&] { PathGenerator(model, market, {0.0, 1.0, 0.5}, 1); },
                    "unsorted grid throws");
        checkThrows([&] { PathGenerator(model, market, {0.0, 0.5, 0.5, 1.0}, 1); },
                    "grid containing duplicates throws");
    }

    std::printf("\n%s  (%d checks, %d failed)\n",
                g_failures == 0 ? "ALL TESTS PASSED" : "TESTS FAILED",
                g_checks, g_failures);
    return g_failures == 0 ? 0 : 1;
}


*/

