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

#include "AsianOption.hpp"
#include "BlackScholesAnalytics.hpp"
#include "BlackScholesModel.hpp"
#include "MarketDataContext.hpp"
#include "Path.hpp"
#include "PathGenerator.hpp"
#include "StandardOption.hpp"
#include "TimeGrid.hpp"
#include "MCEngine.hpp"
#include "MonteCarloPricer.hpp"
#include "PathPricer.hpp"
#include "Statistics.hpp"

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
            const double analytic = blackScholesPrice(market, testCase.strike, maturity,
                                                      vol, testCase.type);
            checkClose(mc, analytic, 0.12, testCase.label);
        }
    }

    std::printf("\n6. Step-size independence (exact scheme, no discretization bias)\n");
    {
        const int nPaths = 200000;
        const double analytic =
            blackScholesPrice(market, 100.0, maturity, vol, OptionType::Call);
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

    std::printf("\n11. Statistics\n");
    {
        // The brief's worked example: 1, 2, 3.
        Statistics stats;
        stats.add(1.0);
        stats.add(2.0);
        stats.add(3.0);
        check(stats.count() == 3u, "count() counts the observations");
        checkClose(stats.mean(), 2.0, 1e-12, "mean of 1, 2, 3");
        checkClose(stats.sampleVariance(), 1.0, 1e-12, "sampleVariance divides by N-1");
        checkClose(stats.standardError(), std::sqrt(1.0 / 3.0), 1e-12,
                   "standardError = sqrt(s2/N)");

        // Welford must stay accurate when the mean dwarfs the spread -- the
        // case that sinks the naive sum-of-squares formula.
        {
            Statistics shifted;
            const double offset = 1e9;
            for (double x : {1.0, 2.0, 3.0}) shifted.add(offset + x);
            checkClose(shifted.sampleVariance(), 1.0, 1e-6,
                       "variance survives a 1e9 offset");
        }

        // An empty or single-observation sample has no variance to report.
        {
            Statistics empty;
            checkThrows([&] { empty.mean(); }, "mean() with no observation throws");
            checkThrows([&] { empty.sampleVariance(); }, "sampleVariance() of 0 throws");
            Statistics one;
            one.add(1.0);
            checkThrows([&] { one.sampleVariance(); }, "sampleVariance() of 1 throws");
            checkThrows([&] { one.standardError(); }, "standardError() of 1 throws");
        }
        checkThrows([] { Statistics().add(std::nan("")); }, "add(NaN) throws");
    }

    std::printf("\n12. PathPricer discounting\n");
    {
        // One cashflow of 10 paid at t = 1 with r = 3%: PV = 10 exp(-0.03).
        const MarketDataContext flat(100.0, 0.03, 0.0);
        const StandardOption atTheMoney(1.0, 100.0, OptionType::Call);
        const PathPricer pricer(atTheMoney, flat);

        Path path;
        path.times = {0.0, 1.0};
        path.spots = {{100.0}, {110.0}};
        checkClose(pricer.presentValue(path), 10.0 * std::exp(-0.03), 1e-12,
                   "PV = amount x discount(paymentTime)");

        // Out of the money: no cashflow value, no PV.
        Path worthless;
        worthless.times = {0.0, 1.0};
        worthless.spots = {{100.0}, {90.0}};
        checkClose(pricer.presentValue(worthless), 0.0, 1e-12,
                   "a zero payoff discounts to zero");
    }

    std::printf("\n13. MCEngine and MonteCarloPricer\n");
    {
        // With vol = 0 the price is a number we can write down exactly:
        // exp(-rT) max(S0 exp((r-q)T) - K, 0). Any bias in the grid, the
        // discounting or the assembly shows up here with no MC noise.
        const double flatRate = 0.03;
        const MarketDataContext flat(100.0, flatRate, 0.0);
        const BlackScholesModel deterministic(0.0);
        const StandardOption atTheMoney(1.0, 100.0, OptionType::Call);

        const std::size_t paths = 1000;
        const PricingResult result =
            MonteCarloPricer(flat, atTheMoney, deterministic, paths, 42, 1.0 / 12).price();

        const double exact =
            std::exp(-flatRate) * std::max(100.0 * std::exp(flatRate) - 100.0, 0.0);
        checkClose(result.price, exact, 1e-10, "vol = 0 gives the discounted forward payoff");
        checkClose(result.standardError, 0.0, 1e-12, "identical paths have no standard error");
        check(result.nPaths == paths, "nPaths is reported back");

        // The engine must consume one generator, not restart it: a restarted
        // generator would report a zero standard error here too.
        {
            const BlackScholesModel diffusive(0.20);
            const PricingResult noisy =
                MonteCarloPricer(flat, atTheMoney, diffusive, paths, 42, 1.0 / 12).price();
            check(noisy.standardError > 0.0, "a diffusive model has a positive SE");
            const PricingResult repeat =
                MonteCarloPricer(flat, atTheMoney, diffusive, paths, 42, 1.0 / 12).price();
            check(repeat.price == noisy.price, "the same seed reproduces the price");
        }

        // A sample of fewer than two paths has no standard error to report.
        checkThrows([] { MCEngine(1); }, "MCEngine(1) throws");
        checkThrows([] { MCEngine(0); }, "MCEngine(0) throws");
    }

    std::printf("\n14. Analytic pricing and statistical validation\n");
    {
        // The brief's experiment: S0 = 100, K = 100, T = 1, r = 3%, q = 0,
        // sigma = 20%.
        const MarketDataContext bench(100.0, 0.03, 0.0);
        const double benchVol = 0.20;
        const double benchMaturity = 1.0;
        const double reference = 9.4134033839;

        const double analyticCall =
            blackScholesPrice(bench, 100.0, benchMaturity, benchVol, OptionType::Call);
        checkClose(analyticCall, reference, 1e-8, "ATM call matches the reference to 1e-8");

        // normalCdf is a distribution function: bounded, centred, symmetric.
        checkClose(normalCdf(0.0), 0.5, 1e-15, "normalCdf(0) = 1/2");
        checkClose(normalCdf(-8.0) + normalCdf(8.0), 1.0, 1e-15, "normalCdf is symmetric");
        check(normalCdf(-40.0) >= 0.0 && normalCdf(40.0) <= 1.0,
              "normalCdf stays inside [0, 1] in the tails");
        check(normalCdf(-8.0) > 0.0, "the far tail does not collapse to zero");

        // Put-call parity: C - P = S0 exp(-qT) - K exp(-rT), exactly, because
        // the put is built from the call. Checked on a dividend-paying market
        // so that the exp(-qT) term is actually exercised.
        {
            const MarketDataContext dividendPaying(100.0, 0.05, 0.02);
            for (double strike : {80.0, 100.0, 120.0}) {
                const double c = blackScholesPrice(dividendPaying, strike, benchMaturity,
                                                   benchVol, OptionType::Call);
                const double p = blackScholesPrice(dividendPaying, strike, benchMaturity,
                                                   benchVol, OptionType::Put);
                const double parity = dividendPaying.spot() * std::exp(-0.02 * benchMaturity)
                                      - strike * dividendPaying.discount(benchMaturity);
                checkClose(c - p, parity, 1e-12,
                           "parity at K = " + std::to_string(static_cast<int>(strike)));
            }
        }

        // sigma = 0: deterministic, and it must agree with what the engine
        // produces on the same inputs.
        {
            const double zeroVolAnalytic =
                blackScholesPrice(bench, 100.0, benchMaturity, 0.0, OptionType::Call);
            const double exact = bench.discount(benchMaturity)
                * std::max(100.0 * std::exp(0.03 * benchMaturity) - 100.0, 0.0);
            checkClose(zeroVolAnalytic, exact, 1e-12, "sigma = 0 discounts the forward payoff");

            const BlackScholesModel deterministic(0.0);
            const StandardOption call(benchMaturity, 100.0, OptionType::Call);
            const PricingResult mc =
                MonteCarloPricer(bench, call, deterministic, 1000, 1, 1.0 / 12).price();
            checkClose(mc.price, zeroVolAnalytic, 1e-10, "sigma = 0 agrees with the engine");

            // Deep out of the money with no diffusion: worth nothing.
            checkClose(blackScholesPrice(bench, 1e6, benchMaturity, 0.0, OptionType::Call),
                       0.0, 1e-12, "sigma = 0 far OTM call is worthless");
        }

        // The statistical test: |C_MC - C_BS| must sit inside 4 standard
        // errors. Fixed seed and path count, so this cannot fail at random --
        // it is a regression test on the engine, not a fresh experiment.
        {
            const BlackScholesModel diffusive(benchVol);
            const StandardOption call(benchMaturity, 100.0, OptionType::Call);
            const PricingResult mc =
                MonteCarloPricer(bench, call, diffusive, 100000, 20251208, 1.0 / 12).price();

            const double error = std::fabs(mc.price - analyticCall);
            std::printf("         MC %.6f  BS %.6f  SE %.6f  |err| %.6f  4xSE %.6f\n",
                        mc.price, analyticCall, mc.standardError, error,
                        4.0 * mc.standardError);
            check(error <= 4.0 * mc.standardError, "|C_MC - C_BS| <= 4 SE at N = 100k");
        }

        // SE must fall like 1/sqrt(N): quadrupling the paths halves it. Loose
        // bounds, since the SE is itself an estimate.
        {
            const BlackScholesModel diffusive(benchVol);
            const StandardOption call(benchMaturity, 100.0, OptionType::Call);
            const PricingResult coarse =
                MonteCarloPricer(bench, call, diffusive, 25000, 7, 1.0 / 12).price();
            const PricingResult fine =
                MonteCarloPricer(bench, call, diffusive, 100000, 7, 1.0 / 12).price();
            const double ratio = coarse.standardError / fine.standardError;
            checkClose(ratio, 2.0, 0.15, "4x the paths halves the standard error");
        }

        // Rejected inputs.
        checkThrows([&] { blackScholesPrice(bench, 0.0, 1.0, 0.2, OptionType::Call); },
                    "strike <= 0 throws");
        checkThrows([&] { blackScholesPrice(bench, 100.0, 0.0, 0.2, OptionType::Call); },
                    "maturity <= 0 throws");
        checkThrows([&] { blackScholesPrice(bench, 100.0, 1.0, -0.2, OptionType::Call); },
                    "negative sigma throws");
        checkThrows([&] { blackScholesPrice(bench, 100.0, 1.0, std::nan(""), OptionType::Call); },
                    "non-finite sigma throws");
        checkThrows([] { normalCdf(std::nan("")); }, "normalCdf(NaN) throws");
    }

    //Test for AsianOption : 
    std::printf("\n15. AsianOption\n");
    {
        //le sous-jacent vautt 110 en t=0.5 et 130 en t=1, la moyenne est de 
        //120, donc le payoff du call asiatique est (strike 100), 20 paye en t=1.
        const Path path{{0.0,0.5,1.0}, {{100.0},{110.0},{130.0}}};

        const AsianOption call(100.0, {0.5, 1.0});
        const std::vector<Cashflow> flows = call.cashflows(path);

        check(flows.size()==1, "one cashflow");
        checkClose(flows[0].amount, 20.0, 1e-12, "arithmetic average payoff");
        checkClose(flows[0].paymentTime, 1.0, 1e-12, "paid at the last observation date");


        //pareil pour le put on teste 
        const AsianOption put(130.0, {0.5,1.0}, OptionType::Put);
        const std::vector<Cashflow> putFlows = put.cashflows(path);
        checkClose(putFlows[0].amount, 10.0, 1e-12, "put pays K - avg");

        const AsianOption put100(100.0, {0.5,1.0}, OptionType::Put);
        checkClose(put100.cashflows(path)[0].amount, 0.0, 1e-12, "OTM put pays 0");

        //équivalence entre StandardOption et AsianOption en 1 date seulement 
        const AsianOption singleDate(100.0, {1.0});
        const StandardOption european(1.0, 100.0, OptionType::Call);
        check(singleDate.cashflows(path)[0].amount
                  == european.cashflows(path)[0].amount,
              "one date: Asian call equals the European call");
        check(singleDate.cashflows(path)[0].paymentTime
                  == european.cashflows(path)[0].paymentTime,
              "one date: same payment date");

        const AsianOption singleDatePut(100.0, {1.0}, OptionType::Put);
        const StandardOption europeanPut(1.0, 100.0, OptionType::Put);
        check(singleDatePut.cashflows(path)[0].amount
                  == europeanPut.cashflows(path)[0].amount,
              "one date: Asian put equals the European put");

        //polymorphisme illustré 
        const Option& asAbstract = singleDate;
        const Option& asEuropean = european;
        check(asAbstract.cashflows(path)[0].amount
                  == asEuropean.cashflows(path)[0].amount,
              "one date: equal through the abstract Option interface");

        //la parité par chemin 
        // L'identite max(A-K,0) - max(K-A,0) = A - K ne depend d'aucune
        // hypothese : elle vaut sur chaque chemin, pour tout strike. Les quatre
        // strikes couvrent les trois regimes -- call actif, put actif, et le
        // point mort ou les deux valent zero.
        const double average = 120.0;  // (110 + 130) / 2, calcule a la main
        for (double strike : {80.0, 100.0, 120.0, 130.0}) {
            const AsianOption c(strike, {0.5, 1.0});
            const AsianOption p(strike, {0.5, 1.0}, OptionType::Put);
            checkClose(c.cashflows(path)[0].amount - p.cashflows(path)[0].amount,
                       average - strike, 1e-12,
                       "path parity at K = " + std::to_string(static_cast<int>(strike)));
        }
        // le meme MonteCarloPricer, sans modification, price un produit path-dependent.
        // Avec sigma = 0 le chemin est deterministe, donc la moyenne et le prix s'ecrivent.
        {
            const MarketDataContext flat(100.0, 0.03, 0.0);
            const BlackScholesModel deterministic(0.0);
            const std::vector<double> dates{0.25, 0.5, 0.75, 1.0};
            const AsianOption asian(100.0, dates);

            // L'attendu est recalcule ici, independamment du produit.
            double forwardSum = 0.0;
            for (double t : dates) {
                forwardSum += 100.0 * std::exp(0.03 * t);
            }
            const double expectedAverage =
                forwardSum / static_cast<double>(dates.size());
            const double expected =
                flat.discount(1.0) * std::max(expectedAverage - 100.0, 0.0);

            const PricingResult result =
                MonteCarloPricer(flat, asian, deterministic, 1000, 7, 1.0 / 252).price();
            checkClose(result.price, expected, 1e-10,
                       "sigma = 0 Asian price is deterministic");
            checkClose(result.standardError, 0.0, 1e-12,
                       "identical paths have no standard error");

            // Averaging reduces the variance of the effective underlying, so
            // the Asian must be cheaper than the European of the same strike
            // and maturity. This is the only check that prices the Asian under
            // genuine diffusion: with vol = 0 every path is identical.
            const BlackScholesModel diffusive(0.20);
            const PricingResult mc =
                MonteCarloPricer(flat, asian, diffusive, 20000, 20251208, 1.0 / 252).price();
            check(std::isfinite(mc.price) && mc.price > 0.0,
                  "the engine prices the Asian: finite and positive");
            check(mc.nPaths == 20000u, "nPaths is reported back");

            const double euro =
                blackScholesPrice(flat, 100.0, 1.0, 0.20, OptionType::Call);
            check(mc.price < euro,
                  "averaging makes the Asian cheaper than the European");
        }

        // Rejected inputs. The t = 0 case is the load-bearing one: the pricing
        // rule says the average must not include S0, and refusing t = 0 in the
        // constructor is what makes that true by construction rather than by
        // convention.
        checkThrows([] { AsianOption(0.0, {1.0}); }, "strike <= 0 throws");
        checkThrows([] { AsianOption(std::nan(""), {1.0}); }, "non-finite strike throws");
        checkThrows([] { AsianOption(100.0, std::vector<double>{}); },
                    "empty observation times throws");
        checkThrows([] { AsianOption(100.0, {0.0, 1.0}); },
                    "an observation time at 0 throws");
        checkThrows([] { AsianOption(100.0, {-0.5, 1.0}); },
                    "a negative observation time throws");
        checkThrows([] { AsianOption(100.0, {std::nan(""), 1.0}); },
                    "a non-finite observation time throws");
        checkThrows([] { AsianOption(100.0, {1.0, 0.5}); },
                    "unsorted observation times throw");
        checkThrows([] { AsianOption(100.0, {0.5, 0.5, 1.0}); },
                    "duplicate observation times throw");
    }

    std::printf("\n%s  (%d checks, %d failed)\n",
                g_failures == 0 ? "ALL TESTS PASSED" : "TESTS FAILED",
                g_checks, g_failures);
    return g_failures == 0 ? 0 : 1;
}

