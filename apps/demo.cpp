// Exercise 6 experiment: price the benchmark ATM call by Monte Carlo for
// growing path counts and compare against the closed form.
//
//   S0 = 100, K = 100, T = 1 year, r = 3%, q = 0, sigma = 20%
//   reference Call = 9.4134033839

#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <vector>

#include "BlackScholesAnalytics.hpp"
#include "BlackScholesModel.hpp"
#include "MarketDataContext.hpp"
#include "MonteCarloPricer.hpp"
#include "StandardOption.hpp"

int main() {
    const MarketDataContext market(100.0, 0.03, 0.0);
    const BlackScholesModel model(0.20);
    const StandardOption call(1.0, 100.0, OptionType::Call);

    const double vol = 0.20;
    const double maturity = 1.0;
    const double maxDt = 1.0 / 12;
    const std::uint64_t seed = 20251208;

    const double analytic = blackScholesPrice(market, 100.0, maturity, vol, OptionType::Call);

    std::printf("Black-Scholes closed form : %.10f\n", analytic);
    std::printf("Market  S0 %.2f  K %.2f  T %.2f  r %.4f  q %.4f  sigma %.2f  maxDt 1/%.0f\n\n",
                market.spot(), 100.0, maturity, market.rate(), market.dividend(),
                vol, 1.0 / maxDt);

    std::printf("%10s  %12s  %10s  %12s  %10s  %22s  %8s\n",
                "N", "MC price", "SE", "error", "error/SE", "95% interval", "time_ms");
    std::printf("%10s  %12s  %10s  %12s  %10s  %22s  %8s\n",
                "----------", "------------", "----------", "------------",
                "----------", "----------------------", "--------");

    struct Row { std::size_t nPaths; double price; double standardError; double ms; };
    std::vector<Row> rows;

    for (std::size_t nPaths : {1000u, 10000u, 100000u, 1000000u}) {
        const auto start = std::chrono::steady_clock::now();
        const PricingResult result =
            MonteCarloPricer(market, call, model, nPaths, seed, maxDt).price();
        const auto finish = std::chrono::steady_clock::now();

        const double ms =
            std::chrono::duration<double, std::milli>(finish - start).count();
        const double error = result.price - analytic;
        const double half = 1.96 * result.standardError;

        // The interval is around the MC estimate, so "covered" means the
        // closed form falls inside it -- the thing we actually want to see.
        const bool covered = std::fabs(error) <= half;

        std::printf("%10zu  %12.6f  %10.6f  %+12.6f  %10.2f  [%9.6f, %9.6f]%s  %8.1f\n",
                    result.nPaths, result.price, result.standardError, error,
                    error / result.standardError,
                    result.price - half, result.price + half,
                    covered ? " " : "*", ms);

        rows.push_back({result.nPaths, result.price, result.standardError, ms});
    }

    std::printf("\n(* = the closed form lies outside the 95%% interval)\n");

    // SE should fall like 1/sqrt(N): each 10x in N divides it by sqrt(10).
    std::printf("\nStandard error decay (expected ratio %.4f per 10x in N)\n",
                std::sqrt(10.0));
    std::printf("%10s  %10s  %10s  %12s\n", "N", "SE", "SE x sqrt(N)", "ratio vs prev");
    for (std::size_t i = 0; i < rows.size(); ++i) {
        const double scaled =
            rows[i].standardError * std::sqrt(static_cast<double>(rows[i].nPaths));
        if (i == 0) {
            std::printf("%10zu  %10.6f  %10.4f  %12s\n",
                        rows[i].nPaths, rows[i].standardError, scaled, "-");
        } else {
            std::printf("%10zu  %10.6f  %10.4f  %12.4f\n",
                        rows[i].nPaths, rows[i].standardError, scaled,
                        rows[i - 1].standardError / rows[i].standardError);
        }
    }
    std::printf("\nSE x sqrt(N) estimates the payoff's standard deviation: it should\n"
                "stay flat across the rows, which is what 1/sqrt(N) convergence means.\n");

    return 0;
}
