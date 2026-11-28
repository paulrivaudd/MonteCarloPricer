# MonteCarloPricer

A Monte Carlo pricer for equity derivatives, written in modern C++ (C++20).

> **Status: work in progress.** The product layer (option interface, paths, cashflows) and the
> model layer (Black–Scholes path simulation) are in place and tested against closed-form prices.
> The Monte Carlo engine that ties them together is not implemented yet. See the [roadmap](#roadmap).

## Design

The pricer separates **what a product pays** from **how paths are simulated**:

1. A product declares the dates on which it needs to observe the underlying (`observationTimes()`).
2. The engine simulates spot paths on those dates (`Path`).
3. For each path, the product returns the payments it generates (`cashflows(path)`), each with a payment date.
4. The engine discounts each cashflow to today and averages over all paths.

Because the engine only talks to the abstract `Product` interface (through a `const Product&`),
new payoffs can be added without touching the simulation code. The same holds on the other side:
it drives simulation through the abstract `Model` interface, so a new dynamics (local volatility,
stochastic volatility) can be dropped in without touching the products.

### The model interface

A `Model` is a state-space description of the dynamics, deliberately kept more general than a
single spot process so that multi-factor models fit the same interface later:

- `nFactors()` — how many independent Gaussian shocks one step consumes.
- `initialState(market)` — the state at time zero, built from market data.
- `evolve(state, t, dt, z, market)` — advance the state in place by `dt`, consuming `nFactors()`
  standard normal draws in `z`.
- `observables(state)` — project the state onto the quantities a product can see (currently the spot).

`BlackScholesModel` implements this as one-factor geometric Brownian motion, using the **exact**
log-Euler solution:

$$S_{t+\Delta t} = S_t \exp\!\left[\left(r - q - \tfrac{1}{2}\sigma^2\right)\Delta t + \sigma\sqrt{\Delta t}\, z\right]$$

This is the closed-form solution of the GBM SDE, not a discretization of it, so the step carries
no discretization bias: simulating one step to maturity and simulating 252 daily steps give the
same distribution. The test suite checks exactly that.

### Components

| File | Role |
|---|---|
| [`MarketDataContext.h`](MarketDataContext.h) | Market inputs: spot, volatility, interest rate, dividend yield (with input validation). |
| [`Models.h`](Models.h) | Abstract `Model` interface and the `State` it evolves. |
| [`BlackScholesModel.h`](BlackScholesModel.h) | One-factor geometric Brownian motion, exact log-Euler step. |
| [`Product.h`](Product.h) | Abstract `Product` interface and `StandardOption` (European call / put). |
| [`Path.h`](Path.h) | A simulated path: observation dates and the spot at each date. |
| [`Cashflow.h`](Cashflow.h) | A payment: payment date and amount. |
| [`test_models.cpp`](test_models.cpp) | Test suite for the model layer (see [Tests](#tests)). |

Dates use the C++20 calendar type `std::chrono::year_month_day`.

### Example

Pricing a European call by hand, before the engine exists:

```cpp
using namespace std::chrono;

const MarketDataContext market(100.0, 0.20, 0.05, 0.02);  // spot, vol, r, q
const BlackScholesModel model(0.20);

std::mt19937_64 rng(42);
std::normal_distribution<double> gaussian(0.0, 1.0);

const double maturity = 1.0;
const double strike = 100.0;
double payoffSum = 0.0;

for (int path = 0; path < 200000; ++path) {
    State state = model.initialState(market);
    const std::vector<double> z{gaussian(rng)};
    model.evolve(state, 0.0, maturity, z, market);

    const double terminalSpot = model.observables(state)[0];
    payoffSum += std::max(terminalSpot - strike, 0.0);
}

const double price = std::exp(-market.getInterestRate() * maturity) * payoffSum / 200000;
// price ~ 9.29   (Black-Scholes closed form: 9.2270)
```

The product layer covers the payoff side independently:

```cpp
StandardOption call(100.0, OptionType::Call, 2026y/December/31);

Path path{
    {2026y/January/1, 2026y/June/30, 2026y/December/31},  // dates
    {100.0,           104.0,         110.0}                // spots
};

const Product& product = call;
std::vector<Cashflow> flows = product.cashflows(path);
// flows = { {2026-12-31, 10.0} }   since max(110 - 100, 0) = 10
```

## Build

Requirements: a C++20 compiler (tested with GCC 16.2) and CMake ≥ 3.20.

```bash
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Debug
cmake --build build
```

Shared code lives in a `pricer_core` static library; two executables link against it:

| Target | Run with | Purpose |
|---|---|---|
| `MonteCarloPricer` | `./build/MonteCarloPricer` | Application entry point. |
| `ModelTests` | `./build/ModelTests` | Model test suite. |

In VS Code, `Ctrl+Shift+B` builds through CMake and `F5` launches the debugger (see [`.vscode/`](.vscode/)).

## Tests

```bash
./build/ModelTests                               # verbose, one line per check
ctest --test-dir build --output-on-failure       # via CTest
```

No test framework is required: the suite reports each check and returns a non-zero exit code on
failure. It covers four kinds of property, in rough order of how useful they are when something
breaks:

- **Deterministic algebra.** With `z = 0` the step must land on the median path; with `σ = 0` it
  must grow at exactly `r − q` and ignore the shock; with `dt = 0` it must be a no-op. These use no
  randomness, so they hold to 1e-10 and pin down the drift without Monte Carlo noise in the way.
- **Martingale property.** `E[S_T]` must equal the forward `S₀·exp((r−q)T)`. This is what catches a
  missing or sign-flipped Itô correction, since that term is precisely what makes the discounted
  forward driftless.
- **Monte Carlo vs closed form.** 200k paths priced against an independently implemented
  Black–Scholes formula, across five strikes spanning ITM, ATM and OTM for both calls and puts.
- **Step-size independence.** The same option priced with 1, 12 and 252 steps must agree, which
  holds only because the scheme is exact rather than approximate.

Monte Carlo tolerances are set at roughly 3× the standard error for the given path count, and all
seeds are fixed, so the suite is deterministic. If you reduce the path counts, widen the tolerances
to match or you will get spurious failures.

## Roadmap

- [x] Market data container
- [x] Abstract product interface with observation dates and cashflows
- [x] European call / put
- [x] Abstract model interface (state, factors, evolution, observables)
- [x] Black–Scholes path simulation (geometric Brownian motion)
- [x] Validation against the Black–Scholes closed-form price
- [x] Unit tests for the model layer
- [ ] Monte Carlo engine: discounting, averaging, standard error and confidence interval
- [ ] Variance reduction (antithetic variates, control variates)
- [ ] Path-dependent products (Asian, barrier, autocall)
- [ ] Local and stochastic volatility models
