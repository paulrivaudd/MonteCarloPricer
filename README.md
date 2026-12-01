# QuantPricing

A Monte Carlo pricer for equity derivatives, written in C++17.

> **Status: work in progress.** The market data, product and model layers, the time grid and the
> path generator are in place and tested (exercises 1–4). What remains is the engine that assembles
> them — discounting, averaging and the standard error (exercise 5). See the [roadmap](#roadmap).

## Design

The pricer separates **what a product pays** from **how paths are simulated**:

1. A product declares the dates on which it needs to observe the underlying (`observationTimes()`).
2. The engine simulates spot paths on those dates (`Path`).
3. For each path, the product returns the payments it generates (`cashflows(path)`), each with a payment date.
4. The engine discounts each cashflow to today and averages over all paths.

Because the engine only talks to the abstract `Option` interface (through a `const Option&`), new
payoffs can be added without touching the simulation code. The same holds on the other side: it
drives simulation through the abstract `Model` interface, so a new dynamics (local volatility,
stochastic volatility) can be dropped in without touching the products.

### Three deliberate choices

**Time is a `double`, in years from the valuation date.** Not a calendar type. The mathematics is
written in year fractions, the simulation grid is `t = i/252`, and an observation date landing
*exactly* on the grid is then exact by construction rather than by day-count convention. Calendar
dates are an input-formatting concern and belong at the boundary, not in the core. `Path::spotAt`
matches within `1e-10` so a caller can pass an observation time straight through.

**Volatility lives in the model, not in the market context.** `MarketDataContext` holds spot, rate
and dividend yield only. A one-factor Black–Scholes model has a single volatility; a stochastic
volatility model has a surface plus latent factors and no single number to store. Putting vol in
the market context would duplicate it and would have nothing to hold later.

**The model never draws random numbers.** `evolve` consumes `nFactors()` standard normal draws
supplied by the caller. The RNG stays with the engine, which is what makes seeding reproducible and
lets antithetic variates be added without touching any model.

### The model interface

A `Model` is a state-space description of the dynamics, deliberately more general than a single
spot process so that multi-factor models fit the same interface later:

- `nFactors()` — how many independent Gaussian shocks one step consumes.
- `initialState(market)` — the state at time zero, built from market data.
- `evolve(state, t, dt, z, market)` — advance the state in place by `dt`, consuming `nFactors()`
  standard normal draws in `z`.
- `observables(state)` — project the state onto the quantities a product can see (currently the spot).

`BlackScholesModel` implements this as one-factor geometric Brownian motion, using the **exact**
log-Euler solution:

$$S_{t+\Delta t} = S_t \exp\!\left[\left(r - q - \tfrac{1}{2}\sigma^2\right)\Delta t + \sigma\sqrt{\Delta t}\, z\right]$$

This is the closed-form solution of the GBM SDE, not a discretization of it, so the step carries no
discretization bias: simulating one step to maturity and simulating 252 daily steps give the same
distribution. The test suite checks exactly that.

### From dates to paths

Two components sit between a product's requirements and a simulated trajectory.

`buildTimeGrid(observationTimes, maxDt)` answers *on which dates must the underlying be
simulated?* Two parties disagree about that: the product needs its observation dates exactly —
a European call needs `T`, an autocall needs 0.5, 1, 1.5, 2, 2.5 and 3 — while the model needs
steps no coarser than `maxDt`, because a dynamics whose volatility depends on time or on the spot
is wrong if stepped over a whole year at once. The grid satisfies both: it starts at 0, is
strictly increasing, has no gap larger than `maxDt`, and reproduces every observation date
**bit-exactly**.

That exactness is load-bearing rather than cosmetic. `Path::spotAt` locates a date within `1e-10`,
so an endpoint computed by arithmetic would still resolve and the error would hide inside that
tolerance. So the interior points are interpolated from each segment's endpoints — never
accumulated with `t += dt`, which compounds rounding over 756 steps — and each observation date is
appended as the caller's own `double`. Preservation is then true by construction.

`PathGenerator` turns that grid into trajectories. One `nextPath()` call produces one complete
history: `initialState` at t = 0, then one `evolve` per interval, recording `observables(state)` at
every grid point. It owns the `mt19937_64` and the `normal_distribution` as members, which is what
makes a seed reproducible across calls, and it holds the model and market as non-owning
`const&` references — the model is abstract, so storing it by value is impossible and would slice
the derived type anyway.

It is also the boundary that projects `State` onto `observables`: a product sees prices and never
the model's latent variables. That is what keeps `Option` genuinely model-agnostic, and it is why
antithetic variates (exercise 9) can be added here without touching a single model or product.

### Components

| File | Role |
|---|---|
| [`include/MarketDataContext.hpp`](include/MarketDataContext.hpp) | Market inputs: spot, rate, dividend yield, and `discount(t)`. Validates its inputs. |
| [`include/State.hpp`](include/State.hpp) | The internal state a model evolves. |
| [`include/Model.hpp`](include/Model.hpp) | Abstract `Model` interface. |
| [`include/BlackScholesModel.hpp`](include/BlackScholesModel.hpp) | One-factor GBM, exact log-Euler step. |
| [`include/Option.hpp`](include/Option.hpp) | Abstract `Option` interface and `OptionType`. |
| [`include/StandardOption.hpp`](include/StandardOption.hpp) | European call / put. |
| [`include/Path.hpp`](include/Path.hpp) | A simulated path: `times` and `spots[date][asset]`, with `spotAt`. |
| [`include/Cashflow.hpp`](include/Cashflow.hpp) | A payment: payment time and undiscounted amount. |
| [`include/TimeGrid.hpp`](include/TimeGrid.hpp) | `buildTimeGrid`: the simulation dates for a product and a step bound. |
| [`include/PathGenerator.hpp`](include/PathGenerator.hpp) | Owns the RNG and turns a model plus a grid into `Path`s. |
| [`tests/test_pricing.cpp`](tests/test_pricing.cpp) | Test suite (see [Tests](#tests)). |

### Example

Pricing a European call with the pieces that exist today. The loop is the one `MCEngine` takes
over in exercise 5:

```cpp
const MarketDataContext market(100.0, 0.05, 0.02);        // spot, rate, dividend
const BlackScholesModel model(0.20);                       // volatility
const StandardOption call(1.0, 100.0, OptionType::Call);   // maturity, strike, type

// The product says which dates it needs; the grid refines them to daily steps.
const std::vector<double> grid = buildTimeGrid(call.observationTimes(), 1.0 / 252);
PathGenerator generator(model, market, grid, 42);          // seed fixes the whole run

const int nPaths = 200000;
double payoffSum = 0.0;

for (int i = 0; i < nPaths; ++i) {
    for (const Cashflow& flow : call.cashflows(generator.nextPath())) {
        payoffSum += market.discount(flow.paymentTime) * flow.amount;
    }
}

const double price = payoffSum / nPaths;
// grid size 253, price = 9.1997   (Black-Scholes closed form: 9.2270)
```

Note that nothing in that loop mentions a call, a put or geometric Brownian motion. Swap in an
`AsianOption` or a `LocalVolModel` and it is unchanged — which is the property exercises 7 and 8
exist to demonstrate.

The product layer covers the payoff side independently:

```cpp
const StandardOption call(1.0, 100.0, OptionType::Call);  // maturity, strike, type

const Path path{
    {0.0,   0.5,     1.0},        // times, in years
    {{100.0}, {104.0}, {110.0}}   // spots[date][asset]
};

const Option& product = call;
const std::vector<Cashflow> flows = product.cashflows(path);
// flows = { {paymentTime = 1.0, amount = 10.0} }   since max(110 - 100, 0) = 10
```

## Build

Requirements: a C++17 compiler (tested with GCC 16.2) and CMake ≥ 3.20.

```bash
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Debug
cmake --build build
```

Shared code lives in a `pricer_core` static library; two executables link against it:

| Target | Run with | Purpose |
|---|---|---|
| `demo` | `./build/demo` | Application entry point. |
| `PricingTests` | `./build/PricingTests` | Test suite. |

In VS Code, `Ctrl+Shift+B` builds through CMake and `F5` launches the debugger (see [`.vscode/`](.vscode/)).

## Tests

```bash
./build/PricingTests                             # verbose, one line per check
ctest --test-dir build --output-on-failure       # via CTest
```

No test framework is required: the suite reports each check and returns a non-zero exit code on
failure. 89 checks, covering seven kinds of property, in rough order of how useful they are when
something breaks:

- **Contract and error handling.** Accessors round-trip, `discount(0) == 1`, negative rates are
  accepted, and non-finite inputs, a non-positive spot, a negative time, a short draw vector, a
  ragged `Path` and a missing observation date all raise an exception.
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
- **Grid construction.** The four structural invariants — starts at 0, strictly increasing, no gap
  above `maxDt`, observation dates preserved — asserted across five schedules, including
  deliberately irregular dates such as `0.35694979686039968`. Those are the cases that expose an
  endpoint produced by arithmetic rather than copied: on round dates like 0.5 and 1.0 a computed
  endpoint happens to land exactly, so a test using only nice numbers passes a broken
  implementation. Exactness is therefore asserted with `==`, never a tolerance.
- **Path generation.** Shape (`spots.size() == times.size()`, no empty rows, every value finite and
  positive), reproducibility (same seed repeats, different seed diverges, successive calls advance
  the stream), and the martingale property through the generator. The sharpest of these sets
  `σ = 0`, which makes the path deterministic and lets every one of the 253 grid points be checked
  against `S₀·exp((r−q)t)` — pinning down the `t` and `dt` extraction with no Monte Carlo noise at
  all.

Monte Carlo tolerances are set at roughly 3× the standard error for the given path count, and all
seeds are fixed, so the suite is deterministic. If you reduce the path counts, widen the tolerances
to match or you will get spurious failures.

## Roadmap

Phase 1 — the pricing library:

- [x] **Ex 1** `MarketDataContext`: market inputs, discounting, input validation
- [x] **Ex 2** `Option` / `StandardOption`, `Path`, `Cashflow`
- [x] **Ex 3** `Model` / `BlackScholesModel`: state, factors, exact GBM step
- [x] **Ex 4** `TimeGrid` and `PathGenerator`: build a grid, simulate a path
- [ ] **Ex 5** `PathPricer`, `Statistics`, `MCEngine`, `MonteCarloPricer`: discounting, averaging, standard error
- [ ] **Ex 6** `BlackScholesAnalytics` and statistical validation of the engine
- [ ] **Ex 7** `AsianOption`: a new payoff without touching the engine
- [ ] **Ex 8** `LocalVolModel`: a new dynamics without touching the products
- [ ] **Ex 9** Variance reduction: antithetic variates

Phase 2 — autocall pricing under a two-factor Bergomi stochastic-local-volatility model, comparing
the classical kernel against a rough one (`H ∈ {0.5, 0.3, 0.2, 0.1}`) on an identically calibrated
market. Requires extending the interfaces above with a carry rate, an implied volatility surface,
a Dupire local volatility, a leverage function, and an autocall payoff.
