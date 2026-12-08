# QuantPricing

A Monte Carlo pricer for equity derivatives, written in C++17.

> **Status: work in progress.** The pricer is assembled, validated against the closed form, and
> extended once (exercises 1–7): at a million paths a European call lands 0.008 from the
> Black–Scholes price, well inside one standard error, and an arithmetic-average Asian option was
> added without a single line changing in the engine. What remains is the same proof on the model
> side — a new dynamics without touching the products (exercise 8) — and variance reduction
> (exercise 9). See the [roadmap](#roadmap).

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

### Assembling the engine

Four classes finish the pricer, split so that each one has a single reason to change:

`PathPricer` turns one path into one present value: it asks the product for `cashflows(path)` and
sums `amount × market.discount(paymentTime)`. It draws no random numbers and simulates nothing.

`Statistics` accumulates the sample mean and variance in one pass, by **Welford's method**:

$$m_n = m_{n-1} + \frac{x_n - m_{n-1}}{n}, \qquad M_n = M_{n-1} + (x_n - m_{n-1})(x_n - m_n)$$

The update needs the mean *before* the observation and the mean *after* it — one in each factor.
Using the new mean twice, which looks equivalent, understates the variance: on the sample 1, 2, 3
it returns 0.625 instead of 1. The alternative of accumulating Σx and Σx² and subtracting is worse
still: for a payoff whose mean dwarfs its spread, that difference loses most of its significant
digits to cancellation. Since the standard error is the entire output of a Monte Carlo run — a
price without an error bar says nothing — this is not a detail. The suite checks the variance of
three values offset by 1e9.

`MCEngine` owns the loop and nothing else: construct **one** `PathGenerator`, then N times produce
a path, value it and add the result to `Statistics`. Constructing one generator rather than one per
path is what keeps the draws independent; a generator rebuilt from the same seed inside the loop
would return N identical paths and a standard error of zero. The suite tests for exactly that
failure, because a zero standard error is otherwise indistinguishable from a very good run.

`MonteCarloPricer` assembles the three: it builds the grid from the product's own observation times,
instantiates the pricer and the engine, and returns a `PricingResult` of price, standard error and
path count. It is declared against `const Option&` and `const Model&` and never names
`StandardOption` or `BlackScholesModel` — which is what makes exercises 7 and 8 additions rather
than edits.

### The reference price

`BlackScholesAnalytics` gives the closed form the engine is judged against:

$$C = S_0 e^{-qT}\,\Phi(d_1) - K e^{-rT}\,\Phi(d_2), \qquad
d_1 = \frac{\ln(S_0/K) + (r - q + \tfrac{1}{2}\sigma^2)T}{\sigma\sqrt{T}}, \qquad
d_2 = d_1 - \sigma\sqrt{T}$$

It is written **independently of `BlackScholesModel`** and shares no code with it. That is the point
of a reference: if both sides derived their drift from one helper, a sign error in the Itô
correction would cancel against itself and the comparison would pass while both were wrong.

Two details follow from the same reasoning. The put is computed as
$P = C - S_0e^{-qT} + Ke^{-rT}$ rather than from $\Phi(-d_2)$ and $\Phi(-d_1)$, so put–call parity
holds to machine precision by construction instead of being an approximate property worth testing.
And σ = 0 is handled as its own branch — $S_T = S_0e^{(r-q)T}$, discounted payoff — because the
formula divides by $\sigma\sqrt{T}$. That branch is more useful than a guard: it makes the whole
pipeline deterministic, so the engine can be checked against an exact number with no sampling noise
at all. $\Phi$ itself is `erfc`-based rather than `0.5(1 + erf(x/√2))`, which keeps the far left
tail accurate instead of cancelling against 1.

### Does it work?

`demo` prices the brief's benchmark — S₀ = 100, K = 100, T = 1, r = 3 %, q = 0, σ = 20 %, closed
form **9.4134033839** — at four path counts, monthly steps, one fixed seed:

| N | MC price | SE | error | error / SE | time |
|---|---|---|---|---|---|
| 1 000 | 9.829430 | 0.463511 | +0.416026 | 0.90 | 3 ms |
| 10 000 | 9.323448 | 0.140051 | −0.089956 | −0.64 | 26 ms |
| 100 000 | 9.398271 | 0.044509 | −0.015132 | −0.34 | 260 ms |
| 1 000 000 | 9.421465 | 0.014130 | +0.008061 | 0.57 | 2.6 s |

The closed form falls inside all four 95 % intervals and `error / SE` never reaches 1, which is the
most this kind of experiment can say: it is consistent with an unbiased estimator, and it is not a
proof of one.

Read the decay through `SE × √N`, which holds at 14.0–14.7 across the four rows. That product
estimates the standard deviation of the discounted payoff — a property of the option, not of the
simulation — so the only thing N changes is how much you divide it by. Hence 1/√N: four decades of
paths buy two decades of accuracy, and the last row costs 1000× the first to be 50× more precise.

Two cautions when reading those numbers. The rows share a seed, so the larger samples **contain**
the smaller ones; the four errors are not four independent draws, and `|error|` need not fall
monotonically — it happens to here, and often will not under another seed. And the standard error
is itself estimated from the sample, so it carries its own uncertainty.

### Adding a product

Everything above claims the engine is payoff-agnostic. `AsianOption` is the claim being tested,
and the measurement is the diff: adding it changed `AsianOption.hpp`, `AsianOption.cpp`,
`CMakeLists.txt` and the test file, and **nothing** in `Model`, `PathGenerator`, `MCEngine`,
`PathPricer` or `MonteCarloPricer`.

An arithmetic-average Asian call pays `max(A − K, 0)` with `A = Σ S(tᵢ)/n`. What makes it the
right product to test with is that it depends on the **whole trajectory**, not on one point. Had
`Option` been designed the obvious way — `double payoff(double terminalSpot)` — it would have
served exercises 1 to 6 perfectly and been unfixable here: no amount of subclassing recovers
information the interface already discarded. That is why `cashflows` takes a `const Path&` and
returns a *vector* of dated payments. The cost looked gratuitous while only European options
existed; the Asian is the bill that never arrives.

Two details carry the pricing rule. The average runs over the product's **own** observation dates,
never over the simulated grid — the path always carries S₀ and 252 interior points, and including
them would silently change the product. And `t = 0` is refused in the constructor, so excluding the
initial spot is true by construction rather than by convention.

The put is reached through a third constructor parameter defaulting to `OptionType::Call`, so every
two-argument call keeps compiling and behaving identically. The one risk of a default argument is
that forgetting it compiles silently; `OptionType` being an `enum class` removes the other half of
the danger, since nothing numeric converts to it and a misordered argument is a compile error
rather than a wrong price.

**Validating a product with no closed form.** The arithmetic average of lognormals is not
lognormal, so there is no 9.4134033839 to compare against. The validation is built from exact
identities instead:

| Property | Why it is exact |
|---|---|
| One observation date ⇒ the European payoff | Both products evaluate the same expression on the same `double`, so the test asserts `==`, not a tolerance |
| `C − P = A − K` on every path | `max(A−K,0) − max(K−A,0) = A − K` holds for all `A` and `K`, with no distributional assumption |
| σ = 0 ⇒ `e^{-rT}·max(Σ S₀e^{(r-q)tᵢ}/n − K, 0)` | The path is deterministic, so the average is known: 1.840227 through the full engine |
| Asian < European, same strike and maturity | Averaging reduces the variance of the effective underlying (6.32 against 9.41) |

Only the last is statistical, and it clears by 47 standard errors.

### Components

| File | Role |
|---|---|
| [`include/MarketDataContext.hpp`](include/MarketDataContext.hpp) | Market inputs: spot, rate, dividend yield, and `discount(t)`. Validates its inputs. |
| [`include/State.hpp`](include/State.hpp) | The internal state a model evolves. |
| [`include/Model.hpp`](include/Model.hpp) | Abstract `Model` interface. |
| [`include/BlackScholesModel.hpp`](include/BlackScholesModel.hpp) | One-factor GBM, exact log-Euler step. |
| [`include/Option.hpp`](include/Option.hpp) | Abstract `Option` interface and `OptionType`. |
| [`include/StandardOption.hpp`](include/StandardOption.hpp) | European call / put. |
| [`include/AsianOption.hpp`](include/AsianOption.hpp) | Arithmetic-average Asian call / put, paid at the last observation date. |
| [`include/Path.hpp`](include/Path.hpp) | A simulated path: `times` and `spots[date][asset]`, with `spotAt`. |
| [`include/Cashflow.hpp`](include/Cashflow.hpp) | A payment: payment time and undiscounted amount. |
| [`include/TimeGrid.hpp`](include/TimeGrid.hpp) | `buildTimeGrid`: the simulation dates for a product and a step bound. |
| [`include/PathGenerator.hpp`](include/PathGenerator.hpp) | Owns the RNG and turns a model plus a grid into `Path`s. |
| [`include/PathPricer.hpp`](include/PathPricer.hpp) | One path → one present value: cashflows, discounted. |
| [`include/Statistics.hpp`](include/Statistics.hpp) | Running mean, sample variance and standard error (Welford). |
| [`include/MCEngine.hpp`](include/MCEngine.hpp) | The simulation loop: N paths, valued and accumulated. |
| [`include/MonteCarloPricer.hpp`](include/MonteCarloPricer.hpp) | Assembles market, product, model and engine; returns `PricingResult`. |
| [`include/BlackScholesAnalytics.hpp`](include/BlackScholesAnalytics.hpp) | `normalCdf` and the closed-form price, independent of the model. |
| [`apps/demo.cpp`](apps/demo.cpp) | The convergence experiment (see [Does it work?](#does-it-work)). |
| [`tests/test_pricing.cpp`](tests/test_pricing.cpp) | Test suite (see [Tests](#tests)). |

### Example

Pricing a European call end to end:

```cpp
const MarketDataContext market(100.0, 0.05, 0.02);         // spot, rate, dividend
const BlackScholesModel model(0.20);                       // volatility
const StandardOption call(1.0, 100.0, OptionType::Call);   // maturity, strike, type

//                      market, product, model, paths,  seed, maxDt
const PricingResult mc = MonteCarloPricer(market, call, model, 200000, 42, 1.0 / 252).price();

// mc.price = 9.1997, mc.standardError = 0.0309, mc.nPaths = 200000
// closed form: 9.2270 — inside one standard error

const double reference = blackScholesPrice(market, 100.0, 1.0, 0.20, OptionType::Call);
```

The pricer builds the grid from `call.observationTimes()` itself, so the caller never names a
simulation date. Nothing in that code mentions a put, geometric Brownian motion or a Gaussian draw,
which is why pricing an Asian option is the same line with one word changed:

```cpp
const AsianOption asian(100.0, {0.25, 0.5, 0.75, 1.0});
const PricingResult mc = MonteCarloPricer(market, asian, model, 200000, 42, 1.0 / 252).price();
```

Exercise 7 is that substitution, and exercise 8 is the same move on the model side.

Reporting `mc.price` alone would be a mistake. 9.1997 against a true 9.2270 looks like a 0.027
error, but the estimator's own noise at this path count is 0.0309, so the two numbers agree as
closely as 200 000 paths permit. The standard error is what makes the price a measurement rather
than a figure.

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
| `demo` | `./build/demo` | The convergence experiment: price, standard error and timing for N from 1e3 to 1e6. |
| `PricingTests` | `./build/PricingTests` | Test suite. |

In VS Code, `Ctrl+Shift+B` builds through CMake and `F5` launches the debugger (see [`.vscode/`](.vscode/)).

## Tests

```bash
./build/PricingTests                             # verbose, one line per check
ctest --test-dir build --output-on-failure       # via CTest
```

No test framework is required: the suite reports each check and returns a non-zero exit code on
failure. 152 checks, covering eleven kinds of property, in rough order of how useful they are when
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
- **Statistical accumulation.** The brief's sample 1, 2, 3 (mean 2, variance 1, SE √(1/3)), the same
  three values offset by 1e9 to catch a cancellation-prone formula, and an exception for every
  undefined sample: no observation, fewer than two, or a non-finite present value.
- **Engine assembly.** With `σ = 0` the price must equal `exp(−rT)·max(S₀exp(rT) − K, 0)` to 1e−10 and
  the standard error must be exactly zero; the path count is reported back; a repeated seed
  reproduces the price bit for bit. One check deliberately distinguishes *consuming* one generator
  from restarting it per path, since both give a zero standard error at `σ = 0` and only the
  diffusive case tells them apart.
- **Analytic reference and statistical validation.** The closed form matched to 1e−8 against the
  brief's 9.4134033839; `Φ` bounded, symmetric and non-zero eight standard deviations out;
  put–call parity to 1e−12 at three strikes on a dividend-paying market; `σ = 0` agreeing between
  formula and engine; `|C_MC − C_BS| ≤ 4·SE` at 100 000 paths; and the standard error halving when
  the path count quadruples.
- **A path-dependent product on the same engine.** The brief's worked payoff; both branches of the
  Asian payoff, one paying and one floored at zero; strict equality with `StandardOption` on a
  single observation date, for the call and the put; the per-path parity identity at four strikes,
  including the one where both payoffs vanish; the deterministic σ = 0 price through
  `MonteCarloPricer`; the Asian priced under diffusion and cheaper than the European; and eight
  rejected constructions, of which `t = 0` is the one the averaging rule depends on.

Monte Carlo tolerances are set at roughly 3× the standard error for the given path count, and all
seeds are fixed, so the suite is deterministic. If you reduce the path counts, widen the tolerances
to match or you will get spurious failures.

## Roadmap

Phase 1 — the pricing library:

- [x] **Ex 1** `MarketDataContext`: market inputs, discounting, input validation
- [x] **Ex 2** `Option` / `StandardOption`, `Path`, `Cashflow`
- [x] **Ex 3** `Model` / `BlackScholesModel`: state, factors, exact GBM step
- [x] **Ex 4** `TimeGrid` and `PathGenerator`: build a grid, simulate a path
- [x] **Ex 5** `PathPricer`, `Statistics`, `MCEngine`, `MonteCarloPricer`: discounting, averaging, standard error
- [x] **Ex 6** `BlackScholesAnalytics` and statistical validation of the engine
- [x] **Ex 7** `AsianOption`: a new payoff without touching the engine
- [ ] **Ex 8** `LocalVolModel`: a new dynamics without touching the products
- [ ] **Ex 9** Variance reduction: antithetic variates

Phase 2 — autocall pricing under a two-factor Bergomi stochastic-local-volatility model, comparing
the classical kernel against a rough one (`H ∈ {0.5, 0.3, 0.2, 0.1}`) on an identically calibrated
market. Requires extending the interfaces above with a carry rate, an implied volatility surface,
a Dupire local volatility, a leverage function, and an autocall payoff.
