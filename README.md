# MonteCarloPricer

A Monte Carlo pricer for equity derivatives, written in modern C++ (C++20).

> **Status: work in progress.** The product layer (option interface, paths, cashflows) is in place.
> The simulation engine and pricing are not implemented yet. See the [roadmap](#roadmap).

## Design

The pricer separates **what a product pays** from **how paths are simulated**:

1. A product declares the dates on which it needs to observe the underlying (`observationTimes()`).
2. The engine simulates spot paths on those dates (`Path`).
3. For each path, the product returns the payments it generates (`cashflows(path)`), each with a payment date.
4. The engine discounts each cashflow to today and averages over all paths.

Because the engine only talks to the abstract `Product` interface (through a `const Product&`),
new payoffs can be added without touching the simulation code.

### Components

| File | Role |
|---|---|
| [`MarketDataContext.h`](MarketDataContext.h) | Market inputs: spot, volatility, interest rate, dividend yield (with input validation). |
| [`Product.h`](Product.h) | Abstract `Product` interface and `StandardOption` (European call / put). |
| [`Path.h`](Path.h) | A simulated path: observation dates and the spot at each date. |
| [`Cashflow.h`](Cashflow.h) | A payment: payment date and amount. |

Dates use the C++20 calendar type `std::chrono::year_month_day`.

### Example

```cpp
using namespace std::chrono;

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

Requirements: a C++20 compiler (tested with GCC 15) and CMake ≥ 3.20.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Debug
cmake --build build
./build/MonteCarloPricer
```

In VS Code, `Ctrl+Shift+B` builds through CMake and `F5` launches the debugger (see [`.vscode/`](.vscode/)).

## Roadmap

- [x] Market data container
- [x] Abstract product interface with observation dates and cashflows
- [x] European call / put
- [ ] Black–Scholes path simulation (geometric Brownian motion)
- [ ] Monte Carlo engine: discounting, averaging, standard error and confidence interval
- [ ] Validation against the Black–Scholes closed-form price
- [ ] Path-dependent products (Asian, barrier, autocall)
- [ ] Unit tests
