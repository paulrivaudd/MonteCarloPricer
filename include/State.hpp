#pragma once

#include <vector>

// Internal state of a model at one date.
// Black-Scholes: values = {S}.  A future Heston-style model: values = {S, v}.
struct State {
    std::vector<double> values;
};
