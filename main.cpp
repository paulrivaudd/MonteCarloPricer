#include <iostream>

#include "MarketDataContext.h"

int main() {
    MarketDataContext md(100.0, 0.2, 0.05, 0.02);
    std::cout << "Spot price: " << md.getSpotPrice() << '\n';
    return 0;
}
