#include <cstdio>

#include "BlackScholesModel.hpp"
#include "MarketDataContext.hpp"
#include "StandardOption.hpp"

int main() {
    const MarketDataContext market(100.0, 0.05, 0.02);
    const MarketDataContext lowRate(95.5, -0.01, 0.0);

    std::printf("market   spot %.2f  rate %+.4f  div %+.4f  discount(1y) %.6f\n",
                market.spot(), market.rate(), market.dividend(), market.discount(1.0));
    std::printf("lowRate  spot %.2f  rate %+.4f  div %+.4f  discount(1y) %.6f\n",
                lowRate.spot(), lowRate.rate(), lowRate.dividend(), lowRate.discount(1.0));

    const BlackScholesModel model(0.20);
    const StandardOption call(1.0, 100.0, OptionType::Call);

    std::printf("model    nFactors %zu\n", model.nFactors());
    std::printf("option   observes t = %.4f\n", call.observationTimes().front());
    return 0;
}
