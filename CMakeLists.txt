cmake_minimum_required(VERSION 3.20)
project(QuantPricing LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

add_library(pricer_core
    src/MarketDataContext.cpp
    src/StandardOption.cpp
    src/AsianOption.cpp
    src/BlackScholesModel.cpp
    src/PathGenerator.cpp
    src/MonteCarloPricer.cpp
)
target_include_directories(pricer_core PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_options(pricer_core PRIVATE -Wall -Wextra -Wpedantic)

add_executable(demo apps/demo.cpp)
target_link_libraries(demo PRIVATE pricer_core)
target_compile_options(demo PRIVATE -Wall -Wextra -Wpedantic)

add_executable(PricingTests tests/test_pricing.cpp)
target_link_libraries(PricingTests PRIVATE pricer_core)
target_compile_options(PricingTests PRIVATE -Wall -Wextra -Wpedantic)

enable_testing()
add_test(NAME PricingTests COMMAND PricingTests)
