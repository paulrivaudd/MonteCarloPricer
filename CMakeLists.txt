cmake_minimum_required(VERSION 3.20)
project(MonteCarloPricer LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

add_library(pricer_core
    MarketDataContext.cpp
    Product.cpp
    BlackScholesModel.cpp
)
target_include_directories(pricer_core PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_compile_options(pricer_core PRIVATE -Wall -Wextra -Wpedantic)

add_executable(MonteCarloPricer main.cpp)
target_link_libraries(MonteCarloPricer PRIVATE pricer_core)
target_compile_options(MonteCarloPricer PRIVATE -Wall -Wextra -Wpedantic)

add_executable(ModelTests test_models.cpp)
target_link_libraries(ModelTests PRIVATE pricer_core)
target_compile_options(ModelTests PRIVATE -Wall -Wextra -Wpedantic)

enable_testing()
add_test(NAME ModelTests COMMAND ModelTests)
