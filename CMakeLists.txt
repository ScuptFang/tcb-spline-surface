cmake_minimum_required(VERSION 3.16)

project(tcb_spline_surface VERSION 1.0.0 LANGUAGES CXX)

option(TCB_SPLINE_BUILD_TESTS "Build tests" ON)

add_library(tcb_spline
    src/mesh_io.cpp
    src/surface.cpp
    src/tcb_spline.cpp
)

target_include_directories(tcb_spline
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:include>
)

target_compile_features(tcb_spline PUBLIC cxx_std_17)

if(MSVC)
    target_compile_options(tcb_spline PRIVATE /W4 /permissive-)
else()
    target_compile_options(tcb_spline PRIVATE -Wall -Wextra -Wpedantic)
endif()

add_executable(tcb-demo app/main.cpp)
target_link_libraries(tcb-demo PRIVATE tcb_spline)

if(TCB_SPLINE_BUILD_TESTS)
    enable_testing()
    add_executable(tcb_spline_tests tests/tests.cpp)
    target_link_libraries(tcb_spline_tests PRIVATE tcb_spline)
    add_test(NAME tcb_spline_tests COMMAND tcb_spline_tests)
endif()
