#include "tcb_spline/tcb_spline_surface.hpp"

#include <exception>
#include <iostream>
#include <string>
#include <vector>

namespace {

std::vector<tcb::Vec3> make_spatial_curve() {
    return {
        {0.0, 0.0, 0.0},
        {1.0, 0.2, 0.4},
        {2.0, 0.9, 0.1},
        {3.0, 0.3, 0.8},
        {4.0, 0.0, 0.0},
    };
}

std::vector<std::vector<tcb::Vec3>> make_loft_profiles() {
    return {
        {
            {-0.6, -0.4, 0.0},
            {0.6, -0.4, 0.0},
            {0.6, 0.4, 0.0},
            {-0.6, 0.4, 0.0},
        },
        {
            {-0.8, -0.2, 1.0},
            {0.8, -0.2, 1.0},
            {0.5, 0.6, 1.0},
            {-0.5, 0.6, 1.0},
        },
        {
            {-0.4, -0.6, 2.0},
            {0.4, -0.6, 2.0},
            {0.7, 0.2, 2.0},
            {-0.7, 0.2, 2.0},
        },
    };
}

void print_usage(const char* executable) {
    std::cout
        << "Usage: " << executable << " tube.obj loft.obj\n"
        << "Generates two demo OBJ files.\n";
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 3) {
        print_usage(argv[0]);
        return argc == 1 ? 0 : 1;
    }

    try {
        tcb::TcbParameters parameters;
        parameters.tension = -0.15;
        parameters.continuity = 0.0;
        parameters.bias = 0.0;

        const tcb::SampledCurve curve = tcb::sample_global_uniform(
            make_spatial_curve(),
            false,
            {96, 32},
            parameters);
        tcb::TubeOptions tube_options;
        tube_options.radius = 0.08;
        tube_options.radial_segments = 18;
        tcb::save_obj(
            tcb::make_tube_surface(curve, tube_options),
            argv[1]);

        tcb::LoftOptions loft_options;
        loft_options.close_profile = true;
        tcb::save_obj(
            tcb::make_loft_surface(
                make_loft_profiles(),
                true,
                8,
                {},
                loft_options),
            argv[2]);

        std::cout << "Generated " << argv[1] << " and " << argv[2] << '\n';
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "error: " << error.what() << '\n';
        return 1;
    }
}
