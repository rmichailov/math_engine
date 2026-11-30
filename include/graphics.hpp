#pragma once

#include <cstddef>
#include <functional>
#include <string>

namespace math_engine::graphics {
    struct PlotOptions {
        double x_min = -10;
        double x_max = 10;
        double y_min = -2;
        double y_max = 2;
        int width = 800;
        int height = 480;
        std::size_t samples = 801;
        bool dark = false;
    };

    // Samples a function over the configured x range. Non-finite values break
    // the curve. Invalid ranges, dimensions, or sample counts throw invalid_argument.
    std::string plot_svg(const std::function<double(double)>& function,
                         const PlotOptions& options = {});
}
