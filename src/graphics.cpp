#include "graphics.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <locale>
#include <sstream>
#include <stdexcept>

namespace math_engine::graphics {
    std::string plot_svg(const std::function<double(double)>& function,
                         const PlotOptions& options) {
        constexpr int padding = 32;
        const double x_span = options.x_max - options.x_min;
        const double y_span = options.y_max - options.y_min;
        if (!function || !std::isfinite(x_span) || x_span <= 0 ||
            !std::isfinite(y_span) || y_span <= 0 ||
            options.width <= 2 * padding || options.height <= 2 * padding ||
            options.samples < 2) {
            throw std::invalid_argument("Invalid function or plot options");
        }

        const int plot_width = options.width - 2 * padding;
        const int plot_height = options.height - 2 * padding;
        const auto pixel_y = [&](double y) {
            return padding + ((options.y_max - y) / y_span) * plot_height;
        };

        std::ostringstream svg;
        svg.imbue(std::locale::classic());
        svg << std::fixed << std::setprecision(3);
        svg << "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"" << options.width
            << "\" height=\"" << options.height << "\" viewBox=\"0 0 " << options.width
            << ' ' << options.height << "\" role=\"img\">\n"
            << "<title>Function plot</title>\n"
            << "<rect width=\"100%\" height=\"100%\" fill=\"" << (options.dark ? "#2b2b2b" : "#ffffff") << "\"/>\n"
            << "<defs><clipPath id=\"plot-area\"><rect x=\"" << padding
            << "\" y=\"" << padding << "\" width=\"" << plot_width
            << "\" height=\"" << plot_height << "\"/></clipPath></defs>\n"
            << "<g stroke=\"" << (options.dark ? "#484848" : "#dbe3ee") << "\">\n";

        for (int i = 0; i <= 10; ++i) {
            const double x = padding + plot_width * (i / 10.0);
            const double y = padding + plot_height * (i / 10.0);
            svg << "<path d=\"M " << x << ' ' << padding << " V "
                << padding + plot_height << " M " << padding << ' ' << y
                << " H " << padding + plot_width << "\"/>\n";
        }

        svg << "</g>\n<g stroke=\"" << (options.dark ? "#a0a0a0" : "#475569") << "\" stroke-width=\"1.5\">\n";
        if (options.y_min <= 0 && options.y_max >= 0) {
            svg << "<path d=\"M " << padding << ' ' << pixel_y(0)
                << " H " << padding + plot_width << "\"/>\n";
        }
        if (options.x_min <= 0 && options.x_max >= 0) {
            const double x = padding - (options.x_min / x_span) * plot_width;
            svg << "<path d=\"M " << x << ' ' << padding
                << " V " << padding + plot_height << "\"/>\n";
        }
        svg << "</g>\n<path clip-path=\"url(#plot-area)\" fill=\"none\" "
               "stroke=\"" << (options.dark ? "#92baff" : "#2563eb") << "\" stroke-width=\"2.5\" d=\"";

        // Scale before mapping to pixels and bound off-screen coordinates so
        // extreme finite values never produce invalid SVG numbers.
        bool connected = false;
        for (std::size_t i = 0; i < options.samples; ++i) {
            const double fraction = static_cast<double>(i) / (options.samples - 1);
            const double y = function(std::lerp(options.x_min, options.x_max, fraction));
            if (!std::isfinite(y)) {
                connected = false;
                continue;
            }
            const double relative_y = std::clamp((options.y_max - y) / y_span, -1.0, 2.0);
            svg << (connected ? " L " : " M ") << padding + fraction * plot_width
                << ' ' << padding + relative_y * plot_height;
            connected = true;
        }

        svg << "\"/>\n</svg>\n";
        return svg.str();
    }
}
