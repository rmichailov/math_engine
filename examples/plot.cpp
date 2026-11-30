#include "graphics.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include <string_view>

namespace {
    struct Preset {
        std::string_view name;
        std::string_view equation;
        double (*function)(double);
        math_engine::graphics::PlotOptions options;
    };

    const std::array<Preset, 3> presets{{
        {"sine", "sin(x)", [](double x) { return std::sin(x); }, {}},
        {"cosine", "cos(x)", [](double x) { return std::cos(x); }, {}},
        {"parabola", "x^2", [](double x) { return x * x; },
         {.x_min = -4, .x_max = 4, .y_min = -1, .y_max = 16}},
    }};

    void print_help(std::ostream& out) {
        out << "Usage: math_engine_plot [output.svg] [--plot NAME]\n"
               "       math_engine_plot --help\n\n"
               "Available plots\n";
        for (const auto& preset : presets) {
            out << "  " << preset.name << "  " << preset.equation << '\n';
        }
        out << "\nRun make PLOT=NAME to generate and open a plot.\n"
               "Plain make opens the calculator in a browser.\n";
    }
}

int main(int argc, char* argv[]) {
    const char* output_path = nullptr;
    const Preset* selected = &presets.front();
    for (int i = 1; i < argc; ++i) {
        const std::string_view argument = argv[i];
        if (argument == "--help" || argument == "-h") {
            print_help(std::cout);
            return 0;
        }
        if (argument == "--plot" && i + 1 < argc) {
            const std::string_view name = argv[++i];
            const auto preset = std::find_if(presets.begin(), presets.end(),
                [name](const Preset& entry) { return entry.name == name; });
            if (preset == presets.end()) {
                std::cerr << "Unknown plot: " << name << "\n\n";
                print_help(std::cerr);
                return 1;
            }
            selected = &*preset;
        } else if (!output_path && !argument.starts_with('-')) {
            output_path = argv[i];
        } else {
            print_help(std::cerr);
            return 1;
        }
    }

    const auto default_path = std::string(selected->name) + ".svg";
    if (!output_path) {
        output_path = default_path.c_str();
    }
    std::ofstream output(output_path);
    auto options = selected->options;
    options.dark = true;
    output << math_engine::graphics::plot_svg(selected->function, options);
    output.close();
    if (!output) {
        std::cerr << "Could not write " << output_path << '\n';
        return 1;
    }
}
