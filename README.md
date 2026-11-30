# Math Engine

Math Engine is a C++20 library for number theory, linear algebra, and probability. It includes a local browser calculator for experimenting with the algorithms and plotting probability distributions.

## Run the calculator

On macOS, install the Xcode Command Line Tools and Python 3, then run:

```sh
git clone https://github.com/rmichailov/math_engine.git
cd math_engine
make
```

The calculator opens in Safari. Select a topic and operation, edit the example inputs, and click **Calculate**. Keep the terminal open while using the calculator and press **Ctrl+C** to stop it. To open it manually, run `make OPEN=true` and visit the address printed in the terminal.

| Topic | Try in the calculator |
| --- | --- |
| Number theory | Test primality, factor an integer, or find a greatest common divisor |
| Linear algebra | Compute a dot product, multiply two matrices, or find a matrix inverse |
| Probability | Graph a binomial or geometric distribution, visualize outcome probabilities, or plot a simulation histogram |

## Use the C++ library

The library includes modular arithmetic, combinatorics, vector and matrix operations, discrete distributions, Monte Carlo integration, and SVG function plotting. Public headers are in [`include/`](include/).

```cpp
#include "number_theory.hpp"
#include "probability.hpp"

int main() {
    const auto divisor = math_engine::number_theory::gcd(84, 30);  // 6
    const auto chance = math_engine::probability::binomial_pmf(2, 4, 0.5);  // 0.375
}
```

Build with a C++20 compiler and CMake 3.20 or newer. The CMake library target is `math_engine`.

```sh
cmake -S . -B build
cmake --build build
ctest --test-dir build --output-on-failure
```

The linear algebra suite currently has a known failure in the reduced row echelon form test.

## Export an SVG plot

On macOS, run `make PLOT=parabola` to build and open a standalone plot. Run `make help` for the available functions. For custom C++ functions, use `math_engine::graphics::plot_svg` with the axis ranges, dimensions, and sample count you want.

## License

[MIT](LICENSE)
