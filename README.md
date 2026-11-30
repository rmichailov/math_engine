# Math Engine

A C++ library for core mathematical algorithms, including **number theory**, **linear algebra**, **probability**, and **graph algorithms**. Designed for educational purposes, computational experiments, and as a foundation for more advanced math applications.

---

## Features

### Number Theory
- Greatest common divisor (GCD) and least common multiple (LCM)  
- Extended Euclidean algorithm (Bezout coefficients)  
- Primality tests and factorization (`prime_factors`, `prime_factorization`)  
- Divisors, totients, and coprimality checks  
- Perfect square checks
- Modular arithmetic (`mod_add`, `mod_mul`, `mod_pow`, `mod_inverse`)  
- Combinations and permutations (with optional modulo)  
- Chinese Remainder Theorem  
- Mobius and Jacobi functions  

### Linear Algebra
- Vector operations: addition, subtraction, scaling, dot product, norm, normalization  
- Matrix operations: addition, subtraction, scaling, multiplication, transpose, determinant, inverse, RREF  
- Matrix-vector multiplication

### Probability
- Discrete distributions: Bernoulli, Binomial, Geometric  
- Expected value computation  
- Monte Carlo integration and simulation  

### Graphics
- Plot a sampled function with a Cartesian grid and zero axes using `math_engine::graphics::plot_svg`.
- Set the visible ranges, image dimensions, and sample count with `PlotOptions` in `graphics.hpp`.

On macOS, run `make` from the project root to build the demo and open the Math Engine GUI in Safari. The calculator uses the C++ engine for number theory, vector and matrix operations, and probability. Choose a topic and operation, edit the example inputs, then select Calculate. Binomial probability, geometric probability, expected value, and binomial simulation display a graph of the calculation.

The GUI requires Python 3 for the local server. Keep the terminal running while you use the GUI. Press Ctrl+C to stop it. Use `make OPEN=true` to start it without launching Safari.

Run `make help` to see the available plots. For example, `make PLOT=parabola` opens the parabola plot.

You can also build and run the example with CMake.

```sh
cmake -S . -B build-graphics -DMATH_ENGINE_BUILD_EXAMPLES=ON
cmake --build build-graphics
./build-graphics/math_engine_plot sine.svg
```

Open `sine.svg` in a browser.

### Tests
-Test Number Theory, Linear Algebra, and Probability methods
