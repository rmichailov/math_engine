#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>

#include "linear_algebra.hpp"
#include "number_theory.hpp"
#include "probability.hpp"

namespace {
    using namespace math_engine::linear_algebra;
    using namespace math_engine::number_theory;
    using namespace math_engine::probability;

    template<class T>
    T number(std::string_view input) {
        std::istringstream stream{std::string(input)};
        T value{};
        if (!(stream >> value) || !(stream >> std::ws).eof() ||
            !std::isfinite(static_cast<double>(value))) {
            throw std::invalid_argument("Enter a valid number.");
        }
        return value;
    }

    Vector vector(std::string input) {
        for (char& c : input) {
            if (c == ',') {
                c = ' ';
            }
        }
        std::istringstream stream(input);
        Vector values;
        for (std::string token; stream >> token;) {
            values.push_back(number<double>(token));
        }
        if (values.empty()) {
            throw std::invalid_argument("Enter at least one value.");
        }
        return values;
    }

    Matrix matrix(std::string input) {
        for (char& c : input) {
            if (c == ';') {
                c = '\n';
            }
        }
        std::istringstream stream(input);
        Matrix rows;
        for (std::string row; std::getline(stream, row);) {
            if (row.find_first_not_of(" \t\r") == std::string::npos) {
                continue;
            }
            auto values = vector(row);
            if (!rows.empty() && values.size() != rows.front().size()) {
                throw std::invalid_argument("All matrix rows must have the same length.");
            }
            rows.push_back(std::move(values));
        }
        if (rows.empty()) {
            throw std::invalid_argument("Enter at least one matrix row.");
        }
        return rows;
    }

    int64_t integer(std::string_view text, int64_t lower = -1000000000000LL,
                    int64_t upper = 1000000000000LL) {
        const auto value = number<int64_t>(text);
        if (value < lower || value > upper) {
            throw std::invalid_argument("Enter an integer from " + std::to_string(lower) +
                                        " to " + std::to_string(upper) + ".");
        }
        return value;
    }

    double probability(std::string_view text) {
        const auto value = number<double>(text);
        if (value < 0 || value > 1) {
            throw std::invalid_argument("Probabilities must be between 0 and 1.");
        }
        return value;
    }

    template<class T>
    void print(T value) {
        std::cout << value;
    }

    void print(double value) {
        if (!std::isfinite(value)) {
            throw std::runtime_error("The calculation exceeded the numeric range.");
        }
        std::cout << value;
    }

    template<class T>
    void print(const std::vector<T>& values) {
        for (std::size_t i = 0; i < values.size(); ++i) {
            if (i) {
                std::cout << ", ";
            }
            print(values[i]);
        }
    }

    void print(const Matrix& rows) {
        for (const auto& row : rows) {
            print(row);
            std::cout << '\n';
        }
    }

    void calculate(std::string_view operation, int count, char** args) {
        const auto field = [&](int i) -> std::string {
            if (i >= count) {
                throw std::invalid_argument("A required input is missing.");
            }
            return args[i];
        };

        if (operation == "gcd") print(gcd(integer(field(0)), integer(field(1))));
        else if (operation == "lcm") print(lcm(integer(field(0), -1000000000, 1000000000),
                                               integer(field(1), -1000000000, 1000000000)));
        else if (operation == "prime") print(is_prime(integer(field(0))));
        else if (operation == "factors") print(prime_factors(integer(field(0), 2)));
        else if (operation == "divisors") print(divisors(integer(field(0), 1)));
        else if (operation == "totient") print(totient(integer(field(0), 1)));
        else if (operation == "square") print(is_perfect_square(integer(field(0))));
        else if (operation == "coprime") print(is_coprime(integer(field(0)), integer(field(1))));
        else if (operation == "vector_add") print(vector_add(vector(field(0)), vector(field(1))));
        else if (operation == "vector_sub") print(vector_sub(vector(field(0)), vector(field(1))));
        else if (operation == "dot") print(vector_dot(vector(field(0)), vector(field(1))));
        else if (operation == "norm") print(vector_norm(vector(field(0))));
        else if (operation == "normalize") {
            const auto values = vector(field(0));
            if (vector_norm(values) == 0) {
                throw std::invalid_argument("Enter a vector with nonzero norm.");
            }
            print(normalized_vector(values));
        }
        else if (operation == "matrix_add") print(matrix_add(matrix(field(0)), matrix(field(1))));
        else if (operation == "matrix_sub") print(matrix_sub(matrix(field(0)), matrix(field(1))));
        else if (operation == "matrix_mul") print(matrix_mul(matrix(field(0)), matrix(field(1))));
        else if (operation == "matrix_vector") print(matrix_vector_mult(matrix(field(0)), vector(field(1))));
        else if (operation == "transpose") print(matrix_transpose(matrix(field(0))));
        else if (operation == "inverse") print(matrix_inverse(matrix(field(0))));
        else if (operation == "determinant") {
            const auto rows = matrix(field(0));
            if (rows.size() > 8) {
                throw std::invalid_argument("Enter a square matrix of at most 8 rows.");
            }
            print(matrix_determinant_recursion(rows));
        }
        else if (operation == "bernoulli") print(bernoulli_trial(probability(field(0))));
        else if (operation == "binomial") {
            const auto n = integer(field(1), 0, 1000);
            const auto k = integer(field(0), 0, n);
            const auto p = probability(field(2));
            print(binomial_pmf(k, n, p));
            std::cout << '\n';
            for (int64_t successes = 0; successes <= n; ++successes) {
                print(binomial_pmf(successes, n, p));
                std::cout << '\n';
            }
        }
        else if (operation == "geometric") {
            const auto k = integer(field(0), 1);
            const auto p = probability(field(1));
            print(geometric_pmf(k, p));
            std::cout << '\n';
            for (int trial = 1; trial <= 30; ++trial) {
                print(geometric_pmf(trial, p));
                std::cout << '\n';
            }
        }
        else if (operation == "expected") {
            const auto weights = vector(field(1));
            for (const double weight : weights) {
                if (weight < 0 || weight > 1) {
                    throw std::invalid_argument("Probabilities must be between 0 and 1.");
                }
            }
            if (std::abs(std::accumulate(weights.begin(), weights.end(), 0.0) - 1) > 1e-9) {
                throw std::invalid_argument("Probabilities must sum to 1.");
            }
            const auto outcomes = vector(field(0));
            print(expected_value(outcomes, weights));
            std::cout << '\n';
            for (std::size_t i = 0; i < outcomes.size(); ++i) {
                print(outcomes[i]);
                std::cout << ' ';
                print(weights[i]);
                std::cout << '\n';
            }
        }
        else if (operation == "simulate") {
            const auto n = integer(field(0), 0, 1000);
            const auto samples = simulate_binomial(n, probability(field(1)),
                static_cast<int>(integer(field(2), 1, 500)));
            print(samples);
            std::cout << '\n';
            std::vector<int> counts(n + 1);
            for (const int successes : samples) {
                ++counts[successes];
            }
            for (const int count : counts) {
                print(count);
                std::cout << '\n';
            }
        }
        else throw std::invalid_argument("Choose an available operation.");
    }
}

int main(int argc, char** argv) {
    if (argc < 2) {
        return 1;
    }
    try {
        std::cout << std::boolalpha << std::setprecision(12);
        calculate(argv[1], argc - 2, argv + 2);
        std::cout << '\n';
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
