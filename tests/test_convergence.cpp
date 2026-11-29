// Exercise 5: automatic convergence test with Catch2
// For every method we measure the error at T = 2 pi for N and 2N steps
// and check that the observed order  p = log2( e(tau) / e(tau/2) )
// matches the expected order to within +- 0.1.

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <cmath>
#include <numbers>
#include <string>

#include "mass_spring.hpp"

using namespace ASC_ode;
using Catch::Matchers::WithinAbs;


// error at T = 2 pi for N steps, exact solution y(T) = (1, 0)
double computeError(std::string method, int N)
{
  auto rhs = std::make_shared<MassSpring>(1.0, 1.0);
  auto stepper = MakeStepper(method, rhs);

  double tau = 2*std::numbers::pi / N;
  Vector<> y = { 1, 0 };
  for (int i = 0; i < N; i++)
    stepper->doStep(tau, y);

  return std::sqrt( (y(0)-1)*(y(0)-1) + y(1)*y(1) );
}


// checks the observed order for N = 2^7, ..., 2^11 (each against 2N)
void checkOrder(std::string method, double expectedOrder)
{
  for (int p = 7; p <= 11; p++)
  {
    int N = 1 << p;
    double order = std::log2( computeError(method, N) / computeError(method, 2*N) );

    INFO(method << ": N = " << N << ", observed order = " << order);
    REQUIRE_THAT(order, WithinAbs(expectedOrder, 0.1));
  }
}


TEST_CASE("Explicit Euler has order 1", "[convergence]")  { checkOrder("explicit", 1); }
TEST_CASE("Improved Euler has order 2", "[convergence]")  { checkOrder("improved", 2); }
TEST_CASE("Implicit Euler has order 1", "[convergence]")  { checkOrder("implicit", 1); }
TEST_CASE("Crank-Nicolson has order 2", "[convergence]")  { checkOrder("cranknicolson", 2); }