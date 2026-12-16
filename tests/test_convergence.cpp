// Exercise 5: automatic convergence test with Catch2
// For every method we measure the error at T = 2 pi for N and 2N steps
// and check that the observed order  p = log2( e(tau) / e(tau/2) )
// matches the expected order to within +- 0.1.

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <cmath>
#include <numbers>
#include <string>

#include "embeddedtimestepper.hpp"
#include "mass_spring.hpp"
#include "implicitRK.hpp"

using namespace ASC_ode;
using Catch::Matchers::WithinAbs;


// error at T = 2 pi for N steps, exact solution y(T) = (1, 0)
double computeError(std::string method, int N, int stages = 1)
{
  auto rhs = std::make_shared<MassSpring>(1.0, 1.0);
  std::shared_ptr<TimeStepper> stepper;
  if (method == "GaussLegendre" || method == "RadauIIA")
  {
    Vector<> c(stages), b1(stages);

    if (method == "GaussLegendre")
      GaussLegendre(c, b1);
    else
      GaussRadau(c, b1);

    auto [a, b] = computeABfromC(c);

    stepper = std::make_shared<ImplicitRungeKutta>(rhs, a, b, c);
  }
  else if (method == "ExplicitRK4")
  {
    stages = 4;
    stepper = std::make_shared<ExplicitRungeKutta>(rhs, RK4a, RK4b, RK4c);
  }
  else if (method == "Bogacki-Shampine1")
  {
    stepper = std::make_shared<ExplicitRungeKutta>(rhs, a_bogackiShampine, b_bogackiShampine, c_bogackiShampine);
  }
  else if (method == "Bogacki-Shampine2")
  {
    stepper = std::make_shared<ExplicitRungeKutta>(rhs, a_bogackiShampine, b_hat_bogackiShampine, c_bogackiShampine);
  }
  else
  {
    stepper = MakeStepper(method, rhs);
  }

  double tau = 2*std::numbers::pi / N;
  Vector<> y = { 1, 0 };
  for (int i = 0; i < N; i++)
    stepper->doStep(tau, y);

  return std::sqrt( (y(0)-1)*(y(0)-1) + y(1)*y(1) );
}


// checks the observed order for N = 2^7, ..., 2^11 (each against 2N)
void checkOrder(std::string method, double expectedOrder,  int stages = 1)
{
  for (int p = 7; p <= 11; p++)
  {
    int N = 1 << p;
    double order = std::log2( computeError(method, N, stages) / computeError(method, 2*N, stages) );

    INFO(method << ": N = " << N << ", observed order = " << order);
    REQUIRE_THAT(order, WithinAbs(expectedOrder, 0.1));
  }
}


TEST_CASE("Explicit Euler has order 1", "[convergence]")  { checkOrder("explicit", 1); }
TEST_CASE("Improved Euler has order 2", "[convergence]")  { checkOrder("improved", 2); }
TEST_CASE("Implicit Euler has order 1", "[convergence]")  { checkOrder("implicit", 1); }
TEST_CASE("Crank-Nicolson has order 2", "[convergence]")  { checkOrder("cranknicolson", 2); }

TEST_CASE("Gauss-Legendre s=1 has order 2", "[convergence]"){ checkOrder("GaussLegendre", 2, 1); }
TEST_CASE("Gauss-Legendre s=2 has order 4", "[convergence]"){ checkOrder("GaussLegendre", 4, 2); }
TEST_CASE("Gauss-Legendre s=3 has order 6", "[convergence]"){ checkOrder("GaussLegendre", 6, 3); }


TEST_CASE("Radau IIA s=1 has order 1", "[convergence]"){ checkOrder("RadauIIA", 1, 1); }
TEST_CASE("Radau IIA s=2 has order 3", "[convergence]"){ checkOrder("RadauIIA", 3, 2); }
TEST_CASE("Radau IIA s=3 has order 5", "[convergence]"){ checkOrder("RadauIIA", 5, 3); }

TEST_CASE("Explicit Runge Kutta 4 has order 4", "[convergence]"){ checkOrder("ExplicitRK4", 4, 4); }

TEST_CASE("Bogacki-Shampine 1 has order 2", "convergence") { checkOrder("Bogacki-Shampine1", 3); }
TEST_CASE("Bogacki-Shampine 2 has order 3", "convergence") { checkOrder("Bogacki-Shampine2", 2); }