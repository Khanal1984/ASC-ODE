#include "catch2/catch_assertion_info.hpp"
#include "catch2/matchers/catch_matchers.hpp"
#include "mass_spring.hpp"
#include "nonlinfunc.hpp"
#include <cassert>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "implicitRK.hpp"
#include <cmath>
#include <memory>
#include <timestepper.hpp>

using namespace ASC_ode;
using Catch::Matchers::WithinAbs;


TEST_CASE("GeneralEmbeddedTimeStepper Correct Result", "[GeneralEmbeddedTimeStepper]") {

  auto rhs = std::make_shared<MassSpring>(1.0, 1.0);

  Vector<> c_radau(5), b1(5);
  GaussRadau(c_radau, b1);
  auto [a_radau, b_radau] = computeABfromC(c_radau);
  std::tuple<Matrix<>, Vector<>, Vector<>> args_radau = {a_radau, b_radau,
                                                         c_radau};

  Vector<> c_legendre(5), b1_legendre(5);
  GaussLegendre(c_legendre, b1_legendre);
  auto [a_legendre, b_legendre] = computeABfromC(c_legendre);
  std::tuple args_legendre = {a_legendre, b_legendre, c_legendre};

  GeneralEmbeddedTimeStepper<ImplicitRungeKutta, ImplicitRungeKutta> ets(
      rhs, args_radau, args_legendre);

  ImplicitRungeKutta radau(rhs, a_radau, b_radau, c_radau);

  double tau = .001;
  double T = 2 * std::numbers::pi;
  size_t N = T / tau;
  Vector<> y_embedded = {1, 0};
  Vector<> y_radau = {1, 0};

  for (size_t i = 0; i < N; i++)
  {
    radau.doStep(tau, y_radau);
    ets.doStep(tau, y_embedded);
  }

  std::cout << "radau " << y_radau[0] << " embedded " << y_embedded[0] << std::endl;
  CHECK_THAT( y_radau[0],Catch::Matchers::WithinRel(y_embedded[0]));
  CHECK_THAT( y_radau[0],Catch::Matchers::WithinRel(y_embedded[0]));
}

TEST_CASE("SolveODE_Adaptive proportional error", "SlveODE_Adaptive")
{
  auto rhs = std::make_shared<MassSpring>(1.0, 1.0);

  Vector<> c_radau(5), b1(5);
  GaussRadau(c_radau, b1);
  auto [a_radau, b_radau] = computeABfromC(c_radau);
  

  Vector<> c_legendre(5), b1_legendre(5);
  GaussLegendre(c_legendre, b1_legendre);
  auto [a_legendre, b_legendre] = computeABfromC(c_legendre);
  std::tuple args_legendre = {a_legendre, b_legendre, c_legendre};

  GeneralEmbeddedTimeStepper<ExplicitEuler, ImplicitRungeKutta> ets(
      rhs, {}, args_legendre);

  double tau = .001;
  double T = 100 * std::numbers::pi;
  size_t N = T / tau;

  std::array<double, 3> tols{1., .5, .25};
  std::array<Vector<>, 3> ys{Vector<>{1.,0.}, Vector<>{1., 0.}, Vector<>{1., 0.}};
  std::array<double, 3> errors{};
  Vector<> exactSolution{1, 0};
  for (size_t i = 0; i < 3; i++)
  {
    Vector<>& currentY = ys[i];
    SolveODE_Adaptive(ets, T, tau, tols[i], currentY);
    double errx = currentY(0) - exactSolution(0);
    double erry = currentY(1) - exactSolution(1);
    errors[i] = sqrt(errx*errx + erry*erry);
  }

  REQUIRE_THAT(errors[0]/errors[1], Catch::Matchers::WithinRel(errors[1]/errors[2]));
}