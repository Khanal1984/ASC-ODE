#include "catch2/catch_assertion_info.hpp"
#include "mass_spring.hpp"
#include "nonlinfunc.hpp"
#include <cassert>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "implicitRK.hpp"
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