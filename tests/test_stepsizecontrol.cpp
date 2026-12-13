#include "catch2/catch_assertion_info.hpp"
#include "mass_spring.hpp"
#include "nonlinfunc.hpp"
#include <cassert>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <memory>
#include <timestepper.hpp>
#include "implicitRK.hpp"

using namespace ASC_ode;
using Catch::Matchers::WithinAbs;

double computeError(double tau) {
  auto rhs = std::make_shared<MassSpring>(1.0, 1.0);
  Vector<> c(5), b1(5);
  GaussRadau(c, b1);
  auto [a, b] = computeABfromC(c);
  auto crankNicolson = std::make_shared<CrankNicolson>(rhs);
  std::tuple<> cnArgs = {};
  std::tuple<Matrix<>, Vector<>, Vector<>> irkArgs = {a, b, c};
  GeneralEmbeddedTimeStepper<CrankNicolson, ImplicitRungeKutta> ets(rhs, {}, irkArgs);
  ImplicitRungeKutta randau(rhs, a, b, c);
  double T = 2 * std::numbers::pi;
  size_t N = T / tau;
  Vector<> y_embedded = {1, 0};
  Vector<> y_cn = {1, 0};

  for (size_t i = 0; i < N; i++) {
    ets.doStep(tau, y_embedded);
    randau.doStep(tau, y_cn);
  }

  return ets.doStepWithError(tau, y_embedded);
}

int main() {
  double error1 = computeError(.02);
  double error2 = computeError(.01);
  int order = std::round(log2(error1 / error2));
  std::cout << "order: " << order << std::endl;

  // std::cout << "order: " << ets.order();
}
