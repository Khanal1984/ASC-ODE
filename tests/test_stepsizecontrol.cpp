#include "catch2/catch_assertion_info.hpp"
#include "catch2/matchers/catch_matchers.hpp"
#include "mass_spring.hpp"
#include "nonlinfunc.hpp"
#include <cassert>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "implicitRK.hpp"
#include "embeddedtimestepper.hpp"
#include <cmath>
#include <memory>
#include <timestepper.hpp>

using namespace ASC_ode;
using Catch::Matchers::WithinAbs;


TEST_CASE("GeneralEmbeddedTimeStepper Correct Result", "[GeneralEmbeddedTimeStepper]") {

  auto rhs = std::make_shared<MassSpring>(1.0, 1.0);

  Vector<> c_radau(2), b1(2);
  GaussRadau(c_radau, b1);
  auto [a_radau, b_radau] = computeABfromC(c_radau);
  std::tuple args_radau{a_radau, b_radau, c_radau};

  Vector<> c_legendre(2), b1_legendre(2);
  GaussLegendre(c_legendre, b1_legendre);
  auto [a_legendre, b_legendre] = computeABfromC(c_legendre);
  std::tuple args_legendre{a_legendre, b_legendre, c_legendre};

  GeneralEmbeddedTimeStepper<ImplicitRungeKutta, ImplicitRungeKutta> ets(
      rhs, args_radau, args_legendre);

  std::tie(a_legendre, b_legendre) = computeABfromC(c_legendre);
  args_legendre = {a_legendre, b_legendre, c_legendre};
  ImplicitRungeKutta legendre(rhs, a_legendre, b_legendre, c_legendre);

  double tau = .001;
  double T = 2 * std::numbers::pi;
  size_t N = T / tau;
  Vector<> y_embedded = {1, 0};
  Vector<> y_legendre = {1, 0};

  for (size_t i = 0; i < N; i++)
  {
    legendre.doStep(tau, y_legendre);
    ets.doStep(tau, y_embedded);
  }

  CHECK_THAT( y_legendre[0],Catch::Matchers::WithinRel(y_embedded[0]));
  CHECK_THAT( y_legendre[1],Catch::Matchers::WithinRel(y_embedded[1]));
}

/* TEST_CASE("SolveODE_Adaptive proportional error", "SlveODE_Adaptive")
{
  auto rhs = std::make_shared<MassSpring>(1.0, 1.0);
  
  Vector<> c_legendre(3), b1_legendre(3);
  GaussLegendre(c_legendre, b1_legendre);
  auto [a_legendre, b_legendre] = computeABfromC(c_legendre);
  std::tuple args_legendre = {a_legendre, b_legendre, c_legendre};

  GeneralEmbeddedTimeStepper<ExplicitEuler, ImplicitRungeKutta> ets(
      rhs, std::tuple{}, args_legendre);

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
} */

TEST_CASE("GeneralEmbeddedTimeStepper order", "[GeneralEmbeddedTimeStepper]")
{
  auto rhs = std::make_shared<IdentityFunction>(2);
  GeneralEmbeddedTimeStepper<ExplicitEuler, CrankNicolson> ets1(rhs, std::tuple{}, std::tuple{});
  REQUIRE(ets1.order() == 1);

  const std::tuple args_rk2{RK2a, RK2b, RK2c};
  const std::tuple args_rk4{RK4a, RK4b, RK4c};
  GeneralEmbeddedTimeStepper<ExplicitRungeKutta, ExplicitRungeKutta> ets2(rhs, args_rk2, args_rk4);
  REQUIRE(ets2.order() == 2);

  auto [Gauss3a,Gauss3b] = computeABfromC (Gauss3c);
  std::tuple args_gausslegendre3 = {Gauss3a, Gauss3b, Gauss3c};

  GeneralEmbeddedTimeStepper<ExplicitRungeKutta, ImplicitRungeKutta> ets3(rhs, args_rk4, args_gausslegendre3);
  REQUIRE(ets3.order() == 4);
}

TEST_CASE("Order computation", "[EmbeddedRungeKutta]")
{
  auto rhs = std::make_shared<IdentityFunction>(2);
  EmbeddedRungeKutta ets1(rhs, a_bogackiShampine, b_bogackiShampine, b_hat_bogackiShampine, c_bogackiShampine);
  REQUIRE(ets1.order() == 2);

  EmbeddedRungeKutta ets2(rhs, a_heunEuler, b_heunEuler, b_hat_heunEuler, c_heunEuler);
  REQUIRE(ets2.order() == 1);
}

TEST_CASE("EmbeddedRungeKutta error estimate combines stages",
          "[EmbeddedRungeKutta]")
{
  auto rhs = std::make_shared<IdentityFunction>(1);
  EmbeddedRungeKutta ets(rhs, a_heunEuler, b_heunEuler, b_hat_heunEuler,
                         c_heunEuler);
  Vector<> y{1.0};

  const double errorEstimate = ets.doStepWithError(0.1, y);

  CHECK_THAT(y(0), WithinAbs(1.105, 1e-14));
  CHECK_THAT(errorEstimate, WithinAbs(0.005, 1e-14));
}

TEST_CASE("Adaptive endpoint error scales with tolerance",
          "[SolveODE_Adaptive]")
{
  auto rhs = std::make_shared<MassSpring>(1.0, 1.0);
  EmbeddedRungeKutta ets(rhs, a_bogackiShampine, b_bogackiShampine,
                         b_hat_bogackiShampine, c_bogackiShampine);
  const Vector<> exactSolution{1.0, 0.0};
  auto endpointError = [&](double tol) {
    Vector<> y{1.0, 0.0};
    SolveODE_Adaptive(ets, 2 * std::numbers::pi, 0.001, tol, y);
    return norm(y - exactSolution);
  };

  const double errorAtTol = endpointError(0.001);
  const double errorAtTwiceTol = endpointError(0.002);

  CHECK_THAT(errorAtTwiceTol / errorAtTol, WithinAbs(2.0, 0.15));
}

TEST_CASE("Embedded steppers accept a custom error norm",
          "[EmbeddedTimeStepper]")
{
  auto rhs = std::make_shared<IdentityFunction>(1);
  const auto scaledNorm = [](VectorView<double> error, VectorView<double> y) {
    return std::abs(error[0]) / (1.0 + std::abs(y[0]));
  };

  EmbeddedRungeKutta rk(rhs, a_heunEuler, b_heunEuler, b_hat_heunEuler,
                        c_heunEuler);
  rk.setErrorNorm(scaledNorm);
  Vector<> y_rk{1.0};
  const double rkError = rk.doStepWithError(0.1, y_rk);
  CHECK_THAT(rkError, WithinAbs(0.005 / (1.0 + 1.105), 1e-14));

  GeneralEmbeddedTimeStepper<ExplicitEuler, CrankNicolson> pair(
      rhs, std::tuple{}, std::tuple{});
  pair.setErrorNorm(scaledNorm);
  Vector<> y_pair{1.0};
  const double pairError = pair.doStepWithError(0.1, y_pair);
  CHECK_THAT(pairError,
             WithinAbs((1.1052631578947367 - 1.1) / (1.0 + 1.1052631578947367),
                       1e-14));
}
