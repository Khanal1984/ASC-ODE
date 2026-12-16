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
#include <vector>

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

TEST_CASE("Bogacki-Shampine weights have the expected constant-step orders",
          "[EmbeddedRungeKutta]")
{
  auto rhs = std::make_shared<MassSpring>(1.0, 1.0);
  const Vector<> exactSolution{1.0, 0.0};
  auto errorFor = [&](const Vector<> &b, size_t steps) {
    ExplicitRungeKutta method(rhs, a_bogackiShampine, b,
                              c_bogackiShampine);
    Vector<> y{1.0, 0.0};
    const double tau = 2 * std::numbers::pi / steps;
    for (size_t i = 0; i < steps; ++i) {
      method.doStep(tau, y);
    }
    return norm(y - exactSolution);
  };
  constexpr size_t steps = 64;

  const double highOrder =
      std::log2(errorFor(b_bogackiShampine, steps) /
                errorFor(b_bogackiShampine, 2 * steps));
  const double lowOrder =
      std::log2(errorFor(b_hat_bogackiShampine, steps) /
                errorFor(b_hat_bogackiShampine, 2 * steps));

  CHECK_THAT(highOrder, WithinAbs(3.0, 0.1));
  CHECK_THAT(lowOrder, WithinAbs(2.0, 0.1));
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

  GeneralEmbeddedTimeStepper<ExplicitEuler, CrankNicolson> twoMethodPair(
      rhs, std::tuple{}, std::tuple{});
  const double pairErrorAtTol = [&] {
    Vector<> y{1.0, 0.0};
    SolveODE_Adaptive(twoMethodPair, 2 * std::numbers::pi, 0.001, 0.001, y);
    return norm(y - exactSolution);
  }();
  const double pairErrorAtTwiceTol = [&] {
    Vector<> y{1.0, 0.0};
    SolveODE_Adaptive(twoMethodPair, 2 * std::numbers::pi, 0.001, 0.002, y);
    return norm(y - exactSolution);
  }();

  CHECK_THAT(pairErrorAtTwiceTol / pairErrorAtTol,
             WithinAbs(2.0, 0.15));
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

TEST_CASE("Adaptive solver rejects failed steps without changing the state",
          "[SolveODE_Adaptive]")
{
  class RejectLargeSteps : public EmbeddedTimeStepper {
  public:
    using EmbeddedTimeStepper::EmbeddedTimeStepper;

    double doStepWithError(double tau, VectorView<double> y) override {
      y[0] += 100.0;
      if (tau > 0.5) {
        throw std::domain_error("test step failure");
      }
      y[0] -= 100.0;
      y[0] += tau;
      return 0.0;
    }

    int order() const override { return 1; }
  };

  auto rhs = std::make_shared<IdentityFunction>(1);
  RejectLargeSteps stepper(rhs);
  Vector<> y{0.0};
  size_t callbackSteps = 0;
  const auto callback = [&callbackSteps](double, VectorView<double>, double) {
    ++callbackSteps;
  };

  const AdaptiveSolveStats stats =
      SolveODE_Adaptive(stepper, 1.0, 1.0, 1.0, y, 0.0, callback);

  CHECK_THAT(y[0], WithinAbs(1.0, 1e-14));
  CHECK(stats.acceptedSteps == 2);
  CHECK(stats.rejectedSteps == 1);
  CHECK(callbackSteps == 2);
}

TEST_CASE("Adaptive controller applies safety factor inside the root",
          "[SolveODE_Adaptive]")
{
  class FixedErrorStepper : public EmbeddedTimeStepper {
  public:
    using EmbeddedTimeStepper::EmbeddedTimeStepper;

    double doStepWithError(double tau, VectorView<double> y) override {
      y[0] += tau;
      return 0.25;
    }

    int order() const override { return 3; }
  };

  auto rhs = std::make_shared<IdentityFunction>(1);
  FixedErrorStepper stepper(rhs);
  Vector<> y{0.0};
  std::vector<double> acceptedStepSizes;
  const auto callback = [&acceptedStepSizes](
                            double, VectorView<double>, double tau) {
    acceptedStepSizes.push_back(tau);
  };

  SolveODE_Adaptive(stepper, 0.3, 0.1, 0.5, y, 0.0, callback);

  const double expectedSecondStep =
      0.1 * std::pow(0.9 * 0.5 / 0.25, 1.0 / 4.0);
  REQUIRE(acceptedStepSizes.size() >= 2);
  CHECK_THAT(acceptedStepSizes[1], WithinAbs(expectedSecondStep, 1e-14));
}

TEST_CASE("GeneralEmbeddedTimeStepper returns its high-order result",
          "[GeneralEmbeddedTimeStepper]")
{
  auto rhs = std::make_shared<MassSpring>(1.0, 1.0);
  const std::tuple argsRK2{RK2a, RK2b, RK2c};
  const std::tuple argsRK4{RK4a, RK4b, RK4c};
  GeneralEmbeddedTimeStepper<ExplicitRungeKutta, ExplicitRungeKutta> stepper(
      rhs, argsRK2, argsRK4);
  Vector<> y{1.0, 0.0};
  const double tau = 0.1;
  Vector<> low = y;
  Vector<> high = y;
  ExplicitRungeKutta rk2(rhs, RK2a, RK2b, RK2c);
  ExplicitRungeKutta rk4(rhs, RK4a, RK4b, RK4c);
  rk2.doStep(tau, low);
  rk4.doStep(tau, high);

  const double estimatedError = stepper.doStepWithError(tau, y);

  CHECK_THAT(y[0], WithinAbs(high[0], 1e-14));
  CHECK_THAT(y[1], WithinAbs(high[1], 1e-14));
  CHECK_THAT(estimatedError, WithinAbs(norm(high - low), 1e-14));
}
