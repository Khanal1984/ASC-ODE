#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <tuple>

#include "embeddedtimestepper.hpp"
#include "implicitRK.hpp"
#include "nonlinfunc.hpp"
#include "vector.hpp"

using namespace ASC_ode;

class Arenstorf : public NonlinearFunction {
public:
  size_t dimX() const override { return 4; }
  size_t dimF() const override { return 4; }

  void evaluate(VectorView<> x, VectorView<> f) const override {
    const double N1 = pow((x(0) + mu) * (x(0) + mu) + x(2) * x(2), 3. / 2);
    const double N2 =
        pow((x(0) - mu_hat) * (x(0) - mu_hat) + x(2) * x(2), 3. / 2);

    f(0) = x(1);
    f(1) =
        x(0) + 2 * x(3) - mu_hat * (x(0) + mu) / N1 - mu * (x(0) - mu_hat) / N2;
    f(2) = x(3);
    f(3) = x(2) - 2 * x(1) - mu_hat * x(2) / N1 - mu * x(2) / N2;
  }

  void evaluateDeriv(VectorView<double> x,
                     MatrixView<double> df) const override {
    const double x1 = x(0);
    const double x2 = x(2);
    const double r1x = x1 + mu;
    const double r2x = x1 - mu_hat;
    const double r1Squared = r1x * r1x + x2 * x2;
    const double r2Squared = r2x * r2x + x2 * x2;
    const double invR1Cubed = 1.0 / std::pow(r1Squared, 1.5);
    const double invR2Cubed = 1.0 / std::pow(r2Squared, 1.5);
    const double invR1Fifth = invR1Cubed / r1Squared;
    const double invR2Fifth = invR2Cubed / r2Squared;

    df = 0.0;
    df(0, 1) = 1.0;
    df(1, 0) = 1.0 - mu_hat * (invR1Cubed - 3.0 * r1x * r1x * invR1Fifth) -
               mu * (invR2Cubed - 3.0 * r2x * r2x * invR2Fifth);
    df(1, 2) =
        3.0 * mu_hat * r1x * x2 * invR1Fifth + 3.0 * mu * r2x * x2 * invR2Fifth;
    df(1, 3) = 2.0;
    df(2, 3) = 1.0;
    df(3, 0) = df(1, 2);
    df(3, 1) = -2.0;
    df(3, 2) = 1.0 - mu_hat * (invR1Cubed - 3.0 * x2 * x2 * invR1Fifth) -
               mu * (invR2Cubed - 3.0 * x2 * x2 * invR2Fifth);
  }

private:
  constexpr static double mu = .012277471;
  constexpr static double mu_hat = 1. - mu;
};

double positionErrorKm(VectorView<double> y, VectorView<double> reference) {
  const double dx1 = y(0) - reference(0);
  const double dx2 = y(2) - reference(2);
  return std::sqrt(dx1 * dx1 + dx2 * dx2) * 384000.0;
}

int main() {

  auto rhs = std::make_shared<Arenstorf>();
  const std::tuple argsRK4{RK4a, RK4b, RK4c};
  const auto [a_GaussLegendre, b_GaussLegendre] = computeABfromC(Gauss3c);
  const std::tuple argsGaussLegendre{a_GaussLegendre, b_GaussLegendre, Gauss3c};
  GeneralEmbeddedTimeStepper<ExplicitRungeKutta, ImplicitRungeKutta> ets(
      rhs, argsRK4, argsGaussLegendre);
  const Vector<> y_init{.994, 0, 0, -2.0015851063790825};
  Vector<> y = y_init;

  constexpr double endTime = 17.0652166;
  constexpr double initialTau = 0.001;
  constexpr double tolerance = 1.5e-5;
  constexpr double targetAccuracyKm = 1.0;

  const std::string out_filename{
      "automatic_stepsize_control/arenstorforbit.txt"};
  std::ofstream out_stream{out_filename};
  if (!out_stream) {
    throw std::runtime_error("could not open Arenstorf output file");
  }
  out_stream << std::setprecision(16);
  out_stream << 0.0 << " " << y(0) << " " << y(2) << " " << initialTau
             << '\n';
  const auto print = [&out_stream](double t, VectorView<> currentY,
                                   double tau) {
    out_stream << t << " " << currentY(0) << " " << currentY(2) << ' ' << tau
               << '\n';
  };

  const AdaptiveSolveStats adaptiveStats =
      SolveODE_Adaptive(ets, endTime, initialTau, tolerance, y, 0, print);

  const double adaptiveErrorKm = positionErrorKm(y, y_init);
  if (adaptiveErrorKm > targetAccuracyKm) {
    throw std::runtime_error("adaptive Arenstorf result exceeds 1 km error");
  }

  ExplicitRungeKutta rk4(rhs, RK4a, RK4b, RK4c);
  size_t constantSteps = 0;
  double constantErrorKm = 0.0;
  for (size_t steps = 128; steps <= (1U << 20); steps *= 2) {
    Vector<> y_rk4 = y_init;
    const double tau = endTime / steps;
    for (size_t i = 0; i < steps; ++i) {
      rk4.doStep(tau, y_rk4);
    }
    constantErrorKm = positionErrorKm(y_rk4, y_init);
    if (std::isfinite(constantErrorKm) &&
        constantErrorKm <= targetAccuracyKm) {
      constantSteps = steps;
      break;
    }
  }
  if (constantSteps == 0) {
    throw std::runtime_error("constant-step RK4 did not reach 1 km accuracy");
  }

  std::cout << "Adaptive steps: " << adaptiveStats.acceptedSteps
            << " accepted, " << adaptiveStats.rejectedSteps << " rejected\n"
            << "Adaptive endpoint position error: " << adaptiveErrorKm
            << " km\n"
            << "Constant-step RK4 steps for 1 km accuracy: " << constantSteps
            << " (endpoint error " << constantErrorKm << " km)\n";
}