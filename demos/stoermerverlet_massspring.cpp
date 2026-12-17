#include "../mechsystem/stoermerverlet.hpp"
#include "../mechsystem/mass_spring.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <string>

namespace {
constexpr size_t numberOfMasses = 5;
constexpr double mass = 1.0;
constexpr double springLength = 1.0;
constexpr double springStiffness = 100.0;

double runVerlet(double tau, double tEnd,
                 std::shared_ptr<MSS_Function<1>> rhs, Vector<> x,
                 Vector<> dx, Vector<> equilibrium,
                 const std::string &filename) {
  double maximumDeviation = 0.0;
  const int steps = static_cast<int>(std::ceil(tEnd / tau));
  std::ofstream outStream(filename);
  if (!outStream) {
    throw std::runtime_error("could not open " + filename);
  }

  outStream << 0.0;
  for (size_t i = 0; i < x.size(); ++i) {
    outStream << ' ' << x(i);
  }
  outStream << '\n';

  SolveODE_Verlet(
      tEnd, steps, x, dx, rhs,
      [&maximumDeviation, &equilibrium, &outStream](
          double t, VectorView<double> currentX, VectorView<double>) {
        outStream << t;
        for (size_t i = 0; i < currentX.size(); ++i) {
          maximumDeviation =
              std::max(maximumDeviation,
                       std::abs(currentX(i) - equilibrium(i)));
          outStream << ' ' << currentX(i);
        }
        outStream << '\n';
      });
  return maximumDeviation;
}
} // namespace

int main() {
  MassSpringSystem<1> mss;
  mss.setGravity({0.0});

  const auto leftFix = mss.addFix(Fix<1>{{0.0}});
  Connector previous = leftFix;

  for (size_t i = 0; i < numberOfMasses; ++i) {
    const double equilibriumPosition = static_cast<double>(i + 1);
    mss.addMass(Mass<1>{mass, {equilibriumPosition}});
    const auto current =
        Connector{Connector::MASS, i};
    mss.addSpring(Spring{springLength, springStiffness,
                          {previous, current}});
    previous = current;
  }

  const auto rightFix = mss.addFix(Fix<1>{{numberOfMasses + 1.0}});
  mss.addSpring(
      Spring{springLength, springStiffness, {previous, rightFix}});

  auto rhs = std::make_shared<MSS_Function<1>>(mss);
  const size_t dimension = numberOfMasses;
  Vector<> x(dimension), dx(dimension), ddx(dimension);
  mss.getState(x, dx, ddx);
  Vector<> equilibrium = x;

  // Excite the highest-frequency linear mode.
  for (size_t i = 0; i < dimension; ++i) {
    x(i) += 0.01 *
            std::sin((i + 1) * numberOfMasses * std::numbers::pi /
                     (numberOfMasses + 1));
  }

  // For a 1D chain of equal masses and springs, the eigenvalues of
  // the linearized acceleration Jacobian are
  // -4*k/m*sin^2(j*pi/(2*(N+1))), j=1,...,N.
  double largestAngularFrequency = 0.0;
  for (size_t j = 1; j <= numberOfMasses; ++j) {
    const double angularFrequency =
        2.0 * std::sqrt(springStiffness / mass) *
        std::sin(j * std::numbers::pi / (2.0 * (numberOfMasses + 1)));
    largestAngularFrequency =
        std::max(largestAngularFrequency, angularFrequency);
  }

  const double maximumStableTau = 2.0 / largestAngularFrequency;
  const double stableTau = 0.99 * maximumStableTau;
  const double unstableTau = 1.01 * maximumStableTau;
  const double tEnd = 20.0;

  const double stableDeviation =
      runVerlet(stableTau, tEnd, rhs, x, dx, equilibrium,
                "mechsystem/stoermerverlet_stable.txt");
  const double unstableDeviation =
      runVerlet(unstableTau, tEnd, rhs, x, dx, equilibrium,
                "mechsystem/stoermerverlet_unstable.txt");

  std::cout << "Linearized maximum angular frequency: "
            << largestAngularFrequency << '\n';
  std::cout << "Theoretical maximum stable tau: " << maximumStableTau << '\n';
  std::cout << "Stable tau: " << stableTau
            << ", maximum deviation: " << stableDeviation << '\n';
  std::cout << "Unstable tau: " << unstableTau
            << ", maximum deviation: " << unstableDeviation << '\n';
}