#include "../mechsystem/Newmark.hpp"
#include "../mechsystem/mass_spring.hpp"

#include <fstream>
#include <iomanip>
#include <memory>
#include <stdexcept>
#include <string>

using namespace ASC_ode;

namespace {
constexpr double gravity = 9.81;
constexpr double length = 1.0;
constexpr double tEnd = 2.0;
constexpr int steps = 2'000;

double constraintResidual(VectorView<double> x) {
  return x(0) * x(0) + x(1) * x(1) - length * length;
}

void simulatePendulum(double rhoInf, const std::string &filename) {
  MassSpringSystem<2> mss;
  mss.setGravity({0.0, -gravity});

  const auto anchor = mss.addFix(Fix<2>{{0.0, 0.0}});
  const auto mass = mss.addMass(Mass<2>{1.0, {length, 0.0}});
  mss.addConstraint(DistanceConstraint{length, {anchor, mass}});

  const size_t dimension =
      2 * mss.masses().size() + mss.constraints().size();
  Vector<> x(dimension), dx(dimension), ddx(dimension);
  mss.getState(x, dx, ddx);

  // Start at the rightmost point with a tangential velocity.
  dx(0) = 0.0;
  dx(1) = 1.0;

  // The constraint force at the initial horizontal position is
  // 2*lambda*d = (-1,0), hence lambda=-0.5.
  x(2) = -0.5;

  auto rhs = std::make_shared<MSS_Function<2>>(mss);
  auto massMatrix =
      std::make_shared<Projector>(dimension, 0, 2 * mss.masses().size());

  rhs->evaluate(x, ddx);

  std::ofstream out(filename);
  if (!out) {
    throw std::runtime_error("could not open " + filename);
  }
  out << std::setprecision(17);
  out << 0.0 << ' ' << constraintResidual(x) << ' ' << x(2) << '\n';

  SolveODE_Alpha(
      tEnd, steps, rhoInf, x, dx, ddx, rhs, massMatrix,
      [&out](double t, VectorView<double> currentX) {
        out << t << ' ' << constraintResidual(currentX) << ' '
            << currentX(2) << '\n';
      },
      1e-8, 50);
}
} // namespace

int main() {
  simulatePendulum(1.0, "mechsystem/pendulum_dae_rho1.txt");
  simulatePendulum(0.8, "mechsystem/pendulum_dae_rho08.txt");
}