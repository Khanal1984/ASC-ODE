#include "../mechsystem/mass_spring.hpp"
#include "../mechsystem/stoermerverlet.hpp"
#include "autodiff.hpp"
#include "embeddedtimestepper.hpp"
#include "mass_spring.hpp"
#include "nonlinfunc.hpp"
#include "timestepper.hpp"
#include <fstream>
#include <memory>
#include <numbers>

using namespace ASC_ode;

class PendulumAD : public NonlinearFunction {
private:
  double m_length;
  double m_gravity;

public:
  PendulumAD(double length, double gravity = 9.81)
      : m_length(length), m_gravity(gravity) {}

  size_t dimX() const override { return 2; }
  size_t dimF() const override { return 2; }

  void evaluate(VectorView<double> x, VectorView<double> f) const override {
    T_evaluate<double>(x, f);
  }

  void evaluateDeriv(VectorView<double> x,
                     MatrixView<double> df) const override {
    Vector<AutoDiff<2>> x_ad(2);
    Vector<AutoDiff<2>> f_ad(2);

    x_ad(0) = Variable<0>(x(0));
    x_ad(1) = Variable<1>(x(1));
    T_evaluate<AutoDiff<2>>(x_ad, f_ad);

    for (size_t i = 0; i < 2; i++)
      for (size_t j = 0; j < 2; j++)
        df(i, j) = f_ad(i).deriv()[j];
  }

  template <typename T>
  void T_evaluate(VectorView<T> x, VectorView<T> f) const

  {
    f(0) = x(1);
    f(1) = -m_gravity / m_length * sin(x(0));
  }

  Vector<> getPosition(double alpha) {
    return {m_length * sin(alpha), -m_length * cos(alpha)};
  }
  double computeEnergy(Vector<> position, Vector<> y, double mass) {
    const double velocity = y[1] * m_length;
    const double e_kin = .5 * mass * velocity * velocity;
    const double e_pot = mass * m_gravity * (position[1] + m_length);
    return e_kin + e_pot;
  }
};

class Pendulum : public NonlinearFunction {

public:
  Pendulum(double length) : m_length(length) {}

  size_t dimF() const override { return 1; }

  size_t dimX() const override { return 1; }

  void evaluate(VectorView<double> x, VectorView<double> f) const override {
    f(0) = -g / m_length * sin(x[0]);
  }

  void evaluateDeriv(VectorView<double> x,
                     MatrixView<double> df) const override {
    df(0, 0) = -g / m_length * cos(x[0]);
  }

  Vector<> getPosition(double alpha) {
    return {m_length * sin(alpha), -m_length * cos(alpha)};
  }

  double computeEnergy(Vector<> position, double angular_velocity, double mass) {
    const double velocity = angular_velocity * m_length;
    const double e_kin = .5 * mass * velocity * velocity;
    const double e_pot = mass * g * (position[1] + m_length);
    return e_kin + e_pot;
  }

private:
  double m_length;
  static constexpr double g = 9.81;
};

inline std::unique_ptr<TimeStepper>
MakeStepper(const std::string &name, std::shared_ptr<NonlinearFunction> rhs) {
  if (name == "expliciteuler")
    return std::make_unique<ExplicitEuler>(rhs);
  if (name == "improved")
    return std::make_unique<ImprovedEuler>(rhs);
  if (name == "impliciteuler")
    return std::make_unique<ImplicitEuler>(rhs);
  if (name == "cranknicolson")
    return std::make_unique<CrankNicolson>(rhs);
  throw std::invalid_argument(
      "unknown method: " + name +
      " (use explicit, improved, implicit or cranknicolson)");
}

void printEnergy(const std::string &methodName) {
  const double tEnd = 2'000 * std::numbers::pi * sqrt(1. / 9.81);
  const double tau = 1e-3;
  const double tol = 1e-5;
  const double length = 1.;
  const double mass = 1;
  std::ofstream out_stream{"mechsystem/pendulum_" + methodName + ".txt"};

  if (methodName == "stoermerverlet") {
    auto rhs = std::make_shared<Pendulum>(length);
    Vector<> x{std::numbers::pi / 2};
    Vector<> dx{0};
    const auto print = [&rhs, &out_stream, mass](double t, VectorView<double> x,
                                                 VectorView<double> dx) {
      Vector<> position = rhs->getPosition(x[0]);
      Vector<> y{x[0], dx[0]};
      const double energy = rhs->computeEnergy(position, dx[0], mass);
      out_stream << t << ' ' << position[0] << ' ' << position[1] << ' '
                 << energy << std::endl;
    };
    SolveODE_Verlet(tEnd, tEnd / tau, x, dx, rhs, print);
  } else {
    auto rhs = std::make_shared<PendulumAD>(length);
    Vector<> y_init{std::numbers::pi / 2, 0.};
    Vector<> y = y_init;
    auto stepper = MakeStepper(methodName, rhs);

    for (double t = 0; t < tEnd; t += tau) {
      stepper->doStep(tau, y);
      Vector<> position = rhs->getPosition(y[0]);
      const double energy = rhs->computeEnergy(position, y, mass);
      out_stream << t << ' ' << position[0] << ' ' << position[1] << ' '
                 << energy << std::endl;
    }
  }
}

int main() {
  /* MassSpringSystem<3> pendulum;
  pendulum.setGravity({0,0, -9.81});
  Vector<> anchorPosition {0, 0,  0};
  const auto anchorConnector = pendulum.addFix({anchorPosition});
  const Mass<3> mass{1, {1, 0, 0}};
  const auto massConnector = pendulum.addMass(mass);
  const double stiffness = 100'000;
  Spring stick{1, stiffness, {anchorConnector, massConnector}};
  pendulum.addSpring(stick);
  DistanceConstraint distanceConstraint{1, {anchorConnector, massConnector}};
  pendulum.addConstraint(distanceConstraint);

  auto mss_function = std::make_shared<MSS_Function<3>>(pendulum);
  auto mass_function = std::make_shared<Projector>(3, 0, stiffness);
  Vector<> x (3);
  Vector<> dx(3);
  Vector<> dxx(3);

  SolveODE_Newmark(double tend, int steps, VectorView<double> x,
  VectorView<double> dx, std::shared_ptr<NonlinearFunction> rhs,
  std::shared_ptr<NonlinearFunction> mass) */

  std::vector<std::string> methodNames{"stoermerverlet", "expliciteuler",
                                       "impliciteuler", "cranknicolson"};
  for (const std::string &methodName : methodNames) {
    printEnergy(methodName);
  }
}