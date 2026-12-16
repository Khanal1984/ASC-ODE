#include <cmath>
#include <fstream>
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
    df(1, 0) =
        1.0 - mu_hat * (invR1Cubed - 3.0 * r1x * r1x * invR1Fifth) -
        mu * (invR2Cubed - 3.0 * r2x * r2x * invR2Fifth);
    df(1, 2) =
        3.0 * mu_hat * r1x * x2 * invR1Fifth +
        3.0 * mu * r2x * x2 * invR2Fifth;
    df(1, 3) = 2.0;
    df(2, 3) = 1.0;
    df(3, 0) = df(1, 2);
    df(3, 1) = -2.0;
    df(3, 2) =
        1.0 - mu_hat * (invR1Cubed - 3.0 * x2 * x2 * invR1Fifth) -
        mu * (invR2Cubed - 3.0 * x2 * x2 * invR2Fifth);
  }

private:
  constexpr static double mu = .012277471;
  constexpr static double mu_hat = 1. - mu;
};

double differenceNorm(const Vector<> v1, const Vector<> v2)
{
  double squareSum = 0;
  for (size_t i = 0; i < v1.size(); i++)
  {
    const double currentDifference = v1[i] - v2[i];
    squareSum += currentDifference * currentDifference;
  }

  return sqrt(squareSum);
}

int main() {

  auto rhs = std::make_shared<Arenstorf>();
  int stages_radau = 5;
  Vector<> c_radau(stages_radau), b1_radau(stages_radau);
  GaussRadau(c_radau, b1_radau);
  auto [a_radau, b_radau] = computeABfromC(c_radau);
  std::tuple argsRadau = {a_radau, b_radau, c_radau};
  const auto [a_GaussLegendre, b_GaussLegendre] = computeABfromC(Gauss3c);
  const std::tuple argsGuassLegendre{a_GaussLegendre, b_GaussLegendre, Gauss3c};
  GeneralEmbeddedTimeStepper<ImplicitRungeKutta, ImplicitRungeKutta> ets(
      rhs, argsRadau, argsGuassLegendre);
  const Vector<> y_init{.994, 0, 0, -2.0015851063790825};
  Vector<> y = y_init;

  const double initial_tau = .000001;

  const std::string out_filename{"automatic_stepsize_control/arenstoforbit.txt"};
  std::ofstream out_stream{out_filename};
  out_stream << 0.0 << " " << y(0) << " " << y(2) << initial_tau << std::endl;
  const auto print = [&out_stream](double t, VectorView<> currentY, double tau) {
    out_stream << t << " " << currentY(0) << " " << currentY(2) << ' ' << tau << std::endl;
  };

  SolveODE_Adaptive(ets, 17.0652166, initial_tau, 1e-14, y, 0, print);
  const double enderror = differenceNorm(y, y_init);
  std::cout << "error: " << enderror * 384404 << std::endl;
}