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
    // TODO: implement
  }

private:
  constexpr static double mu = .012277471;
  constexpr static double mu_hat = 1. - mu;
};

int main() {

  auto rhs = std::make_shared<Arenstorf>();
  const std::tuple argsRK4{RK4a, RK4b, RK4c};
  const auto [a_GaussLegendre, b_GaussLegendre] = computeABfromC(Gauss3c);
  const std::tuple argsGuassLegendre{a_GaussLegendre, b_GaussLegendre, Gauss3c};
  GeneralEmbeddedTimeStepper<ExplicitRungeKutta, ImplicitRungeKutta> ets(
      rhs, argsRK4, argsGuassLegendre);
  Vector<> y{.994, 0, 0, -2.0015851063790825};

  constexpr auto print = [](double t, VectorView<> currentY) { std::cout << t << " " << currentY(0) << ' ' << currentY(3) << std::endl; };

  SolveODE_Adaptive(ets, 17.0652166, .001, .0000001, y, 0, print);
}