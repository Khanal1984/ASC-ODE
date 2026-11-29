// Exercise 6: RC circuit
//   U_C + R C U_C' = U_0(t),   U_0(t) = cos(100 pi t),   U_C(0) = 0
// Autonomous form: the time t becomes a second unknown with t' = 1:
//   y = (U_C, t)
//   y0' = ( cos(100 pi y1) - y0 ) / (R C)
//   y1' = 1

#include <iostream>
#include <fstream>
#include <numbers>
#include <cmath>
#include <string>

#include <nonlinfunc.hpp>
#include <timestepper.hpp>

using namespace ASC_ode;


class RCCircuit : public NonlinearFunction
{
private:
  double R;
  double C;

public:
  RCCircuit(double r, double c) : R(r), C(c) {}

  size_t dimX() const override { return 2; }
  size_t dimF() const override { return 2; }

  void evaluate (VectorView<double> x, VectorView<double> f) const override
  {
    double omega = 100*std::numbers::pi;
    f(0) = (std::cos(omega*x(1)) - x(0)) / (R*C);
    f(1) = 1;
  }

  void evaluateDeriv (VectorView<double> x, MatrixView<double> df) const override
  {
    double omega = 100*std::numbers::pi;
    df = 0.0;
    df(0,0) = -1 / (R*C);
    df(0,1) = -omega * std::sin(omega*x(1)) / (R*C);
  }
};


// solves the RC circuit with one method and writes  t  U_C  to a file
void run(std::string method, double R, double C, double tend, int steps, std::string filename)
{
  auto rhs = std::make_shared<RCCircuit>(R, C);

  std::shared_ptr<TimeStepper> stepper;
  if (method == "ExplicitEuler") stepper = std::make_shared<ExplicitEuler>(rhs);
  if (method == "ImprovedEuler") stepper = std::make_shared<ImprovedEuler>(rhs);
  if (method == "ImplicitEuler") stepper = std::make_shared<ImplicitEuler>(rhs);
  if (method == "CrankNicolson") stepper = std::make_shared<CrankNicolson>(rhs);

  double tau = tend / steps;
  Vector<> y = { 0, 0 };          // U_C(0) = 0, t = 0

  std::ofstream outfile (filename);
  outfile << y(1) << "  " << y(0) << std::endl;
  for (int i = 0; i < steps; i++)
  {
    stepper->doStep(tau, y);
    outfile << y(1) << "  " << y(0) << std::endl;
  }
}


int main()
{
  std::string methods[] = { "ExplicitEuler", "ImplicitEuler", "CrankNicolson" };
  int stepsList[] = { 100, 1000, 10000 };
  double tend = 0.1;              // 5 periods of the source (period = 0.02)

  for (std::string method : methods)
    for (int steps : stepsList)
    {
      // parameter set A: R = C = 1
      run(method, 1, 1, tend, steps, "rc_A_" + method + "_N" + std::to_string(steps) + ".txt");
      // parameter set B: R = 100, C = 1e-6
      run(method, 100, 1e-6, tend, steps, "rc_B_" + method + "_N" + std::to_string(steps) + ".txt");
    }

  std::cout << "done, wrote rc_*.txt" << std::endl;
}