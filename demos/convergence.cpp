// Task 4: convergence study
// Solves the mass-spring system up to T = 2*pi with N = 2^4 ... 2^12 steps
// for every method, and writes the error at T to convergence_<method>.txt

#include <iostream>
#include <fstream>
#include <numbers>
#include <cmath>
#include <string>

#include <nonlinfunc.hpp>
#include <timestepper.hpp>
#include <implicitRK.hpp>

using namespace ASC_ode;


// the same mass-spring system as in test_ode.cpp
class MassSpring : public NonlinearFunction
{
private:
  double mass;
  double stiffness;

public:
  MassSpring(double m, double k) : mass(m), stiffness(k) {}

  size_t dimX() const override { return 2; }
  size_t dimF() const override { return 2; }
  
  void evaluate (VectorView<double> x, VectorView<double> f) const override
  {
    f(0) = x(1);
    f(1) = -stiffness/mass*x(0);
  }
  
  void evaluateDeriv (VectorView<double> x, MatrixView<double> df) const override
  {
    df = 0.0;
    df(0,1) = 1;
    df(1,0) = -stiffness/mass;
  }
};


// runs one method with N steps up to T = 2 pi,
// returns the distance to the exact solution y(T) = (1, 0)
double computeError(std::string method, int N, int stages = 1)
{
  auto rhs = std::make_shared<MassSpring>(1.0, 1.0);

  // a pointer to the PARENT class can hold any of the children
  std::shared_ptr<TimeStepper> stepper;
  if (method == "ExplicitEuler") stepper = std::make_shared<ExplicitEuler>(rhs);
  if (method == "ImprovedEuler") stepper = std::make_shared<ImprovedEuler>(rhs);
  if (method == "ImplicitEuler") stepper = std::make_shared<ImplicitEuler>(rhs);
  if (method == "CrankNicolson") stepper = std::make_shared<CrankNicolson>(rhs);

  if (method == "GaussLegendre")
    {
      Vector<> c(stages), b1(stages);
      GaussLegendre(c, b1);
      auto [a, b] = computeABfromC(c);

      stepper = std::make_shared<ImplicitRungeKutta>(rhs, a, b, c);
    }

  if (method == "RadauIIA")
    {
      Vector<> c(stages), b1(stages);
      GaussRadau(c, b1);
      auto [a, b] = computeABfromC(c);

      stepper = std::make_shared<ImplicitRungeKutta>(rhs, a, b, c);
    }
  if (method == "ExplicitRK4")
    {
      stages = 4;
      stepper = std::make_shared<ExplicitRungeKutta>(rhs, RK4a, RK4b, RK4c);
    }

  double T = 2*std::numbers::pi;
  double tau = T / N;
  Vector<> y = { 1, 0 };

  for (int i = 0; i < N; i++)
    stepper->doStep(tau, y);

  return std::sqrt( (y(0)-1)*(y(0)-1) + y(1)*y(1) );
}


int main()
{
  std::string methods[] = { "ExplicitEuler", "ImprovedEuler", "ImplicitEuler", "CrankNicolson", "GaussLegendre", "RadauIIA", "ExplicitRK4" };
  
  int stages[] = {1, 2, 3};

  for (std::string method : methods)
  {
    for (int s : stages)
    {
      if (method != "GaussLegendre" && method != "RadauIIA" && s > 1)
          continue;
      
      if (method == "ExplicitRK4")
        s=4;

      std::string filename = "results_Timestepper/convergence/convergence_" + method;

      if (method == "GaussLegendre" || method == "RadauIIA")
          filename += "_s" + std::to_string(s);

      filename += ".txt";

      std::ofstream outfile(filename);

      std::cout << "--- " << method << " s = " << s << std::endl;
    

      for (int p = 4; p <= 12; p++)
      {
        int N = 1 << p;                          // 2^p : 16, 32, ..., 4096
        double tau = 2*std::numbers::pi / N;
        double error = computeError(method, N, s);

        std::cout << N << "  " << tau << "  " << error << std::endl;
        outfile   << N << "  " << tau << "  " << error << std::endl;
      }
    }
  }
}