#include "Newton.hpp"
#include <iostream>
#include <autodiff.hpp>
#include <fstream>
#include <vector>
#include <nonlinfunc.hpp>
#include <cmath>
#include <memory>
#include "implicitRK.hpp"
#include <numbers>

using namespace ASC_ode;


template <typename T>
T func1 (T x, T y)
{
  return x * sin(y);
}

//Add Legendre class to convert it to NonLinearFunction so it can be used in the NewtonSolver
class LegendreFunction : public NonlinearFunction
{
private:
    int m_s;

public:
    LegendreFunction(int s) : m_s(s) {}

    // One unknown and one equation
    size_t dimX() const override { return 1; }
    size_t dimF() const override { return 1; }

    // Evaluate the Legendre polynomial P_s(x)
    void evaluate(VectorView<double> x, VectorView<double> f) const override
    {
      std::vector<double> P;
      LegendrePolynomials(m_s, x(0), P);

      f(0) = P[m_s];
    }

    // Evaluate the derivative P_s'(x) using AutoDiff
    void evaluateDeriv(VectorView<double> x, MatrixView<double> df) const override
    {
      std::vector<AutoDiff<1>> P;
      AutoDiff<1> x_ad{Variable<0, double>(x(0))};

      LegendrePolynomials(m_s, x_ad, P);

      df(0, 0) = P[m_s].deriv()[0];
    }
};


class PendulumAD : public NonlinearFunction
{
private:
  double m_length;
  double m_gravity;

public:
  PendulumAD(double length, double gravity=9.81) : m_length(length), m_gravity(gravity) {}

  size_t dimX() const override { return 2; }
  size_t dimF() const override { return 2; }
  
  void evaluate (VectorView<double> x, VectorView<double> f) const override
  {
    T_evaluate<double>(x, f);
  }

  void evaluateDeriv (VectorView<double> x, MatrixView<double> df) const override
  {
    Vector<AutoDiff<2>> x_ad(2);
    Vector<AutoDiff<2>> f_ad(2);

    x_ad(0) = Variable<0>(x(0));
    x_ad(1) = Variable<1>(x(1));
    T_evaluate<AutoDiff<2>>(x_ad, f_ad);

    for (size_t i = 0; i < 2; i++)
      for (size_t j = 0; j < 2; j++)
         df(i,j) = f_ad(i).deriv()[j];
  }

  template <typename T>
  void T_evaluate (VectorView<T> x, VectorView<T> f) const

  {
    f(0) = x(1);
    f(1) = -m_gravity/m_length*sin(x(0));
  }
};

int main()
{
  double x = 1, y = 2;
  AutoDiff<2> adx = Variable<0>(x);
  AutoDiff<2> ady = Variable<1>(y);

  std::cout << "adx = " << adx << std::endl;
  std::cout << "ady = " << ady << std::endl;

  AutoDiff<2> prod = adx * ady;
  std::cout << "prod = " << prod << std::endl;

  std::cout << "func1(adx, ady) = " << func1(adx, ady) << std::endl;

  double eps = 1e-8;
  std::cout << "numdiff df/dx = " << (func1(x + eps, y) - func1(x-eps, y)) / (2*eps) << std::endl;
  std::cout << "numdiff df/dy = " << (func1(x, y + eps) - func1(x, y-eps)) / (2*eps) << std::endl;


  {
    // we can do second derivatives:
    AutoDiff<1, AutoDiff<1>> addx{Variable<0>(2)};
    std::cout << "addx = " << addx << std::endl;
    // func = x*x
    // func' = 2*x
    // func'' = 2
    std::cout << "addx*addx = " << addx * addx << std::endl;

    // sin(addx) needs cos for AutoDiff, which is an exercise:
    // std::cout << "sin(addx) = " << sin(addx) << std::endl;
  }
  //Legendre polynomials implementation
  std::vector<AutoDiff<1>> P;

  std::ofstream file("legendre_polynomials/legendre.txt");

  file << "x";
  for (int k = 0; k <= 5; ++k)
    file << ",P" << k << ",dP" << k;
  file << "\n";

  // Evaluate on [-1, 1]
  const int num_points = 200;

  for (int j = 0; j <= num_points; ++j){
    //Ranges from -1 to 1 and takes a specific stepsize to get results for 200 x_values
    double x_value = -1.0 + 2.0 *j / num_points;
    AutoDiff<1> x_new{Variable<0, double>(x_value)};
    LegendrePolynomials(5,x_new, P);

    file << x_value;

    for (int k = 0; k <= 5; ++k)
      {
        file << "," << P[k].value()<< "," << P[k].deriv()[0];
      }

    file << "\n";
  }

  file.close();

  //Add Gauss point calculation for the Legendre polynomials  
  //Define pi for the initial guess
  const double pi = std::numbers::pi;

  for (int s = 1; s <= 5; s++)
  {
    std::cout << "\nGauss points for s = " << s << "\n";
    auto func = std::make_shared<LegendreFunction>(s);

    //Add reference points Gauss Legendre
    Vector<> x_gauss(s), w_gauss(s);
    GaussLegendre(x_gauss, w_gauss);

    //Add Newton storing vector for calculated points
    Vector<> x_newton_points(s);

    for (int j = 0; j < s; j++)
    {
      // Initial guess from the exercise
      double x0 = std::cos(pi * (j + 0.75) / (s + 0.5));

      // Create a vector with the initial guess
      Vector<double> x_newton(1);
      x_newton(0) = x0;

      NewtonSolver(func, x_newton);

      //Transform the interval range Legendre [-1,1] -> Gauss points [0,1]
      double c = (x_newton(0) + 1.0) / 2.0;

      x_newton_points(j) = c;
      
    }

    // Reverse the order of Newton points
    for (int i = 0; i < s / 2; i++)
    {
      std::swap(x_newton_points(i), x_newton_points(s - 1 - i));
    }


    std::cout << "NewtonSolver  |  GaussLegendre  |  Error\n";

    for (int i = 0; i < s; i++)
    {
      double error = std::abs(x_newton_points(i) - x_gauss(i));

      std::cout << x_newton_points(i) << "  |  "<< x_gauss(i) << "  |  "<< error << "\n";
    }

  }

  

  //Test of Autodiff class with the Pendulum class
  std::cout << "\n Pendulum test\n";

  // Assume this initial values of the pendulum
  double alpha = 0.5;
  double v = 1.0;


  // Create the pendulum
  PendulumAD pendulum(1.0, 9.81);

  // Set the state vector: x = (alpha, v)
  Vector<double> x1(2);
  x1(0) = alpha;
  x1(1) = v;

  // Storage for the ODE evaluation and Jacobian
  Vector<double> f(2);
  Matrix<double> J(2, 2);

  // Evaluate the ODE
  pendulum.evaluate(x1, f);

  // Calculate derivatives using AutoDiff
  pendulum.evaluateDeriv(x1, J);

  std::cout << "ODE evaluation f(x):\n" << f << "\n";
  std::cout << "Jacobian J(x):\n" << J << "\n";



  return 0;
};