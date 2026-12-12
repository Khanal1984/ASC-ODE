#include <iostream>
#include <autodiff.hpp>
#include <fstream>
#include <vector>
#include <nonlinfunc.hpp>

using namespace ASC_ode;


template <typename T>
T func1 (T x, T y)
{
  return x * sin(y);
}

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