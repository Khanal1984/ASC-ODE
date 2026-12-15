#include <iostream>
#include <fstream>
#include <numbers>

#include <nonlinfunc.hpp>
#include <timestepper.hpp>
#include <implicitRK.hpp>

using namespace ASC_ode;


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


int main()
{
  double tend = 4*std::numbers::pi;
  int steps = 500;
  double tau = tend/steps;

  Vector<> y = { 1, 0 };  // initializer list
  auto rhs = std::make_shared<MassSpring>(1.0, 1.0);

    // choose one of the time-stepping methods:

   //ExplicitEuler stepper(rhs);
  //ImprovedEuler stepper(rhs);
   //ImplicitEuler stepper(rhs);
  // CrankNicolson stepper(rhs);

  // 2-stage Gauss-Legendre, tabulated Butcher tableau
  ImplicitRungeKutta stepper(rhs, Gauss2a, Gauss2b, Gauss2c);
  
  // 3-stage Gauss-Legendre, points tabulated, compute a and b
  //auto [Gauss3a,Gauss3b] = computeABfromC (Gauss3c);
  //ImplicitRungeKutta stepper(rhs, Gauss3a, Gauss3b, Gauss3c);

  //Test Explicit Runge Kutta method with RK2
  //Vector<> c = {0.0, 0.5};
  //Vector<> b = {0.0, 1.0};
  //Matrix<> a = {{0.0, 0.0},{0.5, 0.0}};

  // Test Explicit Runge Kutta with RK4
  //Vector<> c = {0.0, 0.5, 0.5,1.0};
  //Vector<> b = {1.0/6.0,1.0/3.0,1.0/3.0, 1.0/6.0};
  /*
  Matrix<> a = {{0.0, 0.0, 0.0,0.0},
                {0.5, 0.0, 0.0,0.0},
                {0.0, 0.5, 0.0,0.0},
                {0.0, 0.0, 1.0,0.0}};
*/
  //ExplicitRungeKutta stepper(rhs,a,b ,c );
  // Gauss-Legendre of arbitrary order
 /*  int stages = 5;
  Vector<> c(stages), b1(stages);
  GaussLegendre(c, b1);
  auto [a, b] = computeABfromC(c);
  ImplicitRungeKutta stepper(rhs, a, b, c); */
 

  
  // Radau IIA of arbitrary order
  /*
  int stages = 5;
  Vector<> c(stages), b1(stages);
  GaussRadau(c, b1);
  auto [a, b] = computeABfromC(c);
  ImplicitRungeKutta stepper(rhs, a, b, c); 
  */

  const auto [a_guass2, b_gauss2] = computeABfromC(Gauss2c);
  const auto [a_guass3, b_gauss3] = computeABfromC(Gauss3c);
  

  std::cout << a_guass2 << '\n' << b_gauss2 << std::endl << std::endl;
  std::cout << a_guass3 << '\n' << b_gauss3 << std::endl << std::endl;

  //Vector<> c_radau2(2), b_radau2(2);
  //GaussRadau(c_radau2, b_radau2);
  //Vector<> c_radau3(3), b_radau3(3);
  //GaussRadau(c_radau3, b_radau3);
  //const auto [a_radau2, b_radau_2] = computeABfromC(c_radau2);
  //const auto [a_radau3, b_radau_3] = computeABfromC(c_radau3);
  //std::cout << a_radau2 << '\n' << b_radau_2 << std::endl << std::endl;
  //std::cout << a_radau3 << '\n' << b_radau_3 << std::endl << std::endl;

  
  

  //computeABfromC();

  std::ofstream outfile ("output_test_ode.txt");
  std::cout << 0.0 << "  " << y(0) << " " << y(1) << std::endl;
  outfile << 0.0 << "  " << y(0) << " " << y(1) << std::endl;

  for (int i = 0; i < steps; i++)
  {
     stepper.doStep(tau, y);

     std::cout << (i+1) * tau << "  " << y(0) << " " << y(1) << std::endl;
     outfile << (i+1) * tau << "  " << y(0) << " " << y(1) << std::endl;
  }
}
