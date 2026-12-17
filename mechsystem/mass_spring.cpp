#include "mass_spring.hpp"
#include "Newmark.hpp"

int main()
{
  MassSpringSystem<2> mss;
  mss.setGravity( {0,-9.81} );
  auto fA = mss.addFix( { { 0.0, 0.0 } } );
  auto mA = mss.addMass( { 1, { 1.0, 0.0 } } );
  mss.addSpring ( { 1, 10, { fA, mA } }  );

  auto mB = mss.addMass( { 1, { 2.0, 0.0 } } );
  mss.addSpring ( { 1, 20, { mA, mB } } );
  auto cA = mss.addConstraint({1.0, {fA, mA}});
  std::cout << "mss: " << std::endl << mss << std::endl;


  double tend = 10;
  int steps = 1000;

  size_t n = 2*mss.masses().size();
  size_t dim = n + mss.constraints().size();
  /*
  Vector<> x(n);
  Vector<> dx(n);
  Vector<> ddx(n);
  */
  
  Vector<> x(dim);
  Vector<> dx(dim);
  Vector<> ddx(dim);

  auto mss_func = std::make_shared<MSS_Function<2>> (mss);
  //auto mass = std::make_shared<IdentityFunction> (x.size());
  
  auto mass = std::make_shared<Projector> (dim, 0, 2*mss.masses().size());

  mss.getState (x, dx, ddx);
  
  Matrix<> df_num(dim, dim);
  Matrix<> df_exact(dim, dim);

  mss_func->evaluateDerivNumerically(x, df_num);
  mss_func->evaluateDerivExact(x, df_exact);

  double max_error = 0.0;

  for (size_t i = 0; i < dim; i++)
    for (size_t j = 0; j < dim; j++)
      max_error = std::max(max_error,
          std::abs(df_num(i,j) - df_exact(i,j)));

  std::cout << "Maximum Jacobian error: "<< max_error << std::endl;





  double max_constraint_residual = 0.0;
  SolveODE_Newmark(tend, steps, x, dx,  mss_func, mass,
                   [&](double t, VectorView<double> x) {
                    double residual = std::abs(x(0)*x(0) + x(1)*x(1) - 1.0);
                    if (residual > max_constraint_residual)
                      max_constraint_residual = residual;
                    std::cout << "t = " << t << ", x = " << Vec<4>(x) << std::endl;
                   }, 1e-8);
  if (max_constraint_residual > 1e-8)
    throw std::runtime_error("Distance constraint residual exceeded tolerance");
  std::cout << "Maximum constraint residual: " << max_constraint_residual << std::endl;

}
