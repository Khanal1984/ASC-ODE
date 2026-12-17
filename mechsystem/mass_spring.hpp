#ifndef MASS_SPRING_HPP
#define MASS_SPRING_HPP

#include <nonlinfunc.hpp>
#include <timestepper.hpp>

using namespace ASC_ode;

#include <vector.hpp>
using namespace nanoblas;


template <int D>
class Mass
{
public:
  double mass;
  Vec<D> pos;
  Vec<D> vel = 0.0;
  Vec<D> acc = 0.0;
};


template <int D>
class Fix
{
public:
  Vec<D> pos;
};


// refers to a fix or a mass, by its type and index
class Connector
{
public:
  enum CONTYPE { FIX=1, MASS=2 };
  CONTYPE type;
  size_t nr;
};

inline std::ostream & operator<< (std::ostream & ost, const Connector & con)
{
  ost << "type = " << int(con.type) << ", nr = " << con.nr;
  return ost;
}

class Spring
{
public:
  double length;  
  double stiffness;
  std::array<Connector,2> connectors;
};


class DistanceConstraint { public: double length; std::array<Connector,2> connectors; 
      DistanceConstraint(double length, std::array<Connector, 2> connectors)
      : length(length), connectors(connectors) {}};

template <int D>
class MassSpringSystem
{
  std::vector<Fix<D>> m_fixes;
  std::vector<Mass<D>> m_masses;
  std::vector<Spring> m_springs;
  std::vector<DistanceConstraint> m_constraints;
  Vec<D> m_gravity=0.0;
public:
  void setGravity (Vec<D> gravity) { m_gravity = gravity; }
  Vec<D> getGravity() const { return m_gravity; }

  Connector addFix (Fix<D> p)
  {
    m_fixes.push_back(p);
    return { Connector::FIX, m_fixes.size()-1 };
  }

  Connector addMass (Mass<D> m)
  {
    m_masses.push_back (m);
    return { Connector::MASS, m_masses.size()-1 };
  }
  
  size_t addSpring (Spring s) 
  {
    m_springs.push_back (s); 
    return m_springs.size()-1;
  }

  size_t addConstraint(DistanceConstraint c)
  {
    m_constraints.push_back(c);
    return m_constraints.size()-1;
  }

  auto & fixes() { return m_fixes; } 
  auto & masses() { return m_masses; } 
  auto & springs() { return m_springs; }
  auto & constraints() { return m_constraints; }

  void getState (VectorView<> values, VectorView<> dvalues, VectorView<> ddvalues)
  {
    values = 0.0;
    dvalues = 0.0;
    ddvalues = 0.0;
    auto valmat = values.asMatrix(m_masses.size(), D);
    auto dvalmat = dvalues.asMatrix(m_masses.size(), D);
    auto ddvalmat = ddvalues.asMatrix(m_masses.size(), D);

    for (size_t i = 0; i < m_masses.size(); i++)
      {
        valmat.row(i) = m_masses[i].pos;
        dvalmat.row(i) = m_masses[i].vel;
        ddvalmat.row(i) = m_masses[i].acc;
      }
  }

  void setState (VectorView<> values, VectorView<> dvalues, VectorView<> ddvalues)
  {
    auto valmat = values.asMatrix(m_masses.size(), D);
    auto dvalmat = dvalues.asMatrix(m_masses.size(), D);
    auto ddvalmat = ddvalues.asMatrix(m_masses.size(), D);

    for (size_t i = 0; i < m_masses.size(); i++)
      {
        m_masses[i].pos = valmat.row(i);
        m_masses[i].vel = dvalmat.row(i);
        m_masses[i].acc = ddvalmat.row(i);
      }
  }
};

template <int D>
std::ostream & operator<< (std::ostream & ost, MassSpringSystem<D> & mss)
{
  ost << "fixes:" << std::endl;
  for (auto f : mss.fixes())
    ost << f.pos << std::endl;

  ost << "masses: " << std::endl;
  for (auto m : mss.masses())
    ost << "m = " << m.mass << ", pos = " << m.pos << std::endl;

  ost << "springs: " << std::endl;
  for (auto sp : mss.springs())
    ost << "length = " << sp.length << ", stiffness = " << sp.stiffness
        << ", C1 = " << sp.connectors[0] << ", C2 = " << sp.connectors[1] << std::endl;
  return ost;
}


// right-hand side for the Newmark solvers: the accelerations M^{-1} F(x) of all masses
template <int D>
class MSS_Function : public NonlinearFunction
{
  MassSpringSystem<D> & mss;
public:
  MSS_Function (MassSpringSystem<D> & _mss)
    : mss(_mss) { }

  virtual size_t dimX() const override { return D*mss.masses().size() + mss.constraints().size(); }
  virtual size_t dimF() const override{ return D*mss.masses().size() + mss.constraints().size(); }

  virtual void evaluate (VectorView<double> x, VectorView<double> f) const override
  {
    f = 0.0;

    size_t n = D*mss.masses().size();
    size_t nc = mss.constraints().size();

    Vector<> xpos(n), forces(n);

    for (size_t i = 0; i < n; i++)
      xpos(i) = x(i);

    auto xmat = xpos.asMatrix(mss.masses().size(), D);
    auto fmat = forces.asMatrix(mss.masses().size(), D);

    for (size_t i = 0; i < mss.masses().size(); i++)
      fmat.row(i) = mss.masses()[i].mass*mss.getGravity();

    for (auto spring : mss.springs())
      {
        auto [c1,c2] = spring.connectors;
        Vec<D> p1, p2;
        if (c1.type == Connector::FIX)
          p1 = mss.fixes()[c1.nr].pos;
        else
          p1 = xmat.row(c1.nr);
        if (c2.type == Connector::FIX)
          p2 = mss.fixes()[c2.nr].pos;
        else
          p2 = xmat.row(c2.nr);

        double force = spring.stiffness * (norm(p1-p2)-spring.length);
        Vec<D> dir12 = 1.0/norm(p1-p2) * (p2-p1);
        if (c1.type == Connector::MASS)
          fmat.row(c1.nr) += force*dir12;
        if (c2.type == Connector::MASS)
          fmat.row(c2.nr) -= force*dir12;
      }
    
    for (size_t j = 0; j < nc; j++)
    {
      auto constraint = mss.constraints()[j];
      auto [c1,c2] = constraint.connectors;
      Vec<D> p1, p2;

      if (c1.type == Connector::FIX)
        p1 = mss.fixes()[c1.nr].pos;
      else
        p1 = xmat.row(c1.nr);

      if (c2.type == Connector::FIX)
        p2 = mss.fixes()[c2.nr].pos;
      else
        p2 = xmat.row(c2.nr);

      Vec<D> d = p2-p1;
      double lambda = x(n+j);

      // Constraint forces: lambda * gradient(c)
      if (c1.type == Connector::MASS)
        fmat.row(c1.nr) -= 2.0*lambda*d;

      if (c2.type == Connector::MASS)
        fmat.row(c2.nr) += 2.0*lambda*d;

      // Constraint residual
      f(n+j) = norm(d)*norm(d) - constraint.length*constraint.length;
    }


    for (size_t i = 0; i < mss.masses().size(); i++)
      fmat.row(i) *= 1.0/mss.masses()[i].mass;

    for (size_t i = 0; i < n; i++)
      f(i) = forces(i);
  }
  
  virtual void evaluateDeriv (VectorView<double> x, MatrixView<double> df) const override
  {
    evaluateDerivExact(x, df);
  }

  void evaluateDerivNumerically (VectorView<double> x, MatrixView<double> df) const
  {
    double eps = 1e-8;
    Vector<> xl(dimX()), xr(dimX()), fl(dimF()), fr(dimF());
    for (size_t i = 0; i < dimX(); i++)
      {
        xl = x;
        xl(i) -= eps;
        xr = x;
        xr(i) += eps;
        evaluate (xl, fl);
        evaluate (xr, fr);
        df.col(i) = 1/(2*eps) * (fr-fl);
      }
  }

  void evaluateDerivExact(VectorView<double> x, MatrixView<double> df) const
  {
    df = 0.0;
    size_t n = D*mss.masses().size();
    Vector<> xpos(n);

    for (size_t i = 0; i < n; i++)
      xpos(i) = x(i);
    //Store mass as a matrix
    auto xmat = xpos.asMatrix(mss.masses().size(), D);

    for (auto spring : mss.springs())
    {
      auto [c1, c2] = spring.connectors;

      Vec<D> p1, p2;
      //Check if mass endpoint one is fixed or moveable
      if (c1.type == Connector::FIX)
        p1 = mss.fixes()[c1.nr].pos;
      else
        p1 = xmat.row(c1.nr);

      //Check if mass endpoint two is fixed or moveable
      if (c2.type == Connector::FIX)
        p2 = mss.fixes()[c2.nr].pos;
      else
        p2 = xmat.row(c2.nr);

      //Calculate length between endpoints
      Vec<D> d = p2-p1;
      double r = norm(d);

      //Get spring parameters
      double k = spring.stiffness;
      double L = spring.length;

      // Add the four Jacobian blocks
      for (size_t a = 0; a < D; a++)
        for (size_t b = 0; b < D; b++)
        { //First writes the identity matrix and then inserts the entries 
          double A = k *
            ((a == b ? 1.0-L/r : 0.0)
            + L*d(a)*d(b)/(r*r*r));

          if (c1.type == Connector::MASS)
          {
            //Row index
            size_t row = D*c1.nr+a;
            double m = mss.masses()[c1.nr].mass;

            //Insert Jacobi block 1
            df(row, D*c1.nr+b) -= A/m;

            //Insert Jacobi block 2
            if (c2.type == Connector::MASS)
              df(row, D*c2.nr+b) += A/m;
          }
          
          if (c2.type == Connector::MASS)
          {
            size_t row = D*c2.nr+a;
            double m = mss.masses()[c2.nr].mass;

            //Insert Jacobi block 3
            if (c1.type == Connector::MASS)
              df(row, D*c1.nr+b) += A/m;

            //Insert Jacobi block 4
            df(row, D*c2.nr+b) -= A/m;
          }
        }
    }
    // Distance constraint calculation
    for (size_t j = 0; j < mss.constraints().size(); j++)
    {
      auto [c1, c2] = mss.constraints()[j].connectors;
      Vec<D> p1, p2;

      if (c1.type == Connector::FIX)
        p1 = mss.fixes()[c1.nr].pos;
      else
        p1 = xmat.row(c1.nr);

      //Check if mass endpoint two is fixed or moveable
      if (c2.type == Connector::FIX)
        p2 = mss.fixes()[c2.nr].pos;
      else
        p2 = xmat.row(c2.nr);

      Vec<D> d = p2 - p1;

      size_t li = D*mss.masses().size() + j;
      double lambda = x(li);

      for (size_t a = 0; a < D; a++)
      {
        // First mass force derivatives
        if (c1.type == Connector::MASS)
        {
          size_t r = D*c1.nr + a;
          double m = mss.masses()[c1.nr].mass;

          df(r, D*c1.nr+a) += 2*lambda/m;
          df(r, li) -= 2*d(a)/m;

          if (c2.type == Connector::MASS)
              df(r, D*c2.nr+a) -= 2*lambda/m;
        }

        // Second mass force derivatives
        if (c2.type == Connector::MASS)
        {
          size_t r = D*c2.nr + a;
          double m = mss.masses()[c2.nr].mass;

          df(r, D*c2.nr+a) += 2*lambda/m;
          df(r, li)+= 2*d(a)/m;

          if (c1.type == Connector::MASS)
            df(r, D*c1.nr+a) -= 2*lambda/m;
        }

        // Constraint residual derivatives
        if (c1.type == Connector::MASS)
          df(li, D*c1.nr+a) -= 2*d(a);

        if (c2.type == Connector::MASS)
          df(li, D*c2.nr+a) += 2*d(a);
      }
    }
  }



  
};

#endif
