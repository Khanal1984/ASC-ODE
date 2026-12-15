#ifndef TIMERSTEPPER_HPP
#define TIMERSTEPPER_HPP

#include <algorithm>
#include <functional>

#include "Newton.hpp"
#include "nonlinfunc.hpp"
#include <memory>
#include <stdexcept>
#include <tuple>
#include <type_traits>

namespace ASC_ode
{

  // base class of all time-stepping methods for y' = rhs(y)
  class TimeStepper
  {
  protected:
    std::shared_ptr<NonlinearFunction> m_rhs;
  public:
    TimeStepper(std::shared_ptr<NonlinearFunction> rhs) : m_rhs(rhs) {}
    virtual ~TimeStepper() = default;
    // advances y by one time-step tau
    virtual void doStep(double tau, VectorView<double> y) = 0;
  };

  // y_{n+1} = y_n + tau f(y_n)
  class ExplicitEuler : public TimeStepper
  {
    Vector<> m_vecf;   // allocated once, not in every step
  public:
    ExplicitEuler(std::shared_ptr<NonlinearFunction> rhs) 
    : TimeStepper(rhs), m_vecf(rhs->dimF()) {}
    void doStep(double tau, VectorView<double> y) override
    {
      this->m_rhs->evaluate(y, m_vecf);
      y += tau * m_vecf;
    }
  };

  // Exercise 17.2: improved Euler (explicit midpoint rule)
  //   ytilde  = y_n + tau/2 f(y_n)     (half step with explicit Euler)
  //   y_{n+1} = y_n + tau f(ytilde)    (full step with the slope at the midpoint)
  class ImprovedEuler : public TimeStepper
  {
    Vector<> m_vecf;     // holds f(...), allocated once
    Vector<> m_ytilde;   // the midpoint value, allocated once
  public:
    ImprovedEuler(std::shared_ptr<NonlinearFunction> rhs)
      : TimeStepper(rhs), m_vecf(rhs->dimF()), m_ytilde(rhs->dimX()) {}

    void doStep(double tau, VectorView<double> y) override
    {
      this->m_rhs->evaluate(y, m_vecf);         // m_vecf = f(y_n)
      m_ytilde = y + (tau/2) * m_vecf;          // half step
      this->m_rhs->evaluate(m_ytilde, m_vecf);  // m_vecf = f(ytilde)
      y += tau * m_vecf;                        // full step
    }
  };


  // solves y - y_n - tau f(y) = 0 with Newton's method. The equation is built once
  // by the function algebra, y_n and tau are updated in every step.
  class ImplicitEuler : public TimeStepper
  {
    std::shared_ptr<NonlinearFunction> m_equ;
    std::shared_ptr<Parameter> m_tau;
    std::shared_ptr<ConstantFunction> m_yold;
  public:
    ImplicitEuler(std::shared_ptr<NonlinearFunction> rhs) 
    : TimeStepper(rhs), m_tau(std::make_shared<Parameter>(0.0)) 
    {
      m_yold = std::make_shared<ConstantFunction>(rhs->dimX());
      auto ynew = std::make_shared<IdentityFunction>(rhs->dimX());
      m_equ = ynew - m_yold - m_tau * m_rhs;
    }

    void doStep(double tau, VectorView<double> y) override
    {
      m_yold->set(y);
      m_tau->set(tau);
      NewtonSolver(m_equ, y);
    }
  };


  // Exercise 17.4: Crank-Nicolson (trapezoidal rule)
  // y_{n+1} = y_n + tau/2 ( f(y_n) + f(y_{n+1}) )
  // Newton solves   y - y_n - tau/2 ( f(y_n) + f(y) ) = 0   for y = y_{n+1}.
  // y_n and f(y_n) are stored in two ConstantFunction "boxes",
  // and m_tau holds tau/2.
  class CrankNicolson : public TimeStepper
  {
    std::shared_ptr<NonlinearFunction> m_equ;
    std::shared_ptr<Parameter> m_tau;            // holds tau/2
    std::shared_ptr<ConstantFunction> m_yold;    // holds y_n
    std::shared_ptr<ConstantFunction> m_fold;    // holds f(y_n)

    Vector<> m_vecf;
  public:
    CrankNicolson(std::shared_ptr<NonlinearFunction> rhs) 
    : TimeStepper(rhs), m_tau(std::make_shared<Parameter>(0.0)),
      m_vecf(rhs->dimF()) 
    {
      m_yold = std::make_shared<ConstantFunction>(rhs->dimX());
      m_fold = std::make_shared<ConstantFunction>(rhs->dimF());
      auto ynew = std::make_shared<IdentityFunction>(rhs->dimX());
      m_equ = ynew - m_yold - m_tau * (m_fold + m_rhs);
    }

    void doStep(double tau, VectorView<double> y) override
    {
      m_rhs->evaluate(y, m_vecf);   // f(y_n)
      m_yold->set(y);               // box: y_n
      m_fold->set(m_vecf);          // box: f(y_n)
      m_tau->set(tau/2);            // box: tau/2
      NewtonSolver(m_equ, y);       // y_n is the initial guess, overwritten by y_{n+1}
    }
  };

  
  class EmbeddedTimeStepper : public TimeStepper
  {
  public:
    EmbeddedTimeStepper(std::shared_ptr<NonlinearFunction> rhs): TimeStepper(rhs) {}
    using TimeStepper::TimeStepper;
    // advances y by tau, returns the estimated local error
    virtual double doStepWithError (double tau, VectorView<double> y) = 0;
    // order p of the method used for the error estimate
    virtual int order() const = 0;

    void doStep(double tau, VectorView<double> y) override {
      doStepWithError(tau, y);
    }
  };
  
  template<class T>
  concept TimeStepperSubclass = std::is_base_of<TimeStepper, T>::value;

  template<TimeStepperSubclass Method1, TimeStepperSubclass Method2>
  class GeneralEmbeddedTimeStepper: public EmbeddedTimeStepper
  {
    public:
    // method1 must have order p and method 2 must be more accurate
    template<typename Method1Args, typename Method2Args>
    GeneralEmbeddedTimeStepper(
    std::shared_ptr<NonlinearFunction> rhs,
    Method1Args method1Args = {},
    Method2Args method2Args = {}): EmbeddedTimeStepper(rhs),
      m_method1(createMethod<Method1, Method1Args>(
rhs, method1Args)),
      m_method2(createMethod<Method2>(rhs, method2Args)) {
      m_order = computeOrder<Method1>(method1Args);
        const unsigned order2 = computeOrder<Method2>(method2Args);
      if (order2 <= m_order) {
        throw std::invalid_argument("method 2 must have higher order than method 1");
      }
    }

  double doStepWithError (double tau, VectorView<double> y_2) override {
    Vector<> y_1 = y_2;
    m_method1.doStep(tau, y_1);
    m_method2.doStep(tau, y_2);
    return differenceNorm(y_1, y_2);
  }

  int order() const override {
    return m_order;
  }

private:

  template<typename Method, typename MethodArgs>
  static Method createMethod(std::shared_ptr<NonlinearFunction> rhs, MethodArgs otherArgs) {
    auto all_args = std::tuple_cat(
        std::forward_as_tuple(std::forward<std::shared_ptr<NonlinearFunction>>(rhs)),
        std::forward<MethodArgs>(otherArgs)
    );

    return std::make_from_tuple<Method>(all_args);
  }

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

  template<typename Method, typename MethodArgs>
  static unsigned computeOrder(const MethodArgs& args) {
    auto rhs_temp = std::make_shared<MassSpring>(1.0, 1.0);
    Method testMethod = createMethod<Method>(rhs_temp, args);
    const int N = 1 << 7;
    const double errorRatio =
        computeError(testMethod, N) / computeError(testMethod, 2*N);
    return static_cast<unsigned>(std::round(log2(errorRatio)));
  }

  static double computeError(TimeStepper &stepper, int N) {
    double tau = 2 * std::numbers::pi / N;
    Vector<> y = {1, 0};
    for (int i = 0; i < N; i++)
      stepper.doStep(tau, y);

    const Vector<> exactSolution{1, 0};

    const double diffY1 = y(0) - exactSolution(0);
    const double diffY2 = y(1) - exactSolution(1);

    return std::sqrt(diffY1 * diffY1 + diffY2 * diffY2);
  }
  
  static double differenceNorm(VectorView<double> v1, VectorView<double> v2) {
    double squareSum = 0;
    for (size_t i = 0; i < v1.size(); i++) {
      double currentDifference = v1[i] - v2[i];
      squareSum += currentDifference * currentDifference;
    }
    return std::sqrt(squareSum);
  }

    Method1 m_method1;
    Method2 m_method2;
    unsigned m_order;
  };

inline void SolveODE_Adaptive (EmbeddedTimeStepper & stepper,
    double tEnd, double tau, double tol,
    VectorView<double> y, double t0 = 0,
    std::function<void(double,VectorView<double>)> callback = nullptr){

    double errorEstimate = 0;
    double t = t0;
    while (t < tEnd){
      tau = std::min(tau, tEnd-t);
      Vector<double> yNew = y;

      try {
        errorEstimate = stepper.doStepWithError(tau, yNew);
      } catch(const std::domain_error& newton_error)
      {
        tau *= .5;
        continue;
      }

      if (errorEstimate < tau * tol)
      {
        t = t + tau;
        y = yNew;  // accept step, continue with the more accurate solution
        tau *= 1.5;  // increase step size
      }
      else
      {
        tau *= .5;  // decrease step size
      }
    }
    if (callback)
    {
      callback(errorEstimate, y);
    }
  }

} // namespace


#endif
