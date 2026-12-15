#pragma once

#include "timestepper.hpp"

namespace ASC_ode {

class EmbeddedTimeStepper : public TimeStepper {
public:
  EmbeddedTimeStepper(std::shared_ptr<NonlinearFunction> rhs)
      : TimeStepper(rhs) {}
  using TimeStepper::TimeStepper;
  // advances y by tau, returns the estimated local error
  virtual double doStepWithError(double tau, VectorView<double> y) = 0;
  // order p of the method used for the error estimate
  virtual int order() const = 0;

  void doStep(double tau, VectorView<double> y) override {
    doStepWithError(tau, y);
  }
};

template <class T>
concept TimeStepperSubclass = std::is_base_of<TimeStepper, T>::value;

template <TimeStepperSubclass Method1, TimeStepperSubclass Method2>
class GeneralEmbeddedTimeStepper : public EmbeddedTimeStepper {
public:
  // method1 must have order p and method 2 must be more accurate
  template <typename Method1Args, typename Method2Args>
  GeneralEmbeddedTimeStepper(std::shared_ptr<NonlinearFunction> rhs,
                             Method1Args method1Args = {},
                             Method2Args method2Args = {})
      : EmbeddedTimeStepper(rhs),
        m_method1(createMethod<Method1, Method1Args>(rhs, method1Args)),
        m_method2(createMethod<Method2>(rhs, method2Args)) {
    m_order = computeOrder<Method1>(method1Args);
    const unsigned order2 = computeOrder<Method2>(method2Args);
    if (order2 <= m_order) {
      throw std::invalid_argument(
          "method 2 must have higher order than method 1");
    }
  }

  double doStepWithError(double tau, VectorView<double> y_2) override {
    Vector<> y_1 = y_2;
    m_method1.doStep(tau, y_1);
    m_method2.doStep(tau, y_2);
    return differenceNorm(y_1, y_2);
  }

  int order() const override { return m_order; }

private:
  template <typename Method, typename MethodArgs>
  static Method createMethod(std::shared_ptr<NonlinearFunction> rhs,
                             MethodArgs otherArgs) {
    auto all_args = std::tuple_cat(
        std::forward_as_tuple(
            std::forward<std::shared_ptr<NonlinearFunction>>(rhs)),
        std::forward<MethodArgs>(otherArgs));

    return std::make_from_tuple<Method>(all_args);
  }

  class MassSpring : public NonlinearFunction {
  private:
    double mass;
    double stiffness;

  public:
    MassSpring(double m, double k) : mass(m), stiffness(k) {}

    size_t dimX() const override { return 2; }
    size_t dimF() const override { return 2; }

    void evaluate(VectorView<double> x, VectorView<double> f) const override {
      f(0) = x(1);
      f(1) = -stiffness / mass * x(0);
    }

    void evaluateDeriv(VectorView<double> x,
                       MatrixView<double> df) const override {
      df = 0.0;
      df(0, 1) = 1;
      df(1, 0) = -stiffness / mass;
    }
  };

  template <typename Method, typename MethodArgs>
  static unsigned computeOrder(const MethodArgs &args) {
    auto rhs_temp = std::make_shared<MassSpring>(1.0, 1.0);
    Method testMethod = createMethod<Method>(rhs_temp, args);
    const int N = 1 << 7;
    const double errorRatio =
        computeError(testMethod, N) / computeError(testMethod, 2 * N);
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

inline void SolveODE_Adaptive(
    EmbeddedTimeStepper &stepper, double tEnd, double tau, double tol,
    VectorView<double> y, double t0 = 0,
    std::function<void(double, VectorView<double>)> callback = nullptr) {

  double errorEstimate = 0;
  double t = t0;
  while (t < tEnd) {
    tau = std::min(tau, tEnd - t);
    Vector<double> yNew = y;

    try {
      errorEstimate = stepper.doStepWithError(tau, yNew);
    } catch (const std::domain_error &newton_error) {
      tau *= .5;
      continue;
    }

    if (errorEstimate < tau * tol) {
      t = t + tau;
      y = yNew;   // accept step, continue with the more accurate solution
      tau *= 1.5; // increase step size
    } else {
      tau *= .5; // decrease step size
    }
  }
  if (callback) {
    callback(errorEstimate, y);
  }
}
} // namespace ASC_ode