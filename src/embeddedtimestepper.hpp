#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <utility>

#include "implicitRK.hpp"
#include "matrix.hpp"
#include "nonlinfunc.hpp"
#include "timestepper.hpp"
#include "vector.hpp"

namespace ASC_ode {

class EmbeddedTimeStepper : public TimeStepper {
public:
  using ErrorNorm =
      std::function<double(VectorView<double>, VectorView<double>)>;

  EmbeddedTimeStepper(std::shared_ptr<NonlinearFunction> rhs)
      : TimeStepper(rhs) {}
  using TimeStepper::TimeStepper;
  void setErrorNorm(ErrorNorm errorNorm) {
    m_errorNorm = std::move(errorNorm);
  }
  // advances y by tau, returns the estimated local error
  virtual double doStepWithError(double tau, VectorView<double> y) = 0;
  // order p of the method used for the error estimate
  virtual int order() const = 0;

  void doStep(double tau, VectorView<double> y) override {
    doStepWithError(tau, y);
  }

protected:
  double computeErrorNorm(VectorView<double> error,
                          VectorView<double> y) const {
    if (m_errorNorm) {
      return m_errorNorm(error, y);
    }

    double squareSum = 0.0;
    for (size_t i = 0; i < error.size(); ++i) {
      squareSum += error[i] * error[i];
    }
    return std::sqrt(squareSum);
  }

private:
  ErrorNorm m_errorNorm;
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
    Vector<> error(y_2.size());
    for (size_t i = 0; i < error.size(); ++i) {
      error[i] = y_2[i] - y_1[i];
    }
    return computeErrorNorm(error, y_2);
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

  Method1 m_method1;
  Method2 m_method2;
  unsigned m_order;
};

class EmbeddedRungeKutta : public EmbeddedTimeStepper {
public:
  EmbeddedRungeKutta(std::shared_ptr<NonlinearFunction> rhs, Matrix<> a,
                     Vector<> b, Vector<> b_hat, VectorView<> c)
      : EmbeddedTimeStepper(rhs), m_a(a), m_b(b), m_b_hat(b_hat), m_c(c),
        m_n(rhs->dimX()), m_stages(c.size()), m_k(m_stages * m_n),
        m_order(computeOrder(a, b_hat, c)) {}

  double doStepWithError(double tau, VectorView<double> y) override {

    Vector<> errorVector(m_n);
    errorVector = 0.0;
    Vector<> k(m_stages * m_n);
    for (int j = 0; j < m_stages; j++) {
      Vector<> y_j = y;
      for (int i = 0; i < j; i++) {
        y_j += tau * m_a(j, i) * k.range(i * m_n, (i + 1) * m_n);
      }
      m_rhs->evaluate(y_j, k.range(j * m_n, (j + 1) * m_n));
      errorVector += tau * (m_b[j] - m_b_hat[j]) *
                     k.range(j * m_n, (j + 1) * m_n);
    }

    for (int i = 0; i < m_stages; i++) {
      y += tau * m_b(i) * k.range(i * m_n, (i + 1) * m_n);
    }

    return computeErrorNorm(errorVector, y);
  }

  int order() const override { return m_order; }

private:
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

  static double norm(const Vector<> v) {
    double squareSum = 0;
    for (size_t i = 0; i < v.size(); i++) {
      squareSum += v[i] * v[i];
    }
    return std::sqrt(squareSum);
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

  static unsigned computeOrder(Matrix<> a, Vector<> b, Vector<> c) {
    auto rhs_temp = std::make_shared<MassSpring>(1.0, 1.0);
    ExplicitRungeKutta testMethod(rhs_temp, a, b, c);
    const int N = 1 << 7;
    const double errorRatio =
        computeError(testMethod, N) / computeError(testMethod, 2 * N);
    return static_cast<unsigned>(std::round(log2(errorRatio)));
  }

  Matrix<> m_a;
  Vector<> m_b;
  Vector<> m_b_hat;
  Vector<> m_c;
  unsigned m_n;
  unsigned m_stages;
  unsigned m_order;
  Vector<> m_k;
};

const Matrix<> a_bogackiShampine{{0., 0, 0, 0},
                                 {.5, 0, 0, 0},
                                 {0, 3. / 4, 0, 0},
                                 {2. / 9, 1. / 3, 4. / 9, 0}};
const Vector<> b_bogackiShampine{2. / 9, 1. / 3, 4. / 9, 0};
const Vector<> b_hat_bogackiShampine{7. / 24, .25, 1. / 3, .125};
const Vector<> c_bogackiShampine{0, .5, 3. / 4, 1};

const Matrix<> a_heunEuler{{0, 0}, {1, 0}};
const Vector<> b_heunEuler{.5, .5};
const Vector<> b_hat_heunEuler{1, 0};
const Vector<> c_heunEuler{0, 1};

struct AdaptiveSolveStats {
  std::size_t acceptedSteps = 0;
  std::size_t rejectedSteps = 0;
};

inline AdaptiveSolveStats SolveODE_Adaptive(
    EmbeddedTimeStepper &stepper, double tEnd, double tau, double tol,
    VectorView<double> y, double t0 = 0,
    std::function<void(double, VectorView<double>, double)> callback = nullptr) {

  constexpr double safetyFactor = 0.9;
  constexpr double minimumStepFactor = 0.2;
  constexpr double maximumStepFactor = 5.0;

  double t = t0;
  AdaptiveSolveStats stats;
  const unsigned p = stepper.order();
  while (t < tEnd) {
    tau = std::min(tau, tEnd - t);
    Vector<double> yNew = y;

    double errorEstimate;
    try {
      errorEstimate = stepper.doStepWithError(tau, yNew);
    } catch (const std::domain_error &newton_error) {
      ++stats.rejectedSteps;
      tau *= .5;
      continue;
    }

    if (errorEstimate <= tol) {
      ++stats.acceptedSteps;
      t += tau;
      y = yNew; // accept step, continue with the more accurate solution
      if (callback) {
        callback(t, y, tau);
      }
    } else {
      ++stats.rejectedSteps;
    }

    const double factor =
        errorEstimate == 0.0
            ? maximumStepFactor
            : std::clamp(std::pow(safetyFactor * tol / errorEstimate,
                                  1.0 / (p + 1)),
                         minimumStepFactor, maximumStepFactor);
    tau *= factor;
  }
  return stats;
}
} // namespace ASC_ode
