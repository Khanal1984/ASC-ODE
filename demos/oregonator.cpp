#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <tuple>

#include "embeddedtimestepper.hpp"
#include "implicitRK.hpp"
#include "nonlinfunc.hpp"
#include "timestepper.hpp"
#include "vector.hpp"

using namespace ASC_ode;

class Oregonator : public NonlinearFunction
{
public:
    size_t dimX() const override { return 5; }
    size_t dimF() const override { return 5; }

    void evaluate (VectorView<double> x, VectorView<double> f) const override {
        f(0) = -k1 * x(0) * x(1) - k3 * x(0) * x(2) + k4 * x(2)*x(2);
        f(1) = -k1 * x(0) * x(1) - k2 * x(1) * x(2) + k5 * x(4);
        f(2) = k1 * x(0) * x(1) - k2 * x(1) * x(2)
             + k3 * x(0) * x(2) - 2 * k4 * x(2) * x(2);
        f(3) = k1 * x(0) * x(1) + 2 * k2 * x(1) * x(2)
             + k4 * x(2) * x(2);
        f(4) = k3 * x(0) * x(2) - k5 * x(4);
    }

    void evaluateDeriv(VectorView<double> x,
                       MatrixView<double> df) const override {
        const double c1 = x(0);
        const double c2 = x(1);
        const double c3 = x(2);

        df = 0.0;
        df(0, 0) = -k1 * c2 - k3 * c3;
        df(0, 1) = -k1 * c1;
        df(0, 2) = -k3 * c1 + 2 * k4 * c3;

        df(1, 0) = -k1 * c2;
        df(1, 1) = -k1 * c1 - k2 * c3;
        df(1, 2) = -k2 * c2;
        df(1, 4) = k5;

        df(2, 0) = k1 * c2 + k3 * c3;
        df(2, 1) = k1 * c1 - k2 * c3;
        df(2, 2) = -k2 * c2 + k3 * c1 - 4 * k4 * c3;

        df(3, 0) = k1 * c2;
        df(3, 1) = k1 * c1 + 2 * k2 * c3;
        df(3, 2) = 2 * k2 * c2 + 2 * k4 * c3;

        df(4, 0) = k3 * c3;
        df(4, 2) = k3 * c1;
        df(4, 4) = -k5;
    }

private:
    static constexpr double k1 = 1.34;
    static constexpr double k2 = 1.6e9;
    static constexpr double k3 = 8e3;
    static constexpr double k4 = 4e7;
    static constexpr double k5 = 1;
};

ASC_ode::EmbeddedTimeStepper::ErrorNorm scaledRmsError(double atol,
                                                       double rtol) {
    return [atol, rtol](VectorView<double> error, VectorView<double> y) {
        double squareSum = 0.0;
        for (size_t i = 0; i < error.size(); ++i) {
            const double scale = atol + rtol * std::abs(y[i]);
            const double scaledError = error[i] / scale;
            squareSum += scaledError * scaledError;
        }
        return std::sqrt(squareSum / error.size());
    };
}

AdaptiveSolveStats solveAndWrite(
    EmbeddedTimeStepper &stepper, const std::string &filename,
    VectorView<double> initial, double initialTau, double tEnd,
    EmbeddedTimeStepper::ErrorNorm errorNorm) {
    constexpr double outputInterval = 0.1;
    stepper.setErrorNorm(std::move(errorNorm));

    std::ofstream output(filename);
    if (!output) {
        throw std::runtime_error("could not open output file: " + filename);
    }
    output << std::setprecision(16);

    Vector<> y = initial;
    auto writeSample = [&output](double t, VectorView<double> state,
                                 double tau) {
        output << t;
        for (size_t i = 0; i < state.size(); ++i) {
            output << ' ' << state[i];
        }
        output << ' ' << tau << '\n';
    };
    writeSample(0.0, y, initialTau);

    double nextOutputTime = outputInterval;
    const auto callback = [&](double t, VectorView<double> state, double tau) {
        if (t >= nextOutputTime || t >= tEnd) {
            writeSample(t, state, tau);
            while (nextOutputTime <= t) {
                nextOutputTime += outputInterval;
            }
        }
    };

    return SolveODE_Adaptive(stepper, tEnd, initialTau, 1.0, y, 0.0,
                              callback);
}

int main() {
    constexpr double absoluteTolerance = 1e-12;
    constexpr double relativeTolerance = 1e-6;
    constexpr double endTime = 300.0;
    const Vector<> initial{0.05, 1e-4, 1e-10, 0.1, 1e-4};
    auto rhs = std::make_shared<Oregonator>();
    auto errorNorm = scaledRmsError(absoluteTolerance, relativeTolerance);

    EmbeddedRungeKutta bogackiShampine(
        rhs, a_bogackiShampine, b_bogackiShampine, b_hat_bogackiShampine,
        c_bogackiShampine);
    const AdaptiveSolveStats explicitStats =
        solveAndWrite(bogackiShampine,
                      "automatic_stepsize_control/oregonator_bogacki_shampine.txt",
                      initial, 1e-6, endTime, errorNorm);

    Vector<> radauNodes(2), radauWeights(2);
    GaussRadau(radauNodes, radauWeights);
    auto [radauA, radauB] = computeABfromC(radauNodes);
    const std::tuple radauArgs{radauA, radauB, radauNodes};
    GeneralEmbeddedTimeStepper<ImplicitEuler, ImplicitRungeKutta> radauPair(
        rhs, std::tuple{}, radauArgs);
    const AdaptiveSolveStats implicitStats =
        solveAndWrite(radauPair,
                      "automatic_stepsize_control/oregonator_implicit.txt",
                      initial, 1e-3, endTime, errorNorm);

    std::cout << "Bogacki-Shampine steps: " << explicitStats.acceptedSteps
              << " accepted, " << explicitStats.rejectedSteps << " rejected\n"
              << "Implicit Euler/Radau IIA steps: "
              << implicitStats.acceptedSteps << " accepted, "
              << implicitStats.rejectedSteps << " rejected\n";
}