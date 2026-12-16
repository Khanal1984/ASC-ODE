#include "embeddedtimestepper.hpp"
#include "implicitRK.hpp"
#include "mass_spring.hpp"
#include <cstddef>
#include <fstream>
#include <timestepper.hpp>

using namespace ASC_ode;

void evaluateErrorToTol(EmbeddedTimeStepper &stepper, std::string filename) {
  std::ofstream out{filename};

  double tau = .001;
  double T = 2 * std::numbers::pi;
  size_t N = T / tau;

  std::vector<double> errors;
  Vector<> exactSolution{1, 0};
  double tol = 1e-3;
  std::vector<double> tols;
  for (size_t i = 0; i < 20; i++) {
    Vector<> currentY{1, 0};
    SolveODE_Adaptive(stepper, T, tau, tol, currentY);
    double errx = currentY(0) - exactSolution(0);
    double erry = currentY(1) - exactSolution(1);
    double currentError = sqrt(errx * errx + erry * erry);
    errors.push_back(currentError);
    tols.push_back(tol);
    out << tol << " " << currentError << std::endl;
    tol += 1e-3;
  }
}

int main() {
  auto rhs = std::make_shared<MassSpring>(1.0, 1.0);

  Vector<> c_legendre(2), b1_legendre(2);

  GeneralEmbeddedTimeStepper<ExplicitEuler, CrankNicolson> ets1(
      rhs, std::tuple{}, std::tuple{});

  evaluateErrorToTol(ets1, "automatic_stepsize_control/tol_err_ratio_twomethods.txt");

  EmbeddedRungeKutta ets2{rhs, a_bogackiShampine, b_bogackiShampine,
                          b_hat_bogackiShampine, c_bogackiShampine};
  evaluateErrorToTol(ets2, "automatic_stepsize_control/tol_err_ratio_rungekutta.txt");
}