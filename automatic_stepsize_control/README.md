# Automatic step-size control

## Adaptive solver and embedded methods

`src/embeddedtimestepper.hpp` implements `EmbeddedTimeStepper`,
`GeneralEmbeddedTimeStepper`, `EmbeddedRungeKutta`, and
`SolveODE_Adaptive`. The solver clips the last step to `tEnd`, only updates the
solution after an accepted step, retries a step at half size when Newton throws
`std::domain_error`, and reports accepted and rejected step counts.

The controller accepts when the estimated local error is at most the requested
tolerance. It updates the next step using

$$
\tau_{\mathrm{new}} =
\tau\left(0.9\frac{\mathrm{tol}}{\mathrm{errest}}\right)^{1/(p+1)},
$$

limited to between 0.2 and 5 times the current step. `EmbeddedTimeStepper`
supports a custom error norm while retaining the Euclidean norm by default.

## Bogacki-Shampine pair and tolerance check

The Bogacki-Shampine 3(2) tableau is defined in
`src/embeddedtimestepper.hpp`. A constant-step test integrates the unit
oscillator at 64 and 128 steps and checks order 3 for `b` and order 2 for
`b_hat`. Adaptive tests also verify that doubling the tolerance approximately
doubles the endpoint error for both the Bogacki-Shampine pair and the
Explicit-Euler/Crank-Nicolson pair.

The recorded endpoint errors show this trend at the tighter end of the sweep:
doubling tolerance from 0.001 to 0.002 increases the error by a factor of 1.93
for Bogacki-Shampine and 2.00 for Explicit Euler/Crank-Nicolson. The full
tolerance sweep is in `tol_err_ratio_rungekutta.txt` and
`tol_err_ratio_twomethods.txt`.

![Endpoint error against tolerance](tolerance_vs_end_error.png)

## Arenstorf orbit

`demos/arenstoforbit.cpp` integrates the Arenstorf problem to
`T = 17.0652166` with adaptive control, using RK4 as the lower-order method and
three-stage Gauss-Legendre as the higher-order method. The error is measured
from the two position components only and converted using an Earth-Moon
distance of 384,000 km.

| Method | Accepted steps | Rejected steps | Position error at T |
|---|---:|---:|---:|
| Adaptive RK4 / Gauss-Legendre, `tol = 1e-7` | 416 | 24 | 0.0292 km |
| Constant-step RK4 | 131,072 | — | 0.4693 km |

The constant-step count is the first power-of-two step count in the search
whose endpoint position error is below 1 km. The trajectory and adaptive step
size are written to `arenstoforbit.txt`.

![Arenstorf orbit](arenstorf_orbit.png)

![Arenstorf adaptive step size](arenstorf_stepsize.png)

## Oregonator

`demos/oregonator.cpp` implements the five Oregonator equations and their
analytic Jacobian. It solves on `[0, 300]` with an RMS scaled error norm

$$
\begin{aligned}
c_1' &= -k_1c_1c_2-k_3c_1c_3+k_4c_3^2,\\
c_2' &= -k_1c_1c_2-k_2c_2c_3+k_5c_5,\\
c_3' &= k_1c_1c_2-k_2c_2c_3+k_3c_1c_3-2k_4c_3^2,\\
c_4' &= k_1c_1c_2+2k_2c_2c_3+k_4c_3^2,\\
c_5' &= k_3c_1c_3-k_5c_5.
\end{aligned}
$$

The rate constants are `(k1, k2, k3, k4, k5) =
(1.34, 1.6e9, 8e3, 4e7, 1)`, and the initial state is
`(0.05, 1e-4, 1e-10, 0.1, 1e-4)`.

The error norm is

$$
\left(\frac{1}{5}\sum_{k=1}^{5}
\left(\frac{e_k}{\mathrm{atol}+\mathrm{rtol}|y_k|}\right)^2\right)^{1/2},
$$

using `atol = 1e-12`, `rtol = 1e-6`, and controller tolerance 1. The output is
sampled every 0.1 time units for plotting; step counts include every accepted
and rejected adaptive step.

| Method | Accepted steps | Rejected steps |
|---|---:|---:|
| Bogacki-Shampine 3(2) | 12,640,442 | 241 |
| Implicit Euler / two-stage Radau IIA | 63,479 | 0 |

The large difference is consistent with the stiffness of the Oregonator: the
explicit method must take very small steps for stability as well as accuracy.
Both methods' sampled concentrations are in
`oregonator_bogacki_shampine.txt` and `oregonator_implicit.txt`.
Run `./build/demo_oregonator` from the repository root to regenerate them.

![Oregonator concentrations on a logarithmic scale](oregonator_concentrations.png)
