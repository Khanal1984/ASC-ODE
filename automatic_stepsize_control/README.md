# Automatic step-size control

## Adaptive solver and embedded methods

In `src/embeddedtimestepper.hpp`, an interface `EmbeddedTimeStepper` was defined.
It has two implementations: 
1. `GeneralEmbeddedTimeStepper`, which allows to use two different time stepping methods, one for error estimate and one for a good result
2. `EmbeddedRungeKutta`, which allows to simulate 2 Runge-Kutta methods with different $b$ vectors, where actually only one result is computed per time step and the second $b$ vector is only used for error estimation.

Also in `src/embeddedtimestepper.hpp`, the method `SolveODE_Adaptive` was implemented. It uses the proposed ingredients from *20.1.1* with a safety factor of $0.9$, a minimum factor of $0.2$ and a maxmimum factor of $5.0$. For calculating the error, the eucledian norm is the default for turning the difference vector into a scalar. However, custom norms can be passed. In case of a non-converging Newton's method, `y` is restored and the timestep is halfed. Accepted and rejected steps are counted and returned.

## Bogacki-Shampine pair and tolerance check

The Bogacki-Shampine tableau is defined in
`src/embeddedtimestepper.hpp` (`a_bogackiShampine`, `b_bogackiShampine`, `b_hat_bogackiShampine` and `c_bogackiShampine`). To check for the convergence orders of the two methods, their convergence order was verified with a test in `tests/test_convergence`. It instnaciates the `ExplicitRungeKutta` method for both variants of the Bogacki-Shampine pair (once with $b$-vector `b_bogackiShampine` and once with $b$-vector `b_hat_bogackiShampine`).

## Relation between tolerance and errror at the end time

To verify that the error at the end time $e(T)$ is approximately proportional to the given tolerance $tol$, an experiment was set up in `demos/demo_stepsizecontrol.cpp`: Two different variants of the `EmbedddTimeStepper` were executed on a simple mass-spring-system with different tolerances and $e(T)$, with $T=2\pi s$, was plotted against $tol$. The used variants of `EmbeddedTimeStepper` were
1. A `GeneralEmbeddedTimeStepper` using `ExplicitEuler` for error estimation and `CrankNicolson` for precise results
2. A `EmbeddedRungeKutta` using the Bogacki-Shampine pair
The tolerances $k \cdot 0.001$ with $k \in [1, 20] \cap \mathbb{N}$ were used

A linear reference line from $(0,0)$ to the data point with the largest tolerance was plotted, as a reference for a linear function (so a proportional relation):

![Endpoint error against tolerance](../automatic_stepsize_control/tolerance_vs_end_error.png)

For the `EmbeddedRungeKutta`, the curve has some deviation from the straight line and the curve seems to flatten out a bit. However, in the overall trend, it is close to proportional. At $tol=0.001m$, $e(T) \approx 0.0102m$ was computed, which would give a slope of about $10.19$. At $tol=0.02m$, $e(T) \approx 0.1449m$ was computed, which would give a slope of about $7.247$. So, the slope is not constant, but also doesn't have very big disturbances.

For the combination of `ExplicitEuler` and `CrankNicolson`, the curve seems to match the reference line perfectly. At $tol=0.001$, $e(T) \approx 0.0009371m$ was computed, giving a slope of about $0.9371$. At $tol=0.02m$, $e(T)\approx 0.01841m$ was computed, giving a slope of about $0.9283$. The slope stays nearly the same over all tested values of $tol$.


## Arenstorf orbit

In `demos/arenstoforbit.cpp`, the system of differential equations of the Arenstorf orbit were solved numerically using `SolveODE_Adaptive` and a `GeneralEmbeddedTimeStepper` with the `RK4` method for error estimate and the `Gauss-Legendre` method with 3 stages for the result.

The second-order system of ODEs was turned into the following first order system:

$$
\begin{align}
\alpha_1'&=\alpha_2\\
\alpha_2'&=\alpha_1 + 2 \cdot \alpha_4 - \hat{\mu}\cdot \frac{\alpha_1 + \mu}{N_1} - \mu \cdot \frac{\alpha_1 - \hat{\mu}}{N_2}\\
\alpha_3'&=\alpha_4\\
\alpha_4'&=\alpha_3 - 2 \cdot \alpha_2 - \hat{\mu} \cdot \frac{\alpha_3}{N_1} - \mu \cdot \frac{\alpha_3}{N_2}
\end{align}
$$

with

$$
\alpha_1 := x_1,\quad
\alpha_2 := x_1',\quad
\alpha_3 := x_2,\quad
\alpha_4 := x_2'
$$

This system of ODEs was put into a right-hand-side `NonlinearFunction`, together with it's derivative and `SolveODE_Adaptive` was used with $tol=1.5*10^{-5}$ and $\tau=0.001$. The initial values and end time were set according to the assignment description.

The same experiment was executed with constant time steps. The number of time steps were increased until $e(T)$ was below $1km$. Here is a comparison of the results:

| Method | Accepted steps | Rejected steps | Position error at T |
|---|---:|---:|---:|
| Adaptive RK4 / Gauss-Legendre, `tol = 1.5e-5` | 416 | 24 | 0.908428 km |
| Constant-step RK4 | 131,072 | — | 0.4693 km |

The trajectory computed with the adaptive method is shown here:

![Arenstorf orbit](../automatic_stepsize_control/arenstorf_orbit.png)

The earth is located at $(0, 0)$ and the moon is located at $(0, 1)$, which is also the start point and desired end point of the orbit. One can see that at points were the curvature is high, data points are very close to each other, which implies a small step size, whereas at points where the curvature is low, the step size is larger.

In the following plot, the step size $\tau$ is plotted over time.
![Arenstorf adaptive step size](../automatic_stepsize_control/arenstorf_stepsize.png)

It matches the above interpretation of the orbit plot when taking into account that the starting and ent point is $(0,1)$, where the step size is very small, because the curvature of the curve is so high. The step size becomes larger when the curve is almost straight and becomes smaller when it changes direction quite fast.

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

![Oregonator concentrations on a logarithmic scale](../automatic_stepsize_control/oregonator_concentrations.png)
