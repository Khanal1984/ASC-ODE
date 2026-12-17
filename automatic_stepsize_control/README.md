# Automatic step-size control

This chapter is about the results of chapter 20 in the lecture notes.

The numeric results are stored in text files in the `automatic_stepsize_control` directory and plots are generated in `automatic_stepsize_control/evaluation`.

## Adaptive solver and embedded methods

In `src/embeddedtimestepper.hpp`, an abstract base class `EmbeddedTimeStepper` was defined.
It has two implementations: 
1. `GeneralEmbeddedTimeStepper`, which allows to use two different time stepping methods, one for error estimate and one for an accurate result
2. `EmbeddedRungeKutta`, which allows to simulate 2 Runge-Kutta methods with different $b$ vectors, where actually only one result is computed per time step and the second $b$ vector is only used for error estimation.

The `EmbeddedTimeStepper::order()` function is implemented using the same principle used in tests in `tests/test_convergence` to estimate the convergence order, see the next subsection.

Also in `src/embeddedtimestepper.hpp`, the method `SolveODE_Adaptive` was implemented. It uses the proposed ingredients from *20.1.1* with a **safety factor** of $0.9$, a **minimum factor** of $0.2$ and a **maxmimum factor** of $5.0$. For calculating the error, the **eucledian norm** is the default for turning the difference vector into a scalar. However, **custom norms** can be passed. In case of a non-converging Newton's method, `y` is restored and the timestep $\tau$ is halfed. Accepted and rejected steps are counted and returned. 

## Bogacki-Shampine pair and tolerance check

The Bogacki-Shampine tableau is defined in
`src/embeddedtimestepper.hpp` (`a_bogackiShampine`, `b_bogackiShampine`, `b_hat_bogackiShampine` and `c_bogackiShampine`).

To check for the convergence orders of the two methods, their convergence order was verified with tests in `tests/test_convergence`:
* **"Bogacki-Shampine 1 has order 2"** for weights $b$
* **"Bogacki-Shampine 2 has order 3"** for weights $\hat{b}$
Each test instantiates `EmbeddedRungeKutta`with the respective $b$-vector and checks for the respective convergence order.

The convergence order is estimated with a simple mass-spring-system that runs until $T=2\cdot \pi$ for different values of $\tau$ and computing $\log_2\left( \frac{e(\tau)}{e(\frac{\tau}{2})} \right)$. Wihin a tolerance of $\epsilon = 0.1$, the orders are estimated correctly ($3$ for $b$ and $2$ for $\hat{b}$)

## Relation between tolerance and errror at the end time

To verify that the error $e(T)$ at the end time $T$ is approximately proportional to the given tolerance $tol$, an experiment was set up in `demos/demo_stepsizecontrol.cpp`: Two different variants of the `EmbedddTimeStepper` were executed on a simple mass-spring-system with different tolerances and $e(T)$, with $T=2\pi s$, was plotted against $tol$, with $tol \in \{k \cdot 0.001| k \in \mathbb{N}, 1 \le k \le 20\}$. The used variants of `EmbeddedTimeStepper` were
1. A `GeneralEmbeddedTimeStepper` using `ExplicitEuler` for error estimation and `CrankNicolson` for precise results
2. An `EmbeddedRungeKutta` using the **Bogacki-Shampine** pair



A linear reference line from $(0,0)$ to the data point with $tol=0.02$ was plotted, as a reference for a linear function (so a proportional relation):

![Endpoint error against tolerance](../automatic_stepsize_control/tolerance_vs_end_error.png)

For the `EmbeddedRungeKutta`, the curve has some deviation from the straight line and the curve seems to flatten out a bit. However, in the overall trend, it is close to proportional. At $tol=0.001$, $e(T) \approx 0.0102$ was computed, which would give a slope of about $10.19$. At $tol=0.02$, $e(T) \approx 0.1449$ was computed, which would give a slope of about $7.247$. So, the slope is not constant, but also doesn't have very big disturbances.

For the combination of `ExplicitEuler` and `CrankNicolson`, the curve seems to match the reference line perfectly. At $tol=0.001$, $e(T) \approx 0.0009371$ was computed, giving a slope of about $0.9371$. At $tol=0.02m$, $e(T)\approx 0.01841$ was computed, giving a slope of about $0.9283$. The slope stays nearly the same over all tested values of $tol$.


## Arenstorf orbit

In `demos/arenstoforbit.cpp`, the system of differential equations of the **Arenstorf orbit** were solved numerically using `SolveODE_Adaptive` and a `GeneralEmbeddedTimeStepper` with the $RK_4$ method for error estimate and the **Gauss-Legendre** method with $3$ stages for the result.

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

This system of ODEs was put into a right-hand-side `NonlinearFunction`, together with it's derivative and `SolveODE_Adaptive` was used with $tol=1.5 \cdot 10^{-5}$ and $\tau=0.001$. The initial values and end time were set according to the assignment description.

The same experiment was executed with constant time steps. The experiment was executed mutliple times with different number of time steps. The numbers of time steps were $2^k$ with increasing integer $k$ until $e(T)$ was below $1\mathrm{km}$. Here is a comparison of the results:

| Method | Accepted steps | Rejected steps | Position error at T |
|---|---:|---:|---:|
| Adaptive RK4 / Gauss-Legendre, `tol = 1.5e-5` | 416 | 24 | 0.908428 km |
| Constant-step RK4 | 131,072 | — | 0.4693 km |

The trajectory computed with the adaptive method is shown here:

![Arenstorf orbit](../automatic_stepsize_control/arenstorf_orbit.png)

The earth is located at $(0, 0)$ and the moon is intially located at $(0, 1)$. The start point and desired end point of the satellite is $(1,0)$.

One can see that in regions with high curvature, data points are very close to each other, which implies a small step size, whereas in regions with low curvature, the step size is larger.

In the following plot, the step size $\tau$ is plotted over time.

![Arenstorf adaptive step size](../automatic_stepsize_control/arenstorf_stepsize.png)

It matches the above interpretation of the orbit plot when taking into account that the starting and ent point is $(1,0)$, where the step size is very small, because the curvature of the curve is so high. The step size becomes larger when the curve is almost straight and becomes smaller when it changes direction quite fast.

To visualize the speed better, the gif shows the sattelite's motion in time:
![Arentsorf orbit gif](../automatic_stepsize_control/arenstorf_orbit_corotating.gif)

## Oregonator

In `demos/oregonator.cpp`, the Oregonator ODE system is implemented and solved. The right-hand-side `NonLinearFunction` was just the ODE system like it was described in the assignment description. Also the initial values were set as given in the assignment description.

The scaled error norm was used:

$$
\left(\frac{1}{5}\sum_{k=1}^{5}
\left(\frac{y_{2,k} - y_{1,k}}{\mathrm{atol}+\mathrm{rtol}|y_k|}\right)^2\right)^{1/2},
$$

using `atol = 1e-12`, `rtol = 1e-6`, and a tolerance of $1$. The output is
sampled every 0.1 time units for plotting; step counts include every accepted
and rejected adaptive step.

| Method | Accepted steps | Rejected steps |
|---|---:|---:|
| Bogacki-Shampine 3(2) | 12,640,442 | 241 |
| Implicit Euler / two-stage Radau IIA | 63,479 | 0 |

The large difference is consistent with the stiffness of the Oregonator: the
explicit method must take very small steps for stability as well as accuracy.

The solutions look very similar and match the expected result.

![Oregonator concentrations on a logarithmic scale](../automatic_stepsize_control/oregonator_concentrations.png)
