# Time-stepping methods for the mass-spring system

## Methods
We implemented four methods in `src/timestepper.hpp`:
- **Explicit Euler:** y_{n+1} = y_n + τ f(y_n)
- **Improved Euler:** half step to get ỹ, then y_{n+1} = y_n + τ f(ỹ)
- **Implicit Euler:** y_{n+1} = y_n + τ f(y_{n+1}), solved with Newton's method
- **Crank-Nicolson:** y_{n+1} = y_n + τ/2 (f(y_n) + f(y_{n+1}))

## Explicit Euler with different step sizes and end times (exercise 17.2)

We first ran Explicit Euler alone, with T = 4π (two full oscillations) and
N = 100, 500 and 1000 steps, and with N = 1000 steps up to T = 2π and T = 4π.

![Explicit Euler, T = 4π, N = 100, 500, 1000](../results_Timestepper/ExplicitEuler/compare_T4pi_N100_N500_N1000_phase.png)

*Figure: Explicit Euler phase plot, T = 4π, N = 100, 500, 1000.*

| T | N | τ | Radius at T (exact: 1) | Error at T |
|---|---|---|---|---|
| 4π | 100 | 0.126 | 2.19 | 1.19 |
| 4π | 500 | 0.025 | 1.17 | 0.17 |
| 4π | 1000 | 0.013 | 1.08 | 0.08 |

Explicit Euler spirals outward in every run: the radius, and with it the energy,
grows in every step. Smaller steps make the spiral tighter. Going from N = 500
to N = 1000 halves τ and roughly halves the error (0.17 to 0.08), which matches
a first-order method.

![Explicit Euler, N = 1000, T = 2π and 4π](../results_Timestepper/ExplicitEuler/compare_exp_T2pi_T4pi_N1000_phase.png)

*Figure: Explicit Euler phase plot, N = 1000, T = 2π and T = 4π.*

With N = 1000, the radius at the end is 1.02 for T = 2π and 1.08 for T = 4π.
The longer run has twice the time and, with the same N, twice the step size,
so for a first-order method we expect about 2 × 2 = 4 times the error. The
measured errors are 0.020 and 0.082. The error of Explicit Euler keeps growing
with time and never settles back to the exact circle.

## Comparison (T = 4π, N = 100)
![Phase plot of all four methods](../results_Timestepper/comparison_Timestepper/Compare_all_four_phase.png)

*Figure 1: Comparison of all four methods, T = 4π, N = 100 (τ ≈ 0.126).*

| Method | Radius at T (exact: 1) |
|---|---|
| Explicit Euler | 2.19 |
| Improved Euler | 1.003 |
| Implicit Euler | 0.46 |
| Crank-Nicolson | 1.0000 |

Explicit Euler spirals outward (gains energy), Implicit Euler spirals inward
(loses energy), Improved Euler stays close to the circle, and Crank-Nicolson
keeps the energy exactly (radius 1).
Explicit Euler uses the slope at the start of each step and overshoots, while
Implicit Euler uses the slope at the end and damps the motion. Crank-Nicolson
averages both slopes, so the two effects cancel.

## Order of convergence (exercise 17.4.4)
![Convergence plot](../results_Timestepper/convergence/convergence.png)

*Figure 2: Error at T = 2π against step size τ, N = 2⁴ … 2¹².*

We solved the mass-spring system (m = k = 1, y(0) = (1, 0)) up to T = 2π with N = 2⁴, …, 2¹² steps and measured the error ‖y_N − y(T)‖ against the exact solution y(T) = (1, 0). In the log-log plot, each method gives a straight line whose slope is its order. A least-squares fit gives 1.09 for Explicit Euler, 0.92 for Implicit Euler, and 2.00 for both Improved Euler and Crank-Nicolson. For small step sizes, halving τ halves the error of the two Euler methods (order 1) and quarters the error of Improved Euler and Crank-Nicolson (order 2). The fitted values for the Euler methods deviate slightly from 1 because the coarsest step sizes are not yet in the asymptotic range. At N = 4096, the second-order methods are about 2000–4000 times more accurate than the first-order methods at nearly the same cost.

## Automatic convergence test (exercise 17.4.5)

`tests/test_convergence.cpp` checks with Catch2 that the observed order
p = log2( e(τ) / e(τ/2) ) matches the expected order within ±0.1 for
N = 2^7, ..., 2^12 (order 1 for both Euler methods, order 2 for Improved
Euler and Crank-Nicolson). Run it with `ctest` or `./tests/test_convergence`
in the build folder. All 4 test cases (20 assertions) pass.

## RC circuit (exercise 17.4.6 and 17.4.7)

The circuit equation U_C + RC U_C' = U_0(t) with U_0(t) = cos(100πt) and
U_C(0) = 0 is brought into autonomous form by adding the time as a second
unknown: y = (U_C, t), y0' = (cos(100π y1) − y0)/(RC), y1' = 1.
Program: `demos/test_rc.cpp`, plot script: `demos/plot_rc.py`, T = 0.1.

![RC set A, N = 100](../results_Timestepper/RCcircuit/rc_A_N100.png)

*Figure 3: Parameter set A (R = C = 1), N = 100.*

![RC set B, N = 100](../results_Timestepper/RCcircuit/rc_B_N100.png)

*Figure 4: Parameter set B (R = 100, C = 10⁻⁶), N = 100. Explicit Euler is unstable.*

For the test equation U' = −U/(RC), one step multiplies U by the stability function:

| Method | Factor per step | Set B, N = 100 (τ/RC = 10) |
|---|---|---|
| Explicit Euler | 1 − τ/RC | −9 (unstable) |
| Implicit Euler | 1/(1 + τ/RC) | 1/11 |
| Crank-Nicolson | (1 − τ/(2RC))/(1 + τ/(2RC)) | −2/3 |

Explicit Euler is only stable for τ < 2RC. For set B (RC = 10⁻⁴) this needs
N > 500 steps; with N = 100 the error grows by a factor 9 per step and reaches
about 10⁹⁵. With N = 1000 and 10000 all methods agree with the exact solution.
Implicit Euler and Crank-Nicolson are stable for every step size.
Crank-Nicolson shows small oscillations at the start for N = 100, because its
factor −2/3 changes sign in every step, while Implicit Euler damps them immediately.

Parameter set B is **stiff**: the circuit reacts on the time scale RC = 10⁻⁴ s,
much faster than the source changes (period 0.02 s), so explicit methods need
very small steps for stability alone. Parameter set A (RC = 1) is not stiff.

