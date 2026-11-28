# Time-stepping methods for the mass-spring system

## Methods
We implemented four methods in `src/timestepper.hpp`:
- **Explicit Euler:** y_{n+1} = y_n + τ f(y_n)
- **Improved Euler:** half step to get ỹ, then y_{n+1} = y_n + τ f(ỹ)
- **Implicit Euler:** y_{n+1} = y_n + τ f(y_{n+1}), solved with Newton's method
- **Crank-Nicolson:** y_{n+1} = y_n + τ/2 (f(y_n) + f(y_{n+1}))

## Comparison (T = 4π, N = 100)
![Phase plot of all four methods](comparison_Timestepper/Compare_all_four_phase.png)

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

## Order of convergence
![Convergence plot](convergence/convergence.png)

*Figure 2: Error at T = 2π against step size τ, N = 2⁴ … 2¹².*

We solved the mass-spring system (m = k = 1, y(0) = (1, 0)) up to T = 2π with N = 2⁴, …, 2¹² steps and measured the error ‖y_N − y(T)‖ against the exact solution y(T) = (1, 0). In the log-log plot, each method gives a straight line whose slope is its order. A least-squares fit gives 1.09 for Explicit Euler, 0.92 for Implicit Euler, and 2.00 for both Improved Euler and Crank-Nicolson. For small step sizes, halving τ halves the error of the two Euler methods (order 1) and quarters the error of Improved Euler and Crank-Nicolson (order 2). The fitted values for the Euler methods deviate slightly from 1 because the coarsest step sizes are not yet in the asymptotic range. At N = 4096, the second-order methods are about 2000–4000 times more accurate than the first-order methods at nearly the same cost.