# Runge Kutta methods

## Compare provided Runge Kutta methods

The provided methods for comparison are Gauss-Legendre, with stages 2,3 and 5, as well as Radau IIA, with 2, 3 and 5 stages. The stages can be adapted arbitrarily, but for comparison, only 2,3 and 5 are used.

The mass spring system is the test object. In the file 'test_ode.cpp' one can generate the output files. 

Since all methods are implicit, they should all converge to the analytical solution. This is proven by the following plot:

![Runge Kutta Methods plot](../rungekutta/rungekutta_massspring.png)

Since all of the methods are really good at modelling the analytical solution, a small sector is shown more in depth: 

![Runge Kutta Methods plot](../rungekutta/rungekutta_sector.png)

Only the method Radau IIA is sligthly to the left of the rest of the methods. This one has the lowest expected order (3). In general, GaussLegendre has an expected order of 2s and Radau IIA of order 2s-1, with s being the stages. 

## Obtain butcher tableau values

For GaussLegendere and Radau IIA with stages s=2 and s=3, the butcher tableaus should be obtained. ComputeABfromC is used to obtain results for a and b out of the c Vector. 

Radau IIA s=2 prints the following output:

$$
A =
\begin{bmatrix}
0.416667 & -0.0833333 \\
0.75 & 0.25
\end{bmatrix},

\qquad
b =
\begin{bmatrix}
0.75 \
0.25
\end{bmatrix},

\qquad
c =
\begin{bmatrix}
0.333333 \\
1
\end{bmatrix}.
$$

Here, the a and b values are correctly recovered from c and give the overall Butcher tableau:
$$
\begin{array}{c|cc}
\frac{1}{3} & \frac{5}{12} & -\frac{1}{12} \\
1 & \frac{3}{4} & \frac{1}{4} \\
\hline
& \frac{3}{4} & \frac{1}{4}
\end{array}
$$

Radau IIA s=3 obtains: 
$$
A =
\begin{bmatrix}
0.196815 & -0.0655354 & 0.023771 \\
0.394424 & 0.292073 & -0.0415488 \\
0.376403 & 0.512486 & 0.111111
\end{bmatrix},
$$

$$
b =
\begin{bmatrix}
0.376403 \
0.512486 \
0.111111
\end{bmatrix},
\qquad
c =
\begin{bmatrix}
0.155051 \\
0.644949 \\
1
\end{bmatrix}.
$$
Comparing to the table from Fronk, C., and Petzold, L., one recognises the same values, again obtaining the correct butcher tableau:

$$
\begin{array}{c|ccc}
\frac{4-\sqrt{6}}{10}
&
\frac{88-7\sqrt{6}}{360}
&
\frac{296-169\sqrt{6}}{1800}
&
\frac{-2+3\sqrt{6}}{225}
\\[8pt]
\frac{4+\sqrt{6}}{10}
&
\frac{296+169\sqrt{6}}{1800}
&
\frac{88+7\sqrt{6}}{360}
&
\frac{-2-3\sqrt{6}}{225}
\\[8pt]
1
&
\frac{16-\sqrt{6}}{36}
&
\frac{16+\sqrt{6}}{36}
&
\frac{1}{9}
\\
\hline
&
\frac{16-\sqrt{6}}{36}
&
\frac{16+\sqrt{6}}{36}
&
\frac{1}{9}
\end{array}
$$

Gauss-Legendre s=2 gives:
$$
A =
\begin{bmatrix}
0.25 & -0.0386751 \\
0.538675 & 0.25
\end{bmatrix},
\qquad
b =
\begin{bmatrix}
0.5 \
0.5
\end{bmatrix},
\qquad
c =
\begin{bmatrix}
0.211325 \\
0.788675
\end{bmatrix}.
$$

As before, the correct butcher tableau values are obtained: 
$$
\begin{array}{c|cc}
\frac{1}{2}-\frac{\sqrt{3}}{6}
& \frac{1}{4} & \frac{1}{4}-\frac{\sqrt{3}}{6} \\[6pt]
\frac{1}{2}+\frac{\sqrt{3}}{6}
& \frac{1}{4}+\frac{\sqrt{3}}{6} & \frac{1}{4} \\[6pt]
\hline
& \frac{1}{2} & \frac{1}{2}
\end{array}
$$

Gauss-Legendre s=3 results in: 
$$
A =
\begin{bmatrix}
0.138889 & -0.0359767 & 0.00978944 \\
0.300263 & 0.222222 & -0.0224854 \\
0.267988 & 0.480421 & 0.138889
\end{bmatrix},
$$

$$
b =
\begin{bmatrix}
0.277778 \
0.444444 \
0.277778
\end{bmatrix},
\qquad
c =
\begin{bmatrix}
0.112702 \\
0.5 \\
0.887298
\end{bmatrix}.
$$

For this method, the computed values also give the butcher tableau from Wikipedia:
$$
\begin{array}{c|ccc}
\frac{1}{2}-\frac{\sqrt{15}}{10}
& \frac{5}{36}
& \frac{2}{9}-\frac{\sqrt{15}}{15}
& \frac{5}{36}-\frac{\sqrt{15}}{30}
\\[8pt]
\frac{1}{2}
& \frac{5}{36}+\frac{\sqrt{15}}{24}
& \frac{2}{9}
& \frac{5}{36}-\frac{\sqrt{15}}{24}
\\[8pt]
\frac{1}{2}+\frac{\sqrt{15}}{10}
& \frac{5}{36}+\frac{\sqrt{15}}{30}
& \frac{2}{9}+\frac{\sqrt{15}}{15}
& \frac{5}{36}
\\
\hline
& \frac{5}{18}
& \frac{4}{9}
& \frac{5}{18}
\end{array}
$$

Overall, computeABfromC calculates the numerical values correctly. 

## Measuring the order of convergence for Radau IIA and Gauss-Legendre

Theoretically, the following orders of convergence are expected:

### Order of Convergence of Gauss–Legendre and Radau IIA Methods

| Number of stages | Gauss–Legendre method | Radau IIA method |
|:---:|:---:|:---:|
| 1 | 2 | 1 |
| 2 | 4 | 3 |
| 3 | 6 | 5 |

The order of convergence is given by:

- **Gauss–Legendre:** \(p = 2s\)
- **Radau IIA:** \(p = 2s - 1\)

where \(s\) denotes the number of stages.

![Order of convergence plot](../rungekutta/convergence_Gauss_Radau.png)

In the plot, the slopes are the theoretical order of convergence. Radau IIA s=1 and s=2 as well as Gauss-Legendre s=1 and s=2 match the theoretical slopes very well. As the order of convergence increases, the methods approach the machine limit, which results in lower convergence orders than theoretically at small timesteps. This is especially noticable at Gauss-Legendre s=3 and Radau IIA s=3. Furthermore, the convergence test fails for Gauss-Legendre s=3 and Radau IIA s=3, since the results are not within the tolerance of +-0.1 when calculating the real order of convergence.

Therefore the real obtained order of convergences are lower than the theorretical ones:
| Number of stages | Gauss–Legendre method | Radau IIA method |
|:---:|:---:|:---:|
| 1 | 2.00 | 0.92 |
| 2 | 4.00 | 3.00 |
| 3 | 3.42 | 4.07 |

Furthermore, the errors decrease for higher stage orders. At small timesteps, numerical rounding errors dominate instead of discretization errors.


## Compare Gauss Legendre with the Gauss points obtained through Newtons method from AutoDiff and Legendre polynomials

The Gauss-Legendre collocation points are calculated using Newton's method by finding the roots of the Legendre polynomials. The resulting points are compared with the reference values obtained using the GaussLegendre function. The output can be found when running the 'demo_autodiff.cpp' file.
This is the initial guess for the Newton solver:
$$
x_j =
\cos\left(
\frac{\pi(j+0.75)}{s+0.5}
\right),
\qquad 0 \leq j < s
$$

where:
- s is the number of stages (the degree of the Legendre polynomial).
- j is the index of the initial guess.
- pi is the mathematical constant pi.


The absolute error is calculated as:

$$
\text{Error} = |c_{\text{Newton}} - c_{\text{GaussLegendre}}|.
$$

**One stage \(s=1\)**

| NewtonSolver | GaussLegendre | Absolute Error |
|:------------:|:-------------:|:--------------:|
| 0.5 | 0.5 | 0 |

**Two stages \(s=2\)**

| NewtonSolver | GaussLegendre | Absolute Error |
|:------------:|:-------------:|:--------------:|
| 0.211325 | 0.211325 | 0 |
| 0.788675 | 0.788675 | 0 |

**Three stages \(s=3\)**

| NewtonSolver | GaussLegendre | Absolute Error |
|:------------:|:-------------:|:--------------:|
| 0.112702 | 0.112702 | 3.33067e-16 |
| 0.5 | 0.5 | 0 |
| 0.887298 | 0.887298 | 3.33067e-16 |

**Four stages \(s=4\)**

| NewtonSolver | GaussLegendre | Absolute Error |
|:------------:|:-------------:|:--------------:|
| 0.0694318 | 0.0694318 | 6.66134e-16 |
| 0.330009 | 0.330009 | 4.56857e-13 |
| 0.669991 | 0.669991 | 4.56857e-13 |
| 0.930568 | 0.930568 | 6.66134e-16 |

**Five stages \(s=5\)**

| NewtonSolver | GaussLegendre | Absolute Error |
|:------------:|:-------------:|:--------------:|
| 0.0469101 | 0.0469101 | 7.77156e-16 |
| 0.230765 | 0.230765 | 4.50096e-12 |
| 0.500000 | 0.500000 | 1.11022e-16 |
| 0.769235 | 0.769235 | 4.50107e-12 |
| 0.953090 | 0.953090 | 8.88178e-16 |

For stages 1 and 2, there is no difference between the obtained Gauss points from the roots of the Legendre polynomials and the GaussLegendre points. From stage 3 onwards, the error is extremely small. This confirms that the Newton Solver obtains very good results with the proposed inital guess.

## Test Explicit Runge Kutta Method with arbitrary butcher tableaus

The explicit Runge Kutta method is tested with the mass spring system again. Here, the solutions of the explicit Runge Kutta butcher tableau with a strictly lower triangular matrix for the a coefficient and stages = 2 and stages = 4 both agree with the analytical solution, as shown in the plot below. In contrast to the explicit Euler method, the solution does not experience unphysical growth over time and stays stable. However, sufficiently large timesteps can still lead to inaccurate or unstable results.

![Order of convergence plot](../rungekutta/explicitRK.png)

In the last step, the order of convergence for Runge Kutta s = 4 is tested with a convergence test. As shown in the figure below, the order of convergence matches the theoretical order of convergence.

![Order of convergence plot RK4](../rungekutta/convergence_RK4.png)

## References
Fronk, C., and Petzold, L. (2024). Training stiff neural ordinary differential equations with implicit single-step methods. *Chaos, 34*(12), 123147. `https://doi.org/10.1063/5.0243382`

Wikipedia contributors, "Gauss–Legendre method," Wikipedia, The Free Encyclopedia. Accessed: December 15, 2026. ['https://en.wikipedia.org/wiki/Gauss%E2%80%93Legendre_method']