# Automatic Differentiation class

## Extending the existing AutoDiff class
Automatic Differentiation provides a useful tool in deriving differentiable functions by the rules of calculus. The provided implementation is extended with:

-  AutoDiff derivative minus a scalar
-  AutoDiff for subtraction for one derived component
-  AutoDiff for subtraction between two derived components
-  AutoDiff for the quotient rule
-  AutoDiff for the chain rule for cosinus
-  AutoDiff for the chain rule for the exponential function
-  AutoDiff for the logarithm function
-  AutoDiff for a scalar times a derivative
-  AutoDiff for a derivative times a scalar

## Using AutoDiff for Legendre plot evaluation
The next step uses the AutoDiff class and evaluates the Legendre polynomials up to order 5 and their derivatives. 
![Legendre polynomials up to n = 5](../legendre_polynomials/legendre_polynomials.png)
*Figure 1: Comparison of Legendre polynomials up to order n = 5 in the interval -1 < x < 1>.*

Since Legendre polynomials are defined recursively, one can see that the order increases by one for each new polynom, starting at a constant function and going up to a polynom of fifth order.

![Legendre polynomial derivatives up to n = 5](../legendre_polynomials/legendre_polynomial_derivatives.png)
*Figure 2: Comparison of Legendre polynomial derivatives up to order n = 5 in the interval -1 < x < 1>.*

Similarly, the derivatives increase by one for each Legendre polynomial, starting at a constant function at y = 0 and going up to a fourth order polynom.

## Testing the AutoDiff class with the PendulumAD class

First, the given second order ODE needs to be reduced to a first order ODE system:
$$
v(t) = \dot{\alpha}(t)
$$

Therefore,

$$
\dot{v}(t) = \ddot{\alpha}(t)
$$

The first-order ODE system is

$$
\begin{aligned}
\dot{\alpha}(t) &= v(t), \\
\dot{v}(t) &= -\frac{g}{l}\sin(\alpha(t)), \\
\end{aligned}
$$

with the initial conditions

$$
\begin{aligned}
\alpha(t_0) &= \alpha_0, \\
v(t_0) &= \alpha_{0p}.
\end{aligned}
$$

For the test of the AutoDiff class, the operator* for scalar times a derivative needed to be implemented. The initial conditions of $l = 1, g=9.81, v = 1 $ and $\alpha = 0.5$ are assumed, which gives 

$$
f(x) =
\begin{pmatrix}
1.0\
-4.70316
\end{pmatrix}
$$

and the Jacobian matrix

$$
J(x) =
\begin{pmatrix}
0 & 1\ \\
-8.60908 & 0
\end{pmatrix}
$$

The results confirm that the PendulumAD class correctly evaluates the right-hand side of the ODE system and computes its Jacobian using automatic differentiation.