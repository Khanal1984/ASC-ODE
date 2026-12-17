## Distance Constraints and Jacobian Derivation

This section extends the mass-spring model described in [Introduction to Scientific Computing – Mechanical Systems](https://jschoeberl.github.io/IntroSC/ODEs/mechanical.html), in particular sections 21.5 and 21.6, by introducing distance constraints using Lagrange multipliers.

### 0. Run and build existing mass spring system
Without constraints, all methods run through.


### 1. Distance constraints and force equation
Considered is a system of point masses $m_i$ with time-dependent positions $x_i(t)$. Between two masses, there can be a connector. A connector can refer either to a fixed point or to a movable mass.

For a fixed point $x_0$ connected to a mass $x_i$, the constraint becomes

$$
c_i(x)=\|x_i-x_0\|^2-l_i^2=0.
$$


For a system with $N_c$ constraints, the individual constraint equations are collected into the vector

$$
c(x)=
\begin{pmatrix}
c_1(x)\\
\vdots\\
c_{N_c}(x)
\end{pmatrix}.
$$

which must satisfy c(x) = 0.
The constraints are enforced using Lagrange multipliers. Each constraint has one multiplier $\lambda_j$. The force acting on the system consists of the physical forces and the constraint forces:

$$
F(x,\lambda)
=
-\nabla_x U(x)
+
\nabla_x c(x)^T\lambda.
$$


### 2. Derivation of the constraint force

From the constraint equation above we can derive the partial derivatives with respect to $x_i$ and $x_j$, using $d=x_j-x_i$:

$$
\frac{\partial c_{ij}}{\partial x_i}=-2d^T,
\qquad
\frac{\partial c_{ij}}{\partial x_j}=2d^T.
$$

In the code, $x_i$ and $x_j$ are refered to as $p_1$ and $p_2$.
Therefore, the constraint forces obtained from the Lagrange function are

$$
F_i^{(c)}=-2\lambda_{ij}d,
$$

$$
F_j^{(c)}=2\lambda_{ij}d.
$$

If one connector is fixed, only the force acting on the movable mass is added to the system. For a system with several constraints, the corresponding force contributions are summed.

### 3. Extended system and mass matrix

The state vector is extended by the Lagrange multipliers. For $N$ masses in $D$ spatial dimensions and $N_c$ constraints, we have

$$
z=
\begin{pmatrix}
x\\
\lambda
\end{pmatrix}
=
\begin{pmatrix}
x_1\\
\vdots\\
x_N\\
\lambda_1\\
\vdots\\
\lambda_{N_c}
\end{pmatrix}.
$$

The dimension of the extended state vector is

$$
\dim(z)=DN+N_c.
$$

The resulting equations form a differential-algebraic equation (DAE), as explained in the provided assignment description:

$$
\begin{pmatrix}
M&0\\
0&0
\end{pmatrix}
\begin{pmatrix}
\ddot{x}\\
\ddot{\lambda}
\end{pmatrix}
=
\begin{pmatrix}
F(x,\lambda)\\
c(x)
\end{pmatrix}.
$$

Here, $M$ is the physical mass matrix. The `Projector` acts as the identity on the physical position components and returns zero for the multiplier components. The Lagrange multipliers are treated as additional position variables by the time-stepping method. 

### 4. Jacobian of the constraint forces

Newton's method requires the Jacobian of the system function:

$$
J(z)=\frac{\partial f}{\partial z}.
$$

For one constraint, the force contributions are

$$
F_i^{(c)}=-2\lambda_{ij}(x_j-x_i),
$$

$$
F_j^{(c)}=2\lambda_{ij}(x_j-x_i).
$$

Differentiating with respect to the positions gives

$$
\frac{\partial F_i^{(c)}}{\partial x_i}
=2\lambda_{ij}I,
\qquad
\frac{\partial F_i^{(c)}}{\partial x_j}
=-2\lambda_{ij}I,
$$

$$
\frac{\partial F_j^{(c)}}{\partial x_i}
=-2\lambda_{ij}I,
\qquad
\frac{\partial F_j^{(c)}}{\partial x_j}
=2\lambda_{ij}I.
$$

Differentiating with respect to the Lagrange multiplier gives

$$
\frac{\partial F_i^{(c)}}{\partial\lambda_{ij}}=-2d,
$$

$$
\frac{\partial F_j^{(c)}}{\partial\lambda_{ij}}=2d.
$$

Since the implementation returns accelerations rather than forces, the corresponding Jacobian rows are divided by the mass.

### 5. Jacobian of the constraint equations

Deriving the constraint equation with respect to the Lagrange multiplier gives 

$$
\frac{\partial c_{ij}}{\partial\lambda_{ij}}=0.
$$

For two movable masses with distinct indices, the Jacobian contribution has the block structure

$$
J_c=
\begin{pmatrix}
\frac{2\lambda_{ij}}{m_i}I&
-\frac{2\lambda_{ij}}{m_i}I&
-\frac{2d}{m_i}\\
-\frac{2\lambda_{ij}}{m_j}I&
\frac{2\lambda_{ij}}{m_j}I&
\frac{2d}{m_j}\\
-2d^T&2d^T&0
\end{pmatrix}.
$$

The first two block rows correspond to the acceleration equations of the two masses. The last row corresponds to the algebraic constraint equation. For a fixed connector, the corresponding position columns and force row are omitted.

### 6. Jacobian of the spring forces

Next, the spring force is derived from the spring potential energy. Considering again a spring connecting two positions $x_i$ and $x_j$ gives the distance quation from before:

$$
d=x_j-x_i,
\qquad
r=\|d\|.
$$

For spring stiffness $k$ and unloaded length $l$, the force acting on the first mass is

$$
F_i^{(s)}
=
k\left(1-\frac{l}{r}\right)d.
$$

The force acting on the second mass is

$$
F_j^{(s)}=-F_i^{(s)}.
$$

To calculate the Jacobian, define the matrix

$$
A=k\left[
\left(1-\frac{l}{r}\right)I
+\frac{l}{r^3}dd^T
\right].
$$

The four position derivatives are

$$
\frac{\partial F_i^{(s)}}{\partial x_i}=-A,
\qquad
\frac{\partial F_i^{(s)}}{\partial x_j}=A,
$$

$$
\frac{\partial F_j^{(s)}}{\partial x_i}=A,
\qquad
\frac{\partial F_j^{(s)}}{\partial x_j}=-A.
$$

As with the constraint forces, the acceleration Jacobian rows are divided by the corresponding particle masses.

### 7. Assembly of the complete Jacobian

The complete Jacobian is assembled by adding the individual contributions from:

- Gravity, whose derivative is zero for constant gravitational acceleration.
- Spring forces.
- Constraint forces.
- Algebraic constraint equations.

Each contribution is inserted into the appropriate matrix block according to the indices of the connected masses and constraints.

The resulting Jacobian is used by Newton's method to solve the nonlinear system at every time step.

### 8. Verification of the analytical Jacobian

To verify the exact derivative calculation, it can be compared with a numerical approximation. Iterating through the system works and the errors stays small. The maximum error between the numerical and analytical Jacobian is 3.37657e-11. 

### 9. Experimenting with the pendulum

The double pendulum is extended by two more masses with springs attached. At the moment, masses can pass through each other. For visualization, run the file 'mass_spring.ipynb' with the first cell.

The second experiment constructs a crane with a spring connected to a moveable mass. The mass is spinning a lot. The higher the first number in Spring, the faster the ball is spinning. 

In the third example cell tries to replace the springs with distance constraints. Unfortunately, removing all distance constraints results in an error, since at least one spring must be defined to be able to run the code. only one distance constraint was placed due to that reason.

The fourth example implements a vibrating motion.

For the fifth example, a spinning top should be implemented. Unfortunately, this does not work correctly, since the springs are empty again and the implementation does not work without springs.


