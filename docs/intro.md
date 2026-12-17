# Welcome to ASC-ODE's documentation!


ASC-ODE is a C++ library for solving ordinary differential equations (ODEs).
The equation is defined by the right hand side function.
ASC-ODE provides various time-steppers which may be used for odes with right hand sides
given by a function object.



## Installation

install XXX-odesolver via git-clone:

    git clone https://github.com/my-github-clone/my-ode-solver.git


To configure and build some tests do

    cd my-ode-solver
    git submodule update --init
    mkdir build
    cd build
    cmake ..
    make
    

## Available time-stepping methods are

- Explicit Euler
- Implicit Euler
- Improved Euler
- Crank Nicolson
- Embedded Timestepper (Embedded Runge Kutta, General embedded timestepper)
- Implicit Runge Kutta (GaussLegendre, Gauss RadauIIA with different stages)
- Explicit Runge Kutta
- Störmer Verlet
- Generalized alpha method
- Newmark






   
