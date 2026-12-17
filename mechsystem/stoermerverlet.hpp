#pragma once

#include <functional>
#include <memory>
#include <vecexpr.hpp>

#include "nonlinfunc.hpp"

namespace ASC_ode {
inline void SolveODE_Verlet(
    double tend, int steps, VectorView<double> x, VectorView<double> dx,
    std::shared_ptr<NonlinearFunction> rhs,
    std::function<void(double, VectorView<double>, VectorView<double>)> callback = nullptr)
{
    const double tau = tend / steps;
    double t = 0;
    for (int i = 0; i < steps; i++)
    {
        Vector<> a_x_n(rhs->dimF());
        rhs->evaluate(x, a_x_n);
        Vector<> dx_intermediate = dx + tau / 2 * a_x_n;
        x = x + tau * dx_intermediate;
        Vector<> a_x_n_plus_1(rhs->dimF());
        rhs->evaluate(x, a_x_n_plus_1);
        dx = dx_intermediate + tau / 2 * a_x_n_plus_1;
        t += tau;
        if (callback)
        {
            callback(t, x, dx);
        }
    }
}
} // namespace ASC_ode