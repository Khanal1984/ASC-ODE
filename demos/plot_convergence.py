# Usage (in the build folder):   python3 ../demos/plot_convergence.py
# Reads convergence_<method>.txt (columns: N tau error), plots error against tau
# on a log-log scale, and estimates each method's order from the slope.

import numpy as np
import matplotlib
matplotlib.use('Agg')            # save to files, no window needed
import matplotlib.pyplot as plt

methods = ['ExplicitEuler', 'ImprovedEuler', 'ImplicitEuler', 'CrankNicolson']
markers = ['o', 's', '^', 'x']

plt.figure()
for m, mk in zip(methods, markers):
    data = np.loadtxt('../results_Timestepper/convergence/convergence_' + m + '.txt')
    tau, err = data[:,1], data[:,2]

    # order = slope of the line in the log-log plot, from a straight-line fit
    order = np.polyfit(np.log(tau), np.log(err), 1)[0]
    print(f'{m:15s} order = {order:.2f}')
    plt.loglog(tau, err, marker=mk, label=f'{m} (order {order:.2f})')

# reference lines with slope 1 and 2, to compare by eye
tau = np.loadtxt('../results_Timestepper/convergence/convergence_ExplicitEuler.txt')[:,1]
plt.loglog(tau, 2*tau,      'k--', linewidth=0.8, label='slope 1 (reference)')
plt.loglog(tau, 0.5*tau**2, 'k:',  linewidth=0.8, label='slope 2 (reference)')

plt.xlabel('step size tau')
plt.ylabel('error |y_N - y(T)|')
plt.title('Convergence at T = 2 pi')
plt.legend()
plt.grid(True, which='both', linewidth=0.3)
plt.savefig('../results_Timestepper/convergence/convergence.png')
print('saved convergence.png')


# Plot convergence from GaussLegendre and RadauIIA
methods = ['GaussLegendre', 'RadauIIA']
stages = [1, 2, 3]
markers = ['o', 's', '^']

plt.figure()
for m in methods:
    for s, mk in zip(stages, markers):
        data = np.loadtxt(f'../results_Timestepper/convergence/convergence_{m}_s{s}.txt')
        tau, err = data[:,1], data[:,2]

        # order = slope of the line in the log-log plot, from a straight-line fit
        order = np.polyfit(np.log(tau), np.log(err), 1)[0]
        print(f'{m:15s} s={s} order = {order:.2f}')
        plt.loglog(tau, err, marker=mk, label=f'{m} s={s} (order {order:.2f})')

# reference lines with slope 1 and 2, to compare by eye
tau = np.loadtxt('../results_Timestepper/convergence/convergence_ExplicitEuler.txt')[:,1]
plt.loglog(tau, 2*tau,       'k--', linewidth=0.6, alpha=0.6, label='slope 1')
plt.loglog(tau, 0.5*tau**2,  'k:',  linewidth=0.6, alpha=0.6, label='slope 2')
plt.loglog(tau, 0.1*tau**3,  'r--', linewidth=0.6, alpha=0.6, label='slope 3')
plt.loglog(tau, 0.05*tau**4, 'b--', linewidth=0.6, alpha=0.6, label='slope 4')
plt.loglog(tau, 0.02*tau**5, 'g--', linewidth=0.6, alpha=0.6, label='slope 5')
plt.loglog(tau, 0.01*tau**6, 'm--', linewidth=0.6, alpha=0.6, label='slope 6')

plt.xlabel('step size tau')
plt.ylabel('error |y_N - y(T)|')
plt.title('Convergence at T = 2 pi')
plt.legend(loc='upper left',bbox_to_anchor=(1.02, 1), fontsize=11,frameon=True)


plt.grid(True, which='both', linewidth=0.3)

plt.savefig('../rungekutta/convergence_Gauss_Radau.png',bbox_inches='tight',dpi=300)
print('saved convergence_Gauss_Radau.png')


methods = ["ExplicitRK4"]
markers = ['o']

plt.figure()
for m in methods:
    for s, mk in zip(stages, markers):
        data = np.loadtxt(f'../results_Timestepper/convergence/convergence_{m}.txt')
        tau, err = data[:,1], data[:,2]

        # order = slope of the line in the log-log plot, from a straight-line fit
        order = np.polyfit(np.log(tau), np.log(err), 1)[0]
        print(f'{m:15s} s={s} order = {order:.2f}')
        plt.loglog(tau, err, marker=mk, label=f'{m} s={s} (order {order:.2f})')

# reference lines with slope 1 and 2, to compare by eye
tau = np.loadtxt('../results_Timestepper/convergence/convergence_ExplicitEuler.txt')[:,1]
plt.loglog(tau, 0.05*tau**4, 'b--', linewidth=0.6, alpha=0.6, label='slope 4')
plt.xlabel('step size tau')
plt.ylabel('error |y_N - y(T)|')
plt.title('Convergence at T = 2 pi')
plt.legend(loc='upper left',bbox_to_anchor=(1.02, 1), fontsize=11,frameon=True)


plt.grid(True, which='both', linewidth=0.3)

plt.savefig('../rungekutta/convergence_RK4.png',bbox_inches='tight',dpi=300)
print('saved convergence_RK4.png')
