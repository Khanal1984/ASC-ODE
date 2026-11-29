# Usage (in the build folder):
#   python3 ../demos/plot_rc.py A rc_A_ExplicitEuler_N100.txt rc_A_ImplicitEuler_N100.txt ...
# The first argument is the parameter set: A (R = C = 1) or B (R = 100, C = 1e-6).
# Plots U_C over time for every file, together with the exact solution,
# and saves the picture as rc_<set>.png

import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')            # save to files, no window needed
import matplotlib.pyplot as plt

paramset = sys.argv[1]
files = sys.argv[2:]
RC = 1.0 if paramset == 'A' else 100 * 1e-6

# exact solution of  U_C + RC U_C' = cos(w t),  U_C(0) = 0
w = 100 * np.pi
tend = max(np.loadtxt(f)[-1, 0] for f in files)
t = np.linspace(0, tend, 5000)
a = 1 / (1 + (w*RC)**2)
b = w*RC / (1 + (w*RC)**2)
exact = a*np.cos(w*t) + b*np.sin(w*t) - a*np.exp(-t/RC)

styles = ['-', '--', '-.', ':']
plt.figure()
for i, f in enumerate(files):
    data = np.loadtxt(f)
    plt.plot(data[:,0], data[:,1], linestyle=styles[i % 4], label=f)
plt.plot(t, exact, 'k', linewidth=0.8, label='exact')

# keep the y-axis around the exact solution, so an exploding method
# does not squeeze everything else into a flat line
span = exact.max() - exact.min()
plt.ylim(exact.min() - 0.5*span, exact.max() + 0.5*span)

plt.xlabel('time t')
plt.ylabel('U_C')
plt.title(f'RC circuit, parameter set {paramset} (RC = {RC:g})')
plt.legend(fontsize=8)
plt.grid()
plt.savefig(f'rc_{paramset}.png')
print(f'saved rc_{paramset}.png')