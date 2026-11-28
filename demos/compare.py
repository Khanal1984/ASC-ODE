# Usage:  python3 ../demos/compare.py fileA.txt fileB.txt ...
# Draws all given result files in one picture, together with the exact solution,
# and saves the pictures as time.png and phase.png.
# Each file gets its own line style and markers, so lines that lie on top of
# each other stay visible.

import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')            # save to files, no window needed
import matplotlib.pyplot as plt

files = sys.argv[1:]
styles  = ['-', '--', '-.', ':']             # solid, dashed, dash-dot, dotted
markers = ['o', 's', '^', 'x']               # circle, square, triangle, cross
widths  = [4, 2.5, 1.5, 1]                   # first line thickest, so later ones show on top

# exact solution of the mass-spring system (m = k = 1, start at x=1, v=0)
tend = max(np.loadtxt(f)[-1,0] for f in files)   # end time of the runs
t = np.linspace(0, tend, 2000)

# picture 1: position over time
plt.figure()
for i, f in enumerate(files):
    data = np.loadtxt(f)
    plt.plot(data[:,0], data[:,1], linestyle=styles[i % 4], linewidth=widths[i % 4],
             marker=markers[i % 4], markevery=max(1, len(data)//15), label=f)
plt.plot(t, np.cos(t), 'k', linewidth=0.8, label='exact')
plt.xlabel('time')
plt.ylabel('position')
plt.title('Position over time')
plt.legend()
plt.grid()
plt.savefig('time.png')

# picture 2: phase plot (position against velocity)
plt.figure()
for i, f in enumerate(files):
    data = np.loadtxt(f)
    plt.plot(data[:,1], data[:,2], linestyle=styles[i % 4], linewidth=widths[i % 4],
             marker=markers[i % 4], markevery=max(1, len(data)//15), label=f)
plt.plot(np.cos(t), -np.sin(t), 'k', linewidth=0.8, label='exact')
plt.xlabel('position')
plt.ylabel('velocity')
plt.title('Phase plot')
plt.axis('equal')
plt.legend()
plt.grid()
plt.savefig('phase.png')

print('saved time.png and phase.png')