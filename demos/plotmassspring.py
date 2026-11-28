import numpy as np
import sys

fname = sys.argv[1] if len(sys.argv) > 1 else 'output_test_ode.txt'
data = np.loadtxt(fname, usecols=(0, 1, 2))

import matplotlib.pyplot as plt

t = np.linspace(0, data[-1, 0], 1000)

plt.plot(data[:,0], data[:,1], label='position')
plt.plot(data[:,0], data[:,2], label='velocity')
plt.plot(t, np.cos(t), 'k--', label='exact position')
plt.plot(t, -np.sin(t), 'k:', label='exact velocity')
plt.xlabel('time')
plt.ylabel('value')
plt.title('Mass-Spring System Time Evolution')
plt.legend()
plt.grid()
plt.show()

plt.plot(data[:,1], data[:,2], label='phase plot')
plt.plot(np.cos(t), -np.sin(t), 'k--', label='exact')
plt.xlabel('position')
plt.ylabel('velocity')
plt.title('Mass-Spring System Phase Plot')
plt.legend()
plt.grid()
plt.axis('equal')
plt.show()