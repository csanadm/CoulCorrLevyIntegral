import numpy as np
import matplotlib.pyplot as plt

# Read the data from the file
data = np.loadtxt('coulcorrtest.out')

# Plot the data
plt.plot(data[:,0], data[:,1], label='$C_2^{(0)}(Q)$', linestyle='solid')
plt.plot(data[:,0], data[:,2], label='$C_2^{(full)}(Q)$', linestyle='dashed')
plt.plot(data[:,0], data[:,3], label='$K_{Coul}(Q)$', linestyle='dotted')

# betaT results: columns 5 and 6 of coulcorrtest.out (Q and R are then in LCMS); betaT is the value set in coulcorrtest.cc
betaT = 0.9
if data.shape[1] > 4:
    plt.plot(data[:,0], data[:,4], label=r'$C_2^{{(full)}}(Q)$, $\beta_T={0}$'.format(betaT), linestyle='dashdot')
    plt.plot(data[:,0], data[:,5], label=r'$K_{{Coul}}(Q)$, $\beta_T={0}$'.format(betaT), linestyle=(0, (1, 3)))
plt.title(r'$\lambda={0}$, $R={1}$, $\alpha={2}$'.format(0.8, 5.3, 1.2))
plt.legend()
#plt.show()

# Set the x axis to start from 0
plt.xlim(0, None)

# Add an axis title for the x axis
plt.xlabel('Q [GeV/c]')

# Save the plot as a png file
plt.savefig('coulcorrtest.png')
