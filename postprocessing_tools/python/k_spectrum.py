################################################################################
################################################################################
####                                                                        ####
####  Compute the k spectrum from the field files                           ####
####                                                                        ####
####  Diego Gonzalez                                                        ####
####  February 2018                                                         ####
####                                                                        ####
################################################################################
################################################################################

from readhdf import DataSet, DataSetH5hut
import matplotlib.pyplot as plt
import numpy as np
import h5py
import sys

################################################################################
#---------- INPUT DATA --------------------------------------------------------
# Base name for the figure files
case = 'sm'
# Field to use for the analysis
Key = "Ey"
# Direction for the K spectrum
direction = "Y"

if (case == 'ref'):
  path = "/scratch/diego/ECSIM_CYL/MagneticMirror/Positrons04/MM_B_06_EC"
elif(case == 'th'):
  path = "/scratch/diego/ECSIM_CYL/MagneticMirror/Positrons04/MM_B_06_th1"
elif(case == 'sm'):
  path = "/scratch/diego/ECSIM_CYL/MagneticMirror/Positrons04/MM_B_06_sm"
h5hut = False
cStart   = 50000
cStep    = 2000
cEnd     = 60000
print(cStart)
print(cStep)
print(cEnd)

name = "test"
# Inital cycle, last cycle, and step between files

# Size of the domain used in the simulation
Lx  = 5.00
Ly  = 10.0
Lz  = 1.00

# Other simulation parameters
qom_ion = 1
d_ion = 1.0
d_ele = d_ion/np.sqrt(qom_ion)

# Scale of the plot:
# k: di, de
k_scale = "di" 

# Range of the visualization: [max, min]
range_k = []

# Save the plot as png
savepng = True

################################################################################
##    	MAIN
################################################################################

if (h5hut):
  dataSet = DataSetH5hut(path, name)
  Ex = dataSet.readField("Ex", cStart)
else:
  dataSet = DataSet(path)
  Ex = dataSet.readField("/fields/Ex", cStart)

n_sp0 = Ex.shape[0]
n_sp1 = Ex.shape[1]
n_sp2 = Ex.shape[2]
n_sp = 0

fig = plt.figure()
plt.title("Case: " + case + "  Direction:" + direction + "  Field:" + Key)

axFT = [] # Axes to do the FT
axSU = [] # Axes to sum over
dx = 0
label_x = ""
if (direction == "X"):
  n_sp = n_sp2
  dx = Lx/(n_sp-1)
  axFT = 2
  axSU = (0,1)
  label_x = r'$k_x$'
  spectrum = np.zeros(n_sp2)
elif (direction == "Y"):
  n_sp = n_sp1
  dx = Ly/(n_sp-1)
  axFT = 1
  axSU = (0,2)
  label_x = r'$k_y$'
  spectrum = np.zeros(n_sp1)
elif (direction == "Z"):
  n_sp = n_sp0
  dx = Lz/(n_sp-1)
  axFT = 0
  axSU = (1,2)
  label_x = r'$k_z$'
  spectrum = np.zeros(n_sp0)

K_max = np.pi/dx

if (k_scale == "de"):
  K_max = K_max*d_ele
  plt.xlabel(label_x + r' $d_{ele}$')
elif (k_scale == "di"):
  K_max = K_max*d_ion
  plt.xlabel(label_x + r' $d_{ion}$')
k_val = np.linspace(-K_max, K_max, spectrum.shape[0]);

print("Kmax = " + str(K_max))

# Read the data
samples =  0
for c in range(cStart,cEnd+1,cStep):
  print("Cycle: " + str(c))
  if (h5hut):
    values = dataSet.readField(Key,c)
  else:
    values = dataSet.readField("/fields/"+Key,c)
  ft = np.fft.fft(values, axis=axFT)
  fts = np.fft.fftshift(ft)
  spe = np.sum(np.abs(fts), axis=axSU)
  spectrum = spectrum + spe
  samples += 1
  plt.plot(k_val, np.log(spe),'--')

print samples
spectrum = spectrum/samples
 

#########################################################
# Plot
logSpec = np.log(spectrum)
plt.plot(k_val, logSpec,'k')

lMin = min(logSpec)
lMax = max(logSpec)
kk = np.linspace(1.1*lMin,1.1*lMax, 50)
#plt.plot(kk*0 + K_max/2, kk, 'k--')
#plt.plot(kk*0 + K_max/4, kk, 'k--')



fig.savefig("case_"+case+"_" + direction + "_" + Key + ".png", dpi=300)
plt.show()



