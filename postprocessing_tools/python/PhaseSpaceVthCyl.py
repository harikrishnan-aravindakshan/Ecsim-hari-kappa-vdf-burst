############################################################
############################################################
####
####  Phase space of the particles thermal velocity 
####  Cylindrical version.
####
####  Uses Hdf5 files
####
####  Diego Gonzalez
####  May 2018
####
############################################################
############################################################
import numpy as np
import scipy.signal
from scipy.ndimage import gaussian_filter
import h5py
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from readhdf import DataSet

############################################################
#  Input data
path = "/scratch/diego/homefolder/Papers/ECsim_Cyl/paper_ecsimcyl/Data/FreeExpansion"
Lx = 5.0
Ly = 10.0

cycle = 1000
comp = "mod"
results = 'FE_C_03'

EPS = 1e-16
############################################################
results = path + "/" + results
dataSet = DataSet(results)

f1, axes = plt.subplots(nrows=2, ncols=1, figsize=(5.5, 7))
#----------------------------------------------------------------
spec = '0'
r = dataSet.readPart('/particles/species_' + spec + '/x/',cycle)
z = dataSet.readPart('/particles/species_' + spec + '/y/',cycle)
t = dataSet.readPart('/particles/species_' + spec + '/z/',cycle)
u = dataSet.readPart('/particles/species_' + spec + '/u/',cycle)
v = dataSet.readPart('/particles/species_' + spec + '/v/',cycle)
w = dataSet.readPart('/particles/species_' + spec + '/w/',cycle)

ang_v = w
rad_r = np.sqrt(r*r + (z-Ly/2)*(z-Ly/2))
ang = np.arctan2((z-Ly), r)
rad_v = u*np.cos(ang) + v*np.sin(ang)

if (comp == "rad"):
  vel = rad_v
  Vmax = 0.20
elif (comp == "ang"):
  vel = ang_v
  Vmax = 0.20
else :
  vel = np.sqrt(u*u + v*v + w*w)
  Vmax = 0.20

bins = [50,100]
dx = 2*Vmax/bins[0]
dy = Lx/bins[1]

his = np.zeros(bins)

for i in range(rad_r.shape[0]):
  if (comp == 'mod'):
    ind1 = int((vel[i])/dx)
  else:
    ind1 = int((vel[i]+Vmax)/dx)
  ind2 = int(rad_r[i]/dy)
  if (ind1 >= 0 and ind1 < bins[0] and ind2 >= 0 and ind2 < bins[1]):
    his[ind1][ind2] += 1

n  = np.sum(his)
vol = np.zeros(bins[1])
for i in range(vol.shape[0]):
  vol[i] = np.power(dy*(i+0.5),2)

for i in range(his.shape[0]):
  his[i][:] /= n*vol

his = his[::-1,:]

his = np.log(his + EPS)
kk = his[:,5:]
colmax = max(kk.flatten())
colmin = colmax-4

if (comp == 'mod'):
  axes[0].imshow(his, cmap='nipy_spectral', extent=[0, Lx, 0, Vmax], aspect=10, vmin=colmin, vmax=colmax)
else:
  axes[0].imshow(his, cmap='nipy_spectral', extent=[0, Lx, -Vmax, Vmax], aspect=5, vmin=colmin, vmax=colmax)

#----------------------------------------------------------------
spec = '1'
r = dataSet.readPart('/particles/species_' + spec + '/x/',cycle)
z = dataSet.readPart('/particles/species_' + spec + '/y/',cycle)
t = dataSet.readPart('/particles/species_' + spec + '/z/',cycle)
u = dataSet.readPart('/particles/species_' + spec + '/u/',cycle)
v = dataSet.readPart('/particles/species_' + spec + '/v/',cycle)
w = dataSet.readPart('/particles/species_' + spec + '/w/',cycle)
q = dataSet.readPart('/particles/species_' + spec + '/q/',cycle)

ang_v = w
rad_r = np.sqrt(r*r + (z-Ly/2)*(z-Ly/2))
ang = np.arctan2(z, r)
rad_v = u*np.cos(ang) + v*np.sin(ang)

if (comp == "rad"):
  vel = rad_v
  Vmax = 0.20
elif (comp == "ang"):
  vel = ang_v
  Vmax = 0.20
else :
  vel = np.sqrt(u*u + v*v + w*w)
  Vmax = 0.05

bins = [50,100]
dx = 2*Vmax/bins[0]
dy = Lx/bins[1]

his = np.zeros(bins)


for i in range(rad_r.shape[0]):
  if (comp == 'mod'):
    ind1 = int((vel[i])/dx)
  else:
    ind1 = int((vel[i]+Vmax)/dx)
  ind2 = int(rad_r[i]/dy)
  if (ind1 >= 0 and ind1 < bins[0] and ind2 >= 0 and ind2 < bins[1]):
    his[ind1][ind2] += q[i]

n  = np.sum(his)
vol = np.zeros(bins[1])
for i in range(vol.shape[0]):
  vol[i] = np.power(dy*(i+0.5),2)

for i in range(his.shape[0]):
  his[i][:] /= n*vol

his = his[::-1,:]

his = np.log(his + EPS)
kk = his[:,5:]
colmax = max(kk.flatten())
colmin = colmax-4

if (comp == 'mod'):
  im = axes[1].imshow(his, cmap='nipy_spectral', extent=[0, Lx, 0, Vmax], aspect=40, vmin=colmin, vmax=colmax)
else:
  im = axes[1].imshow(his, cmap='nipy_spectral', extent=[0, Lx, -Vmax, Vmax], aspect=5, vmin=colmin, vmax=colmax)

axes[0].set_xlabel(r'radial direction ($d_i$)')
axes[1].set_xlabel(r'radial direction ($d_i$)')
if (comp == "rad"):
  axes[0].set_ylabel(r'$v_{radial}$')
  axes[1].set_ylabel(r'$v_{radial}$')
elif (comp == "ang"):
  axes[0].set_ylabel(r'$v_{angular}$')
  axes[1].set_ylabel(r'$v_{angular}$')
else:
  axes[0].set_ylabel(r'$v$')
  axes[1].set_ylabel(r'$v$')
axes[0].set_title('Electrons')
axes[1].set_title('Ions')

f1.subplots_adjust(bottom=0.25)
cbar_ax = f1.add_axes([0.20, 0.075, 0.60, 0.05])
f1.colorbar(im, cax=cbar_ax, orientation="horizontal")
#f1.colorbar(im, cax=cbar_ax, orientation="horizontal", ticks=[colorscale[0], 0.05,0.1,0.15, colorscale[1]])

f1.savefig("phaseSpace_"+ comp + "_" +str(cycle)+".png", dpi=300)
plt.show()
