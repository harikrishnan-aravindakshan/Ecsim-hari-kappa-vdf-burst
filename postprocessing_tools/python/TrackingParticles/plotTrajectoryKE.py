################################################################################
################################################################################
####                                                                        ####
####  Tool to visualize the particles trajectories (h5hut)                  ####
####                                                                        ####
####  WARNING: only works with files in H5hut format generated after        #### 
####  This routine assume that the particles are always in the same order   ####
####  27th of Septemebr of 2017                                             ####
####                                                                        ####
####  Diego Gonzalez                                                        ####
####  October 2017                                                          ####
####                                                                        ####
################################################################################
################################################################################
import numpy as np
import h5py
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D
import csv

################################################################################
# Input data
#basename = 'pr6_g3_Q1_sc_rep/TwoCoils2D_Test-Partcl'
#fieldsfile = 'pr6_g3_Q1_sc_rep/TwoCoils2D-Fields_040001.h5'
basename = 'pr2_g3_Q1_sc_rep/TwoCoils2D_Test-Partcl'
fieldsfile = 'pr2_g3_Q1_sc_rep/TwoCoils2D-Fields_040001.h5'
Idsfile = 'particlesID.csv'
cStart = 40005     # First file 
cEnd   = 60000 # Last file
cStep  = 10    # Step between files
spec   = 1     # Index of the specie to plot

################################################################################

fileF  = h5py.File(fieldsfile, driver='core')
rho_e     = fileF.get('Step#0/Block/rho_0/0')
rho_i     = fileF.get('Step#0/Block/rho_1/0')
ymin = 2.0
ymax = 48.0
xmax = 22.0
#qom =  -40 
qom =   2.5
tagR   = 1
tagP   = 510
dt = 0.5


fig = plt.figure()
ax = fig.add_subplot(111)
ax.set_xlim([0, 25])
ax.set_ylim([0, 50])
ax.set_aspect('equal')
x = np.linspace(0, 25, rho_e.shape[2])
y = np.linspace(0, 50, rho_e.shape[1])
heatmap = ax.pcolormesh(x,y,-1*rho_e[1], cmap='gray', vmin=0, vmax=0.1)
#cbar = plt.colorbar(heatmap)

hisX = []
hisY = []
hisZ = []
hisU = []
hisV = []
hisW = []
hisK = []
hist = []

ind = 0
for i in range(cStart,cEnd,cStep):
	filename = "%s_%06d.h5" % (basename, i)
	keytagR = "Step#0/tagR_%d" % spec
	keytagP = "Step#0/tagP_%d" % spec
	keyX = "Step#0/x_%d" % spec
	keyY = "Step#0/y_%d" % spec
	keyZ = "Step#0/z_%d" % spec
	keyU = "Step#0/u_%d" % spec
	keyV = "Step#0/v_%d" % spec
	keyW = "Step#0/w_%d" % spec
	keyQ = "Step#0/q_%d" % spec
	#print filename

	file  = h5py.File(filename, driver='core')
	X = file.get(keyX)
	Y = file.get(keyY)
	Z = file.get(keyZ)
	U = file.get(keyU)
	V = file.get(keyV)
	W = file.get(keyW)
	Q = file.get(keyQ)
	aTagR = file.get(keytagR)[()]
	aTagP = file.get(keytagP)[()]
	for p in range(X.shape[0]):
		exit = False
		if (aTagR[p] == tagR and aTagP[p] == tagP):
			u = U[p]
			v = V[p]
			w = W[p]
			hisX.append(X[p])
			hisY.append(Y[p])
			hisZ.append(Z[p])
			hisU.append(u)
			hisV.append(v)
			hisW.append(w)
			k = 0.5*(Q[p]/qom)*(u*u + v*v + w*w)
			hisK.append(k)
			hist.append((i-cStart)*dt)
			if (Y[p] < ymin or Y[p] > ymax or X[p] > xmax):
				exit = True
			break
	
	if (exit == True):
		break

#ax = fig.add_subplot(111,projection='3d')
#ax.plot(hisX,hisY,hisZ,'b-')
#ax.plot(hisX, hisY, hisZ, 'b.')

np = len(hisX)
dst = np/100
dotsX = hisX[0:np:dst]
dotsY = hisY[0:np:dst]

dotsT = hist[0:np:dst]
dotsK = hisK[0:np:dst]

ax.scatter(hisX,hisY,c=hist, marker='.',s=100.0 )

fig = plt.figure()
plt.plot(hist, hisK, 'k-')
plt.scatter(hist, hisK,c=hist, s=200.0, marker='.')

plt.show()

		
