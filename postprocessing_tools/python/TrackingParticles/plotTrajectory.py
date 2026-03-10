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
####  September 2017                                                        ####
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
basename = 'pr6_g3_Q1_sc_rep/TwoCoils2D_Test-Partcl'
fieldsfile = 'pr6_g3_Q1_sc_rep/TwoCoils2D-Fields_040001.h5'
Idsfile = 'particlesID.csv'
cStart = 40005     # First file 
cEnd   = 58000 # Last file
cStep  = 100     # Step between files
spec   = 1     # Index of the specie to plot

################################################################################

fileF  = h5py.File(fieldsfile, driver='core')
#Bx     = fileF.get('Step#0/Block/Bx/0')
#By     = fileF.get('Step#0/Block/By/0')
#Bz     = fileF.get('Step#0/Block/Bz/0')
#Bx_ext = fileF.get('Step#0/Block/Bx_ext/0')
#By_ext = fileF.get('Step#0/Block/By_ext/0')
#Bz_ext = fileF.get('Step#0/Block/Bz_ext/0')
rho_e     = fileF.get('Step#0/Block/rho_0/0')
rho_i     = fileF.get('Step#0/Block/rho_1/0')

ymin = 2.0
ymax = 48.0
xmax = 22.0

fig = plt.figure()
ax = fig.add_subplot(111)
ax.set_xlim([0, 25])
ax.set_ylim([0, 50])
ax.set_aspect('equal')
x = np.linspace(0, 25, rho_e.shape[2])
y = np.linspace(0, 50, rho_e.shape[1])
heatmap = ax.pcolormesh(x,y,rho_i[1], cmap='gray', vmin=0, vmax=0.2)
#cbar = plt.colorbar(heatmap)

csvfd = open(Idsfile, 'rb')
reader = csv.reader(csvfd)
for row in reader:
	print row[0], row[1]

	hisX = []
	hisY = []
	hisZ = []
	tagR   = int(row[0])     # tagR: rank where it was born)
	tagP   = int(row[1])     # tagP: particle tag

	ind = 0
	for i in range(cStart,cEnd,cStep):
		filename = "%s_%06d.h5" % (basename, i)
		keytagR = "Step#0/tagR_%d" % spec
		keytagP = "Step#0/tagP_%d" % spec
		keyX = "Step#0/x_%d" % spec
		keyY = "Step#0/y_%d" % spec
		keyZ = "Step#0/z_%d" % spec
		#print filename
	
		file  = h5py.File(filename, driver='core')
		X = file.get(keyX)
		Y = file.get(keyY)
		Z = file.get(keyZ)
		aTagR = file.get(keytagR)[()]
		aTagP = file.get(keytagP)[()]
		for p in range(X.shape[0]):
			exit = False
			if (aTagR[p] == tagR and aTagP[p] == tagP):
				hisX.append(X[p])
				hisY.append(Y[p])
				hisZ.append(Z[p])
				if (Y[p] < ymin or Y[p] > ymax or X[p] > xmax):
					exit = True
				break
  	
		if (exit == True):
			break
	
	#ax = fig.add_subplot(111,projection='3d')
	#ax.plot(hisX,hisY,hisZ,'b-')
	#ax.plot(hisX, hisY, hisZ, 'b.')
	ax.plot(hisX,hisY)
plt.show()

		
