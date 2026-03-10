################################################################################
################################################################################
#####                                                                      #####
#####  Velicity distribution from particles file                           #####
#####                                                                      #####
################################################################################
################################################################################
import numpy as np
import h5py
import matplotlib.ticker as mtick
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D
import sys
import random as rnd

from readhdf import DataSetH5hut

##############################################################################
###
###  MAIN
###

################################################################################

species = '0'

qom = -40
Lx = 40.0
Ly = 30.0
Lz = 1.0
nbins = 200

xC = Lx/2.0
yC = Ly/2.0
zC = Lz/2.0

xmin = 0
xmax = Lx
ymin = 0 
ymax = Ly

if (species == '0'):
  vmax = np.sqrt(-qom)*0.03
else:
  vmax = 0.03

list_cases = ["/home/diego/Codes/ECsim/ecsim/Test/Restart/"]

#plt.set_xlabel("v")

#---------------------------------------------------------------
for case in list_cases:
  print case
  dataSet = DataSetH5hut(case, "PF4")
  cycle = 0   
  uE = dataSet.readPart('u_'+species,cycle)
  vE = dataSet.readPart('v_'+species,cycle)
  wE = dataSet.readPart('w_'+species,cycle)
  xE = dataSet.readPart('x_'+species,cycle)
  yE = dataSet.readPart('y_'+species,cycle)
  qE = dataSet.readPart('q_'+species,cycle)
  n = len(uE)
  print("Number of particles: " + str(n))
  
  f1 = plt.figure()
  plt.xlabel('v/c')
  plt.ylabel('P(v)')
  
  u = []
  v = []
  w = []
  x = []
  y = []
  z = []
  q = []
  for i in range(len(uE)):
    if (xE[i] > xmin and xE[i] < xmax and yE[i] > ymin and yE[i] < ymax):
      u.append(uE[i])
      v.append(vE[i])
      w.append(wE[i])
      x.append(xE[i])
      y.append(yE[i])
      q.append(qE[i])

  theta = 2*np.pi*np.random.rand(len(u))
  X3d =  np.cos(theta)*x
  Y3d = y
  Z3d = -np.sin(theta)*x
  U3d =  np.cos(theta)*u + np.sin(theta)*w
  V3d = v
  W3d = -np.sin(theta)*u + np.cos(theta)*w

  
  n = len(u)
  print("After filter: number of particles: " + str(n))
  hisU = np.histogram(U3d, bins=nbins, range=(-vmax,vmax), normed=True, weights=q, density=None)
  hisV = np.histogram(V3d, bins=nbins, range=(-vmax,vmax), normed=True, weights=q, density=None)
  hisW = np.histogram(W3d, bins=nbins, range=(-vmax,vmax), normed=True, weights=q, density=None)
  plt.plot(hisU[1][1:], hisU[0], '-r', label = 'v_x')
  plt.plot(hisV[1][1:], hisV[0], '-b', label = 'v_y')
  plt.plot(hisW[1][1:], hisW[0], '-g', label = 'v_z')
  
  f1.tight_layout()
  plt.legend();
  fname = case + "_hisvel_axis" + species + ".png"
  f1.savefig(fname, dpi=300)
  #plt.show()
