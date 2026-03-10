################################################################################
################################################################################
####                                                                        ####
####  Compute the electrostatic potentatial from the field files (H5hut)    ####
####                                                                        ####
####  Diego Gonzalez                                                        ####
####  July 2018                                                             ####
####                                                                        ####
####------------------------------------------------------------------------####
####  USAGE:                                                                ####
####    Set the name of the results (filename)                              ####
####    Set the size of the domain used in the simulation                   ####
####    Execute the script                                                  ####
####                                                                        ####
################################################################################
################################################################################

import matplotlib.pyplot as plt
import numpy as np
import h5py
import sys
from scipy.ndimage import gaussian_filter

# Set the basename, range and final filename
def readField(field, file):
	key = 'Step#0/Block/'+ field + '/0'
	data  = file.get(key)[...]
	return data

################################################################################
#---------- INPUT DATA --------------------------------------------------------

# Name of the files (without -Fields_######.h5)
folder = "data"
name = "PF4"
# Inital cycle, last cycle, and step between files
cStart   = 220000
cEnd     = 220001
cStep    = 50 
# Size of the domain used in the simulation
Lx  = 2*np.pi
Ly  = 2*np.pi
Lz  = 1.00

#Smoothing ( 0 -> off)
smooth = 1

# Y range (auto-> range_phi = [] )
range_phi = [-0.001, 0.005]

# Show resut
showimg = True  

# Save result
saveres = False
outfolder = "output"

DEBUG = False
################################################################################
##    	MAIN
################################################################################


for c in range(cStart,cEnd+1,cStep):
  filename = folder + "/" + name + "-Fields_%06d.h5" % (c)
  print(filename)
  fileIn   = h5py.File(filename)
  Ex = readField("Ex",fileIn)
  Ey = readField("Ey",fileIn)
  Ez = readField("Ez",fileIn)

  n_sp0 = Ex.shape[0]
  Ex = np.sum(Ex, axis=0)/n_sp0
  Ey = np.sum(Ey, axis=0)/n_sp0

  dx = Lx/(Ex.shape[1]-1);
  dy = Ly/(Ex.shape[0]-1);

  if (DEBUG):
    phi_ref = np.zeros(Ex.shape)
    for i in range(Ex.shape[0]):
      for j in range(Ex.shape[1]):
        #Ex[i,j] = np.cos(j*dx)
        #Ey[i,j] = np.cos(i*dy)
        #phi_ref[i,j] = -np.sin(i*dy) - np.sin(j*dx)
    
        Ex[i,j] = 2*np.cos(2*j*dx + i*dy)
        Ey[i,j] = np.cos(2*j*dx + i*dy)
        phi_ref[i,j] = -np.sin(2*j*dx + i*dy)
    
        #Ex[i,j] = -np.cos(j*dx)*np.cos(i*dy)
        #Ey[i,j] =  np.sin(j*dx)*np.sin(i*dy)
        #phi_ref[i,j] =  np.sin(j*dx)*np.cos(i*dy)
  
  phi_x = -dx*np.cumsum(Ex, axis=1)
  phi_y = -dy*np.cumsum(Ey, axis=0)

  d_phi_x = np.zeros(phi_x.shape)
  for i in range(1,phi_x.shape[0]-1):
    d_phi_x[i,:] = (phi_x[i+1,:] - phi_x[i-1,:])/(2*dy)
  
  fy = dy*np.cumsum(d_phi_x, axis=0) - phi_y
  phi = phi_x - fy 

  if (smooth > 0):
    phi = gaussian_filter(phi, smooth, mode='reflect')

  f0 = plt.figure()
  cax = plt.imshow(phi, cmap='nipy_spectral', interpolation='nearest', extent = [0, Lx, 0, Ly], aspect="auto")
  plt.title('Electrostatic potential')
  plt.xlabel('x')
  plt.ylabel('y')

  if (len(range_phi) > 0):
    f0.colorbar(cax, ticks=[range_phi[0], 0, range_phi[1]], orientation='horizontal')
    plt.clim(range_phi)
  else:
    vMax = np.max(phi)
    vMin = np.min(phi)
    f0.colorbar(cax, ticks= [vMin, vMax], orientation='horizontal')
    plt.clim([vMin, vMax])
  plt.tight_layout()
    

  if (DEBUG):
    f0_r = plt.figure()
    cax = plt.imshow(phi_ref, cmap='nipy_spectral', interpolation='nearest', extent = [0, Lx, 0, Ly], aspect="auto")
    plt.title('Electrostatic potential: reference')
    plt.xlabel('x')
    plt.ylabel('y')

    if (len(range_phi) > 0):
      f0_r.colorbar(cax, ticks=[range_phi[0], 0, range_phi[1]], orientation='horizontal')
      plt.clim(range_phi)
    else:
      vMax = np.max(phi_ref)
      vMin = np.min(phi_ref)
      f0_r.colorbar(cax, ticks= [vMin, vMax], orientation='horizontal')
      plt.clim([vMin, vMax])
    plt.tight_layout()

  if (DEBUG==False):
    resname = "_ESpot_%06d" % c
    ##plt.savefig(outfolder + "/" +  name + resname + ".png", format='png', dpi=300)
  if (showimg):
    plt.show()
  
