# -*- coding: utf-8 -*-
"""
Created on Wed Jul  4 12:05:00 CEST 2018
@author: Diego Gonzalez

"""
import numpy as np
import os
import h5py
from scipy.interpolate import RegularGridInterpolator 

infile   = '/home/diego/Codes/ECsim/ecsim/Test/RESTART/test-Fields_000100.h5'
outfile  = '/home/diego/Codes/ECsim/ecsim/Test/RESTART/testHR-Fields_000100.h5'

TypeFile = "Node" # Node / Center

NCX = 100
NCY = 200
NCZ = 1

################################################################################
################################################################################
################################################################################

if (TypeFile == "Node"):
  NNX = NCX + 1
  NNY = NCY + 1
  NNZ = NCZ + 1
elif (TypeFile == "Center"):
  NNX = NCX
  NNY = NCY
  NNZ = NCZ

# Input file
fdin  = h5py.File(infile,'r')

# Output file
fdout = h5py.File(outfile,'w')

fields = fdin.get("/Step#0/Block/")


first = True
for f in fields:
  key = "/Step#0/Block/" + f + "/0" 
  d = fdin.get(key)[...]
  if (first):
    src_z = np.linspace(0, 1.0, d.shape[0])
    src_y = np.linspace(0, 1.0, d.shape[1])
    src_x = np.linspace(0, 1.0, d.shape[2])
    src_xv, src_yv, src_zv = np.meshgrid(src_z, src_y, src_x, indexing='ij')
    src_pnts = np.column_stack((src_xv.flatten(),src_yv.flatten(),src_zv.flatten()))
    
    tgt_z = np.linspace(0, 1.0, NNZ)
    tgt_y = np.linspace(0, 1.0, NNY)
    tgt_x = np.linspace(0, 1.0, NNX)
    tgt_xv, tgt_yv, tgt_zv = np.meshgrid(tgt_z, tgt_y, tgt_x, indexing='ij')
    tgt_pnts = np.column_stack((tgt_xv.flatten(),tgt_yv.flatten(),tgt_zv.flatten()))
    first = False
  my_interp = RegularGridInterpolator((src_z, src_y, src_x), d, method='linear', bounds_error=False, fill_value=None)
  d_new = my_interp(tgt_pnts)
  fdout.create_dataset(key,[NNZ, NNY, NNX],data=d_new)
  print key
  
grpout = fdout['/Step#0']
grpout.attrs['nspec'] = 1
grpout.attrs['nspart_0'] = n
fdin.close()
fdout.close()
   

