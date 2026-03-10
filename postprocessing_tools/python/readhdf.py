##################################################################
##################################################################
####
#### Read HDF results from iPic3D/ECsim
####
#### Diego Gonzalez
#### February 2018
####
##################################################################
####
#### Usage:
####
####   -HDF5 files
####     dataset = DataSet("folder_with_results")
####     Ex   = dataset.readField('/fields/Ex/', cycle)
####     Jx_0 = dataset.readField('/moments/species_1/Jx/', cycle)
####     q_0  = dataset.readPart('/particles/species_0/q', cycle)
####
####   -H5hut files
####     dataset = DataSetH5hut("folder_with_results")
####     Ex   = dataset.readField('Ex', cycle)
####     Jx_0 = dataset.readField('Jx', cycle)
####     q_0  = dataset.readPart('q_0', cycle)
####
##################################################################
##################################################################
import numpy as np
import h5py
import matplotlib.pyplot as plt

def printVar(name,var):
  print(name + " = " + str(var))

class DataSet:

  def __init__(self, results):
    self.results = results
    self.filename = results + '/settings.hdf'
    fd = h5py.File(self.filename,"r")
    self.Lx = fd.get('/collective/Lx')[0]
    self.Ly = fd.get('/collective/Ly')[0]
    self.Lz = fd.get('/collective/Lz')[0]
    self.Nxc = fd.get('/collective/Nxc')[0]
    self.Nyc = fd.get('/collective/Nyc')[0]
    self.Nzc = fd.get('/collective/Nzc')[0]
    self.Nxn = self.Nxc+1
    self.Nyn = self.Nyc+1
    self.Nzn = self.Nzc+1
    self.Nprocs = fd.get('/topology/Nprocs')[0]
    self.XLEN = fd.get('/topology/XLEN')[0]
    self.YLEN = fd.get('/topology/YLEN')[0]
    self.ZLEN = fd.get('/topology/ZLEN')[0]
    fd.close()

    self.nxc = self.Nxc/self.XLEN
    self.nyc = self.Nyc/self.YLEN
    self.nzc = self.Nzc/self.ZLEN
    self.nxn = self.nxc+1
    self.nyn = self.nyc+1
    self.nzn = self.nzc+1
  


  def readField(self,key, cycle):
    data_g = np.empty([self.Nxn, self.Nyn, self.Nzn])
    for p in range(self.Nprocs):
      filename = self.results + '/proc' + str(p) + '.hdf'
      fd = h5py.File(filename,"r")
      procCoord = fd.get('/topology/cartesian_coord')[...]
      Key = key + "/cycle_" + str(int(cycle))
      data = fd.get(Key)[...]
      fd.close()
      i0 = procCoord[0]*self.nxc
      j0 = procCoord[1]*self.nyc
      k0 = procCoord[2]*self.nzc
      for i in range(0,self.nxn):
        for j in range(0,self.nyn):
          for k in range(0,self.nzn):
            data_g[i0+i][j0+j][k0+k] = data[i][j][k]
    return data_g.T

  def readPart(self,key, cycle):
    data_g = np.empty(0)
    for p in range(self.Nprocs):
      filename = self.results + '/proc' + str(p) + '.hdf'
      fd = h5py.File(filename,"r")
      Key = key + "/cycle_" + str(cycle)
      data = fd.get(Key)[...] 
      data_g = np.concatenate([data_g, data])
      fd.close()
    
    return data_g


class DataSetH5hut:
  def __init__(self, path_, name_):
    self.path = path_
    self.name = name_
    self.base = self.path + "/" + self.name

  def readField(self, field, cycle):
    filename = self.base + "-Fields_%06d.h5" % (cycle)
    fileIn   = h5py.File(filename,"r")
    data = fileIn.get('Step#0/Block/'+ field + '/0')[...];
    fileIn.close()
    return data;

  def readPart(self, field, cycle):
    filename = self.base + "-Partcl_%06d.h5" % (cycle)
    fileIn   = h5py.File(filename,"r")
    key = 'Step#0/'+ field
    data = fileIn.get(key)[...];
    fileIn.close()
    return data;
