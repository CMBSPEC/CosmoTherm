####################################################################################
# This file creates data for evolution of fraction of collapsed matter in halos    #
# dFcoll/dz as a function of redshift z.                                           #
####################################################################################

import numpy as np
import scipy.special as sp
import scipy.optimize as opt
import matplotlib.pyplot as plt
#This requires colossus: https://bdiemer.bitbucket.io/colossus/
from colossus.cosmology import cosmology
from colossus.lss import peaks

####################################################################################
#                                 Setting cosmology                                #
####################################################################################

#Defining parameters for the cosmology model being used - Planck 18

T_CMB = 2.725   #CMB temperature in K
Yp = 0.245   #Helium mass fraction
N_eff = 3.046   #Effective number of relativistic species

Omega_M = 0.315   #Total matter density (CDM+Baryonic)
Omega_b = 0.049   #Baryon density
Omega_lambda = 0.685  #Lambda density
#NOTE: It is assumed here the curvature is flat

h100 = 0.674   #Reduced Hubble parameter H0/100

sigma_8 = 0.811   #Normalization of the power spectrum
n_s = 0.965   #The tilt of the primordial power spectrum

#Setting the above cosmology in Colossus
params = {'flat': True, 'Om0': Omega_M, 'Ob0': Omega_b, 'Ode0': Omega_lambda, 
          'H0': 100*h100, 'Tcmb0': T_CMB, 'Neff': N_eff, 'sigma8': sigma_8, 'ns': n_s}
cosmology.setCosmology('myCosmo', params)

####################################################################################
#                           Calculating collapse fraction                          #
####################################################################################

#Minimum virial temperature for star formation [K]
T_vir = 1e4
#Mean molecular weight of the matter in the halo
mu = 1.22

#Function to find fraction of matter in collapsed halos (Fcoll) with mass M > M_min
def Fcoll(z):
    M_min = 1e8 * 1/np.sqrt(Omega_M) * ((10)/(1+z) * (0.6/mu) * (T_vir)/(1.98*1e4))**(3/2)    #in units of M0/h100 (i.e., solar masses/h100)
    nu = peaks.peakHeight(M_min, z)
    return sp.erfc(nu/np.sqrt(2))

####################################################################################
#                               Calculating dFcoll/dz                              #
####################################################################################

dFcoll_dz_arr = []
z_arr = np.linspace(0,101,1010, endpoint=False)
for i in range(len(z_arr)):
    if(not i==0):
        dFcoll_dz = (Fcoll(z_arr[i])-Fcoll(z_arr[i-1]))/(z_arr[i]-z_arr[i-1])
        dFcoll_dz_arr.append(dFcoll_dz)
z_arr = z_arr[:-1]  #One less since i=0 was omitted.

####################################################################################
#                                Plotting dFcoll/dz                                #
####################################################################################

plt.plot(z_arr, dFcoll_dz_arr)
plt.show()

####################################################################################
#              Saving data in a file with columns: z and dFcoll/dz                 #
####################################################################################

arr_to_save = []
for i in range(len(z_arr)):
    #For z<25, have a finer redshift step
    if(z_arr[i]<25):
        arr_to_save.append([z_arr[i],dFcoll_dz_arr[i]])
    #For z>25, have a coarse redshift step
    else:
        if(z_arr[i]%1==0):
            arr_to_save.append([z_arr[i],dFcoll_dz_arr[i]])
            
np.savetxt("dFcoll_dz.dat",arr_to_save)
