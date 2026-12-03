# # Proofs and maths for stresses extracted from jcpds calculations.

# For continuous peak fit. 


import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import uncertainties.unumpy as unp
from  uncertainties import ufloat

# %% check stress is correct from jcpdc functions. 

"""
Q is related to the differential stess ($\sigma_d$) and the shear modulus (G) (e.g. Singh et al 1998, Eq4; Li et al 2004, J. Appl. Phys, Eq.6)
The relatinship in both references above rearrange to give:
    \sigma_d = dim * Q * (2*G) 
where dim is the dimensionality of the system (dim= 2 or 3). 
Formally each term (apart from dim) is dependent on the hkl but for testing purposeses the hkl dependece can be ignored.
"""
from cpf.output_formatters import jcpds

def stress_to_strain(jcpds_object, pressure, temperature, stress, orientation, dimensionality=3, compression="CompressionPositive"):
    """
    Calculate strains from pressure, stress and elastic moduli.
    Then fit and get the same number back. 
    
    """
    
    if compression=="CompressionPositive":
        scl = 1
    else:
        scl = -1
        
    g0t = jcpds_object.g0 + jcpds_object.dg0dt * (temperature - 298.)
    g0pt = jcpds_object.g0p0 + jcpds_object.dg0pdt * (temperature - 298.)
    G = g0t + g0pt * (pressure)

    # jcpds_object.compute_volume(pressure=pressure, temperature=temperature)  
    jcpds_object.compute_d(pressure=pressure, temperature=temperature)    

    for refl in jcpds_object.reflections:
        refl.orientationobs = orientation
        
        #FIXME -- change this to take stress and calculate differential from it
        
        #after Singh et al 1998, Eq4
        Q = stress /dimensionality / (G*2)
        
        d = refl.d
        dmin = d*(1 + scl * (1-dimensionality * 1) *Q) #cos^2(0) = 1
        dmax = d*(1 + scl * (1-dimensionality * 0) *Q) #cos^2(90) = 1
        
        differential = (d-dmin) / (dimensionality-1) * dimensionality
        # differential2 = dmax-dmin
        refl.differentialobs = differential
        
    return jcpds_object


# test once
if 0:
    jcpds_file="../../Example2-MgO/MgO_ICSD.jcpds"
    
    jcpds_obj = jcpds.jcpds()
    jcpds_obj.load_jcpds(jcpds_file)
    
    
    pressure = 10
    temperature = 298
    stress = 1
    orientation = 0


    jcpds_obj.compute_v0()
    # these next two lines should give the same answers.
    # jcpds_obj.compute_volume(pressure=pressure, temperature=temperature)
    jcpds_obj = stress_to_strain(jcpds_obj, pressure=pressure, temperature=temperature, stress=stress, orientation=orientation)    
    jcpds_obj.compute_stress_per_hkl()
    
    # jcpds_obj.compute_d(pressure=pressure, temperature=temperature)
    jcpds_obj = stress_to_strain(jcpds_obj, pressure=pressure, temperature=temperature, stress=stress, orientation=orientation)    
    jcpds_obj.compute_stress_per_hkl()



# %% setup multiple values tests
num_samples = 200
# 
# geometries = cftc._sample_geometries(as_list=False)
# strains = ["CompressionPositive", "ExtensionPositive"]
# num_samples = 1000
pressure_range = [0,40]
temperature_range = [298,2980]
stress_range = [-5,5]
orientation_range = [0,180]


# %% test p_in = P+out at all tempertures; no stress; thermal expansion; temperture derivaties to EoS
test = 0
if 1:
    titles = f"TEST {test}: 0 pressure; variable T; T derives to EoS; thermal expansion; no stresses"
    print(titles)
    # solve for multiple instances -- then plot them all. 
    pressures      = np.zeros([num_samples])
    tempaeratures  = np.random.uniform(low=temperature_range[0], high=temperature_range[1], size= num_samples)  
    stresses       = np.zeros([num_samples])
    orientations   = np.random.uniform(low=orientation_range[0], high=orientation_range[1], size= num_samples) 
        
    input_as_dict = {"pressures": pressures,
                     "temperatures": tempaeratures,
                     "stresses": stresses,
                     "orientations": orientations,
                    }
            
    jcpds_file="../../Example2-MgO/MgO_ICSD.jcpds"
        
    jcpds_obj = jcpds.jcpds()
    jcpds_obj.load_jcpds(jcpds_file)
    
    for j in range(len(jcpds_obj.reflections)):
        if j != 0:
            jcpds_obj.remove_reflection(-1)
        
    # jcpds_obj.g0p=0
    # jcpds_obj.g0p0=0
    # jcpds_obj.k0p=0
    # jcpds_obj.k0p0=0
    # jcpds_obj.dk0dt = 0
    # jcpds_obj.dk0pdt = 0
    # jcpds_obj.dg0dt = 0
    # jcpds_obj.dg0pdt = 0
    # from uncertainties import ufloat
    # jcpds_obj.alpha_t0 = ufloat(0.,1E-10)  # alphat at 298K
    # jcpds_obj.d_alpha_dt = ufloat(0.,1E-10)
    
    jcpds_obj.compute_v0()
    
    all_recovered = []
    for i in range(num_samples):
        # jcpds_obj.compute_volume(pressure=input_as_dict["pressures"][i], temperature=input_as_dict["temperatures"][i])
        # set up jcpds object
        
        jcpds_obj = stress_to_strain(jcpds_obj, 
                                     pressure=input_as_dict["pressures"][i], 
                                     temperature=input_as_dict["temperatures"][i], 
                                     stress=input_as_dict["stresses"][i], 
                                     orientation=input_as_dict["orientations"][i])    
        jcpds_obj.compute_volume()
        # try to get back the same numbers
        jcpds_obj.compute_stress_per_hkl()
        recovered = {"pressure": jcpds_obj.pressure.nominal_value,
                     "pressure_err": jcpds_obj.pressure.std_dev,
                     "mod_pressure": unp.nominal_values(jcpds_obj.mod_pressure),
                     "temperature": jcpds_obj.temperature,
                     "stress":jcpds_obj.compute_stress_per_hkl()[0].nominal_value,
                     "stress_err":jcpds_obj.compute_stress_per_hkl()[0].std_dev}    
        all_recovered.append(recovered)
    all_recovered = pd.DataFrame(all_recovered)
            
    # plot stresses
    plots = {"pressure": {"given": "pressures",
                     "calc": "pressure",
                    "colours": "temperatures"},
             "temperature": {"given": "temperatures",
                              "calc": "temperature",
                             "colours": "pressures"},
             "stresses": {"given": "stresses",
                     "calc": "stress",
                    "colours": "pressures"},
            }
    
    
    fig, ax = plt.subplots(1,len(plots),figsize=(12, 8))
    try: 
        len(ax)
    except:
        ax = [ax]
    for pp in range(len(plots.keys())):
        p = list(plots.keys())[pp]
        ax[pp].set_title(p)
        
        if 0:
            plot_x = input_as_dict[plots[p]["given"]]
            plot_y = all_recovered[plots[p]["calc"]]
            ax[pp].plot([np.min(plot_x),np.max(plot_x) ], [np.min(plot_x),np.max(plot_x) ], 'k:')
            
            ax[pp].set_xlabel(f"input: {plots[p]['given']}")
            ax[pp].set_ylabel(f"output: {plots[p]["calc"]}")
        else:
            plot_x = input_as_dict[plots[p]["given"]]
            plot_y = all_recovered[plots[p]["calc"]] - plot_x
            ax[pp].plot([np.min(plot_x),np.max(plot_x) ], [0,0], 'k:')
            ax[pp].set_xlabel(f"input: {plots[p]['given']}")
            ax[pp].set_ylabel(f"delta output: {plots[p]["calc"]}")
        
        if "colours" in list(plots[p].keys()):
            try:
                plot_c = input_as_dict[plots[p]["colours"]]
            except:
                plot_c = all_recovered[plots[p]["colours"]]
                
        if "colours" in list(plots[p].keys()):
            plttd = ax[pp].scatter(plot_x, plot_y, s=2, c = plot_c, cmap="jet")
            cbar = plt.colorbar(plttd, shrink=0.6, location='bottom')
            cbar.set_label(plots[p]["colours"])
        else:
            plttd = ax[pp].scatter(plot_x, plot_y, s=2)
    
        plt.suptitle(titles)


# %% test p_in = P+out at contant temperture; no stress; no thermal expansion; no temperture derivaties to EoS
test += 1
if 1:
    titles = f"TEST {test}: constant T; no T derives to EoS; no thermal expansion; no stresses"
    print(titles)
    
    # solve for multiple instances -- then plot them all. 
    pressures      = np.random.uniform(low=pressure_range[0], high=pressure_range[1], size= num_samples)
    tempaeratures  = np.ones([num_samples]) * 298 #   random.uniform(low=temperature_range[0], high=temperature_range[0], size= num_samples)  
    stresses       = np.zeros([num_samples])
    orientations   = np.random.uniform(low=orientation_range[0], high=orientation_range[1], size= num_samples) 
        
    input_as_dict = {"pressures": pressures,
                     "temperatures": tempaeratures,
                     "stresses": stresses,
                     "orientations": orientations,
                    }
            
    jcpds_file="../../Example2-MgO/MgO_ICSD.jcpds"
        
    jcpds_obj = jcpds.jcpds()
    jcpds_obj.load_jcpds(jcpds_file)
    
    for j in range(len(jcpds_obj.reflections)):
        if j != 0:
            jcpds_obj.remove_reflection(-1)
        
    # jcpds_obj.g0p=0
    # jcpds_obj.g0p0=0
    # jcpds_obj.k0p=0
    # jcpds_obj.k0p0=0
    jcpds_obj.dk0dt = 0
    jcpds_obj.dk0pdt = 0
    jcpds_obj.dg0dt = 0
    jcpds_obj.dg0pdt = 0
    # from uncertainties import ufloat
    jcpds_obj.alpha_t0 = ufloat(0.,1E-10)  # alphat at 298K
    jcpds_obj.d_alpha_dt = ufloat(0.,1E-10)
    
    jcpds_obj.compute_v0()
    
    all_recovered = []
    for i in range(num_samples):
        # jcpds_obj.compute_volume(pressure=input_as_dict["pressures"][i], temperature=input_as_dict["temperatures"][i])
        # set up jcpds object
        
        jcpds_obj = stress_to_strain(jcpds_obj, 
                                     pressure=input_as_dict["pressures"][i], 
                                     temperature=input_as_dict["temperatures"][i], 
                                     stress=input_as_dict["stresses"][i], 
                                     orientation=input_as_dict["orientations"][i])    
        jcpds_obj.compute_volume()
        # try to get back the same numbers
        jcpds_obj.compute_stress_per_hkl()
        recovered = {"pressure": jcpds_obj.pressure.nominal_value,
                     "pressure_err": jcpds_obj.pressure.std_dev,
                     "mod_pressure": unp.nominal_values(jcpds_obj.mod_pressure),
                     "temperature": jcpds_obj.temperature,
                     "stress":jcpds_obj.compute_stress_per_hkl()[0].nominal_value,
                     "stress_err":jcpds_obj.compute_stress_per_hkl()[0].std_dev}    
        all_recovered.append(recovered)
    all_recovered = pd.DataFrame(all_recovered)
            
    # plot stresses
    plots = {"pressure": {"given": "pressures",
                     "calc": "pressure",
                    "colours": "temperatures"},
             "temperature": {"given": "temperatures",
                              "calc": "temperature",
                             "colours": "pressures"},
             "stresses": {"given": "stresses",
                     "calc": "stress",
                    "colours": "pressures"},
            }
    
    
    fig, ax = plt.subplots(1,len(plots),figsize=(12, 8))
    try: 
        len(ax)
    except:
        ax = [ax]
    for pp in range(len(plots.keys())):
        p = list(plots.keys())[pp]
        ax[pp].set_title(p)
        
        if 0:
            plot_x = input_as_dict[plots[p]["given"]]
            plot_y = all_recovered[plots[p]["calc"]]
            ax[pp].plot([np.min(plot_x),np.max(plot_x) ], [np.min(plot_x),np.max(plot_x) ], 'k:')
            
            ax[pp].set_xlabel(f"input: {plots[p]['given']}")
            ax[pp].set_ylabel(f"output: {plots[p]["calc"]}")
        else:
            plot_x = input_as_dict[plots[p]["given"]]
            plot_y = all_recovered[plots[p]["calc"]] - plot_x
            ax[pp].plot([np.min(plot_x),np.max(plot_x) ], [0,0], 'k:')
            ax[pp].set_xlabel(f"input: {plots[p]['given']}")
            ax[pp].set_ylabel(f"delta output: {plots[p]["calc"]}")
        
        if "colours" in list(plots[p].keys()):
            try:
                plot_c = input_as_dict[plots[p]["colours"]]
            except:
                plot_c = all_recovered[plots[p]["colours"]]
                
        if "colours" in list(plots[p].keys()):
            plttd = ax[pp].scatter(plot_x, plot_y, s=2, c = plot_c, cmap="jet")
            cbar = plt.colorbar(plttd, shrink=0.6, location='bottom')
            cbar.set_label(plots[p]["colours"])
        else:
            plttd = ax[pp].scatter(plot_x, plot_y, s=2)
    
        plt.suptitle(titles)

# %% test p_in = P+out at all temperture; no stress; no thermal expansion; no temperture derivaties to EoS
test += 1
if 1:
    titles = f"TEST {test}: variable T; no T derives to EoS; no thermal expansion; no stresses"
    print(titles)
    # solve for multiple instances -- then plot them all. 
    pressures      = np.random.uniform(low=pressure_range[0], high=pressure_range[1], size= num_samples)
    tempaeratures  = np.random.uniform(low=temperature_range[0], high=temperature_range[1], size= num_samples)  
    stresses       = np.zeros([num_samples])
    orientations   = np.random.uniform(low=orientation_range[0], high=orientation_range[1], size= num_samples) 
        
    input_as_dict = {"pressures": pressures,
                     "temperatures": tempaeratures,
                     "stresses": stresses,
                     "orientations": orientations,
                    }
            
    jcpds_file="../../Example2-MgO/MgO_ICSD.jcpds"
        
    jcpds_obj = jcpds.jcpds()
    jcpds_obj.load_jcpds(jcpds_file)
    
    for j in range(len(jcpds_obj.reflections)):
        if j != 0:
            jcpds_obj.remove_reflection(-1)
        
    # jcpds_obj.g0p=0
    # jcpds_obj.g0p0=0
    # jcpds_obj.k0p=0
    # jcpds_obj.k0p0=0
    jcpds_obj.dk0dt = 0
    jcpds_obj.dk0pdt = 0
    jcpds_obj.dg0dt = 0
    jcpds_obj.dg0pdt = 0
    # from uncertainties import ufloat
    jcpds_obj.alpha_t0 = ufloat(0.,1E-10)  # alphat at 298K
    jcpds_obj.d_alpha_dt = ufloat(0.,1E-10)
    
    jcpds_obj.compute_v0()
    
    all_recovered = []
    for i in range(num_samples):
        # jcpds_obj.compute_volume(pressure=input_as_dict["pressures"][i], temperature=input_as_dict["temperatures"][i])
        # set up jcpds object
        
        jcpds_obj = stress_to_strain(jcpds_obj, 
                                     pressure=input_as_dict["pressures"][i], 
                                     temperature=input_as_dict["temperatures"][i], 
                                     stress=input_as_dict["stresses"][i], 
                                     orientation=input_as_dict["orientations"][i])    
        jcpds_obj.compute_volume()
        # try to get back the same numbers
        jcpds_obj.compute_stress_per_hkl()
        recovered = {"pressure": jcpds_obj.pressure.nominal_value,
                     "pressure_err": jcpds_obj.pressure.std_dev,
                     "mod_pressure": unp.nominal_values(jcpds_obj.mod_pressure),
                     "temperature": jcpds_obj.temperature,
                     "stress":jcpds_obj.compute_stress_per_hkl()[0].nominal_value,
                     "stress_err":jcpds_obj.compute_stress_per_hkl()[0].std_dev}    
        all_recovered.append(recovered)
    all_recovered = pd.DataFrame(all_recovered)
            
    # plot stresses
    plots = {"pressure": {"given": "pressures",
                     "calc": "pressure",
                    "colours": "temperatures"},
             "temperature": {"given": "temperatures",
                              "calc": "temperature",
                             "colours": "pressures"},
             "stresses": {"given": "stresses",
                     "calc": "stress",
                    "colours": "pressures"},
            }
    
    
    fig, ax = plt.subplots(1,len(plots),figsize=(12, 8))
    try: 
        len(ax)
    except:
        ax = [ax]
    for pp in range(len(plots.keys())):
        p = list(plots.keys())[pp]
        ax[pp].set_title(p)
        
        if 0:
            plot_x = input_as_dict[plots[p]["given"]]
            plot_y = all_recovered[plots[p]["calc"]]
            ax[pp].plot([np.min(plot_x),np.max(plot_x) ], [np.min(plot_x),np.max(plot_x) ], 'k:')
            
            ax[pp].set_xlabel(f"input: {plots[p]['given']}")
            ax[pp].set_ylabel(f"output: {plots[p]["calc"]}")
        else:
            plot_x = input_as_dict[plots[p]["given"]]
            plot_y = all_recovered[plots[p]["calc"]] - plot_x
            ax[pp].plot([np.min(plot_x),np.max(plot_x) ], [0,0], 'k:')
            ax[pp].set_xlabel(f"input: {plots[p]['given']}")
            ax[pp].set_ylabel(f"delta output: {plots[p]["calc"]}")
        
        if "colours" in list(plots[p].keys()):
            try:
                plot_c = input_as_dict[plots[p]["colours"]]
            except:
                plot_c = all_recovered[plots[p]["colours"]]
                
        if "colours" in list(plots[p].keys()):
            plttd = ax[pp].scatter(plot_x, plot_y, s=2, c = plot_c, cmap="jet")
            cbar = plt.colorbar(plttd, shrink=0.6, location='bottom')
            cbar.set_label(plots[p]["colours"])
        else:
            plttd = ax[pp].scatter(plot_x, plot_y, s=2)
    
        plt.suptitle(titles)

# %% test p_in = P+out at all tempertures; no stress; no thermal expansion; temperture derivaties to EoS
test += 1
if 1:
    titles = f"TEST {test}: variable T; T derives to EoS; no thermal expansion; no stresses"
    print(titles)
    
    # solve for multiple instances -- then plot them all. 
    pressures      = np.random.uniform(low=pressure_range[0], high=pressure_range[1], size= num_samples)
    tempaeratures  = np.random.uniform(low=temperature_range[0], high=temperature_range[1], size= num_samples)  
    stresses       = np.zeros([num_samples])
    orientations   = np.random.uniform(low=orientation_range[0], high=orientation_range[1], size= num_samples) 
        
    input_as_dict = {"pressures": pressures,
                     "temperatures": tempaeratures,
                     "stresses": stresses,
                     "orientations": orientations,
                    }
            
    jcpds_file="../../Example2-MgO/MgO_ICSD.jcpds"
        
    jcpds_obj = jcpds.jcpds()
    jcpds_obj.load_jcpds(jcpds_file)
    
    for j in range(len(jcpds_obj.reflections)):
        if j != 0:
            jcpds_obj.remove_reflection(-1)
        
    # jcpds_obj.g0p=0
    # jcpds_obj.g0p0=0
    # jcpds_obj.k0p=0
    # jcpds_obj.k0p0=0
    # jcpds_obj.dk0dt = 0
    # jcpds_obj.dk0pdt = 0
    # jcpds_obj.dg0dt = 0
    # jcpds_obj.dg0pdt = 0
    # from uncertainties import ufloat
    jcpds_obj.alpha_t0 = ufloat(0.,1E-10)  # alphat at 298K
    jcpds_obj.d_alpha_dt = ufloat(0.,1E-10)
    
    jcpds_obj.compute_v0()
    
    all_recovered = []
    for i in range(num_samples):
        # jcpds_obj.compute_volume(pressure=input_as_dict["pressures"][i], temperature=input_as_dict["temperatures"][i])
        # set up jcpds object
        
        jcpds_obj = stress_to_strain(jcpds_obj, 
                                     pressure=input_as_dict["pressures"][i], 
                                     temperature=input_as_dict["temperatures"][i], 
                                     stress=input_as_dict["stresses"][i], 
                                     orientation=input_as_dict["orientations"][i])    
        jcpds_obj.compute_volume()
        # try to get back the same numbers
        jcpds_obj.compute_stress_per_hkl()
        recovered = {"pressure": jcpds_obj.pressure.nominal_value,
                     "pressure_err": jcpds_obj.pressure.std_dev,
                     "mod_pressure": unp.nominal_values(jcpds_obj.mod_pressure),
                     "temperature": jcpds_obj.temperature,
                     "stress":jcpds_obj.compute_stress_per_hkl()[0].nominal_value,
                     "stress_err":jcpds_obj.compute_stress_per_hkl()[0].std_dev}    
        all_recovered.append(recovered)
    all_recovered = pd.DataFrame(all_recovered)
            
    # plot stresses
    plots = {"pressure": {"given": "pressures",
                     "calc": "pressure",
                    "colours": "temperatures"},
             "temperature": {"given": "temperatures",
                              "calc": "temperature",
                             "colours": "pressures"},
             "stresses": {"given": "stresses",
                     "calc": "stress",
                    "colours": "pressures"},
            }
    
    
    fig, ax = plt.subplots(1,len(plots),figsize=(12, 8))
    try: 
        len(ax)
    except:
        ax = [ax]
    for pp in range(len(plots.keys())):
        p = list(plots.keys())[pp]
        ax[pp].set_title(p)
        
        if 0:
            plot_x = input_as_dict[plots[p]["given"]]
            plot_y = all_recovered[plots[p]["calc"]]
            ax[pp].plot([np.min(plot_x),np.max(plot_x) ], [np.min(plot_x),np.max(plot_x) ], 'k:')
            
            ax[pp].set_xlabel(f"input: {plots[p]['given']}")
            ax[pp].set_ylabel(f"output: {plots[p]["calc"]}")
        else:
            plot_x = input_as_dict[plots[p]["given"]]
            plot_y = all_recovered[plots[p]["calc"]] - plot_x
            ax[pp].plot([np.min(plot_x),np.max(plot_x) ], [0,0], 'k:')
            ax[pp].set_xlabel(f"input: {plots[p]['given']}")
            ax[pp].set_ylabel(f"delta output: {plots[p]["calc"]}")
        
        if "colours" in list(plots[p].keys()):
            try:
                plot_c = input_as_dict[plots[p]["colours"]]
            except:
                plot_c = all_recovered[plots[p]["colours"]]
                
        if "colours" in list(plots[p].keys()):
            plttd = ax[pp].scatter(plot_x, plot_y, s=2, c = plot_c, cmap="jet")
            cbar = plt.colorbar(plttd, shrink=0.6, location='bottom')
            cbar.set_label(plots[p]["colours"])
        else:
            plttd = ax[pp].scatter(plot_x, plot_y, s=2)
    
        plt.suptitle(titles)


# %% test p_in = P+out at all tempertures; no stress; thermal expansion; no temperture derivaties to EoS
test += 1
if 1:
    titles = f"TEST {test}: variable T; thermal expansion; no T derives to EoS; no stresses"
    print(titles)
    # solve for multiple instances -- then plot them all. 
    pressures      = np.random.uniform(low=pressure_range[0], high=pressure_range[1], size= num_samples)
    tempaeratures  = np.random.uniform(low=temperature_range[0], high=temperature_range[1], size= num_samples)  
    stresses       = np.zeros([num_samples])
    orientations   = np.random.uniform(low=orientation_range[0], high=orientation_range[1], size= num_samples) 
        
    input_as_dict = {"pressures": pressures,
                     "temperatures": tempaeratures,
                     "stresses": stresses,
                     "orientations": orientations,
                    }
            
    jcpds_file="../../Example2-MgO/MgO_ICSD.jcpds"
        
    jcpds_obj = jcpds.jcpds()
    jcpds_obj.load_jcpds(jcpds_file)
    
    for j in range(len(jcpds_obj.reflections)):
        if j != 0:
            jcpds_obj.remove_reflection(-1)
        
    # jcpds_obj.g0p=0
    # jcpds_obj.g0p0=0
    # jcpds_obj.k0p=0
    # jcpds_obj.k0p0=0
    jcpds_obj.dk0dt = 0
    jcpds_obj.dk0pdt = 0
    jcpds_obj.dg0dt = 0
    jcpds_obj.dg0pdt = 0
    # from uncertainties import ufloat
    # jcpds_obj.alpha_t0 = ufloat(0.,1E-10)  # alphat at 298K
    # jcpds_obj.d_alpha_dt = ufloat(0.,1E-10)
    
    jcpds_obj.compute_v0()
    
    all_recovered = []
    for i in range(num_samples):
        # jcpds_obj.compute_volume(pressure=input_as_dict["pressures"][i], temperature=input_as_dict["temperatures"][i])
        # set up jcpds object
        
        jcpds_obj = stress_to_strain(jcpds_obj, 
                                     pressure=input_as_dict["pressures"][i], 
                                     temperature=input_as_dict["temperatures"][i], 
                                     stress=input_as_dict["stresses"][i], 
                                     orientation=input_as_dict["orientations"][i])    
        jcpds_obj.compute_volume()
        # try to get back the same numbers
        jcpds_obj.compute_stress_per_hkl()
        recovered = {"pressure": jcpds_obj.pressure.nominal_value,
                     "pressure_err": jcpds_obj.pressure.std_dev,
                     "mod_pressure": unp.nominal_values(jcpds_obj.mod_pressure),
                     "temperature": jcpds_obj.temperature,
                     "stress":jcpds_obj.compute_stress_per_hkl()[0].nominal_value,
                     "stress_err":jcpds_obj.compute_stress_per_hkl()[0].std_dev}    
        all_recovered.append(recovered)
    all_recovered = pd.DataFrame(all_recovered)
            
    # plot stresses
    plots = {"pressure": {"given": "pressures",
                     "calc": "pressure",
                    "colours": "temperatures"},
             "temperature": {"given": "temperatures",
                              "calc": "temperature",
                             "colours": "pressures"},
             "stresses": {"given": "stresses",
                     "calc": "stress",
                    "colours": "pressures"},
            }
    
    
    fig, ax = plt.subplots(1,len(plots),figsize=(12, 8))
    try: 
        len(ax)
    except:
        ax = [ax]
    for pp in range(len(plots.keys())):
        p = list(plots.keys())[pp]
        ax[pp].set_title(p)
        
        if 1:
            plot_x = input_as_dict[plots[p]["given"]]
            plot_y = all_recovered[plots[p]["calc"]]
            ax[pp].plot([np.min(plot_x),np.max(plot_x) ], [np.min(plot_x),np.max(plot_x) ], 'k:')
            
            ax[pp].set_xlabel(f"input: {plots[p]['given']}")
            ax[pp].set_ylabel(f"output: {plots[p]["calc"]}")
        else:
            plot_x = input_as_dict[plots[p]["given"]]
            plot_y = all_recovered[plots[p]["calc"]] - plot_x
            ax[pp].plot([np.min(plot_x),np.max(plot_x) ], [0,0], 'k:')
            ax[pp].set_xlabel(f"input: {plots[p]['given']}")
            ax[pp].set_ylabel(f"delta output: {plots[p]["calc"]}")
        
        if "colours" in list(plots[p].keys()):
            try:
                plot_c = input_as_dict[plots[p]["colours"]]
            except:
                plot_c = all_recovered[plots[p]["colours"]]
                
        if "colours" in list(plots[p].keys()):
            plttd = ax[pp].scatter(plot_x, plot_y, s=2, c = plot_c, cmap="jet")
            cbar = plt.colorbar(plttd, shrink=0.6, location='bottom')
            cbar.set_label(plots[p]["colours"])
        else:
            plttd = ax[pp].scatter(plot_x, plot_y, s=2)
    
        plt.suptitle(titles)




# %% test p_in = P+out at all tempertures; no stress; thermal expansion; temperture derivaties to EoS
test += 1
if 1:
    titles = f"TEST {test}: variable T; T derives to EoS; thermal expansion; no stresses"
    print(titles)
    # solve for multiple instances -- then plot them all. 
    pressures      = np.random.uniform(low=pressure_range[0], high=pressure_range[1], size= num_samples)
    tempaeratures  = np.random.uniform(low=temperature_range[0], high=temperature_range[1], size= num_samples)  
    stresses       = np.zeros([num_samples])
    orientations   = np.random.uniform(low=orientation_range[0], high=orientation_range[1], size= num_samples) 
        
    input_as_dict = {"pressures": pressures,
                     "temperatures": tempaeratures,
                     "stresses": stresses,
                     "orientations": orientations,
                    }
            
    jcpds_file="../../Example2-MgO/MgO_ICSD.jcpds"
        
    jcpds_obj = jcpds.jcpds()
    jcpds_obj.load_jcpds(jcpds_file)
    
    for j in range(len(jcpds_obj.reflections)):
        if j != 0:
            jcpds_obj.remove_reflection(-1)
        
    # jcpds_obj.g0p=0
    # jcpds_obj.g0p0=0
    # jcpds_obj.k0p=0
    # jcpds_obj.k0p0=0
    # jcpds_obj.dk0dt = 0
    # jcpds_obj.dk0pdt = 0
    # jcpds_obj.dg0dt = 0
    # jcpds_obj.dg0pdt = 0
    # from uncertainties import ufloat
    # jcpds_obj.alpha_t0 = ufloat(0.,1E-10)  # alphat at 298K
    # jcpds_obj.d_alpha_dt = ufloat(0.,1E-10)
    
    jcpds_obj.compute_v0()
    
    all_recovered = []
    for i in range(num_samples):
        # jcpds_obj.compute_volume(pressure=input_as_dict["pressures"][i], temperature=input_as_dict["temperatures"][i])
        # set up jcpds object
        
        jcpds_obj = stress_to_strain(jcpds_obj, 
                                     pressure=input_as_dict["pressures"][i], 
                                     temperature=input_as_dict["temperatures"][i], 
                                     stress=input_as_dict["stresses"][i], 
                                     orientation=input_as_dict["orientations"][i])    
        jcpds_obj.compute_volume()
        # try to get back the same numbers
        jcpds_obj.compute_stress_per_hkl()
        recovered = {"pressure": jcpds_obj.pressure.nominal_value,
                     "pressure_err": jcpds_obj.pressure.std_dev,
                     "mod_pressure": unp.nominal_values(jcpds_obj.mod_pressure),
                     "temperature": jcpds_obj.temperature,
                     "stress":jcpds_obj.compute_stress_per_hkl()[0].nominal_value,
                     "stress_err":jcpds_obj.compute_stress_per_hkl()[0].std_dev}    
        all_recovered.append(recovered)
    all_recovered = pd.DataFrame(all_recovered)
            
    # plot stresses
    plots = {"pressure": {"given": "pressures",
                     "calc": "pressure",
                    "colours": "temperatures"},
             "temperature": {"given": "temperatures",
                              "calc": "temperature",
                             "colours": "pressures"},
             "stresses": {"given": "stresses",
                     "calc": "stress",
                    "colours": "pressures"},
            }
    
    
    fig, ax = plt.subplots(1,len(plots),figsize=(12, 8))
    try: 
        len(ax)
    except:
        ax = [ax]
    for pp in range(len(plots.keys())):
        p = list(plots.keys())[pp]
        ax[pp].set_title(p)
        
        if 1:
            plot_x = input_as_dict[plots[p]["given"]]
            plot_y = all_recovered[plots[p]["calc"]]
            ax[pp].plot([np.min(plot_x),np.max(plot_x) ], [np.min(plot_x),np.max(plot_x) ], 'k:')
            
            ax[pp].set_xlabel(f"input: {plots[p]['given']}")
            ax[pp].set_ylabel(f"output: {plots[p]["calc"]}")
        else:
            plot_x = input_as_dict[plots[p]["given"]]
            plot_y = all_recovered[plots[p]["calc"]] - plot_x
            ax[pp].plot([np.min(plot_x),np.max(plot_x) ], [0,0], 'k:')
            ax[pp].set_xlabel(f"input: {plots[p]['given']}")
            ax[pp].set_ylabel(f"delta output: {plots[p]["calc"]}")
        
        if "colours" in list(plots[p].keys()):
            try:
                plot_c = input_as_dict[plots[p]["colours"]]
            except:
                plot_c = all_recovered[plots[p]["colours"]]
                
        if "colours" in list(plots[p].keys()):
            plttd = ax[pp].scatter(plot_x, plot_y, s=2, c = plot_c, cmap="jet")
            cbar = plt.colorbar(plttd, shrink=0.6, location='bottom')
            cbar.set_label(plots[p]["colours"])
        else:
            plttd = ax[pp].scatter(plot_x, plot_y, s=2)
    
        plt.suptitle(titles)





# %% test p_in = P+out at all tempertures; no stress; thermal expansion; temperture derivaties to EoS
test += 1
if 1:
    titles = f"TEST {test}: variable T; T derives to EoS; thermal expansion; stresses"
    print(titles)
    # solve for multiple instances -- then plot them all. 
    pressures      = np.random.uniform(low=pressure_range[0], high=pressure_range[1], size= num_samples)
    tempaeratures  = np.random.uniform(low=temperature_range[0], high=temperature_range[1], size= num_samples)  
    stresses       = np.random.uniform(low=stress_range[0], high=stress_range[1], size= num_samples)  
    orientations   = np.random.uniform(low=orientation_range[0], high=orientation_range[1], size= num_samples) 
        
    input_as_dict = {"pressures": pressures,
                     "temperatures": tempaeratures,
                     "stresses": stresses,
                     "orientations": orientations,
                    }
            
    jcpds_file="../../Example2-MgO/MgO_ICSD.jcpds"
        
    jcpds_obj = jcpds.jcpds()
    jcpds_obj.load_jcpds(jcpds_file)
    
    for j in range(len(jcpds_obj.reflections)):
        if j != 0:
            jcpds_obj.remove_reflection(-1)
        
    # jcpds_obj.g0p=0
    # jcpds_obj.g0p0=0
    # jcpds_obj.k0p=0
    # jcpds_obj.k0p0=0
    # jcpds_obj.dk0dt = 0
    # jcpds_obj.dk0pdt = 0
    # jcpds_obj.dg0dt = 0
    # jcpds_obj.dg0pdt = 0
    # from uncertainties import ufloat
    # jcpds_obj.alpha_t0 = ufloat(0.,1E-10)  # alphat at 298K
    # jcpds_obj.d_alpha_dt = ufloat(0.,1E-10)
    
    jcpds_obj.compute_v0()
    
    all_recovered = []
    for i in range(num_samples):
        # jcpds_obj.compute_volume(pressure=input_as_dict["pressures"][i], temperature=input_as_dict["temperatures"][i])
        # set up jcpds object
        
        jcpds_obj = stress_to_strain(jcpds_obj, 
                                     pressure=input_as_dict["pressures"][i], 
                                     temperature=input_as_dict["temperatures"][i], 
                                     stress=input_as_dict["stresses"][i], 
                                     orientation=input_as_dict["orientations"][i])    
        jcpds_obj.compute_volume()
        # try to get back the same numbers
        jcpds_obj.compute_stress_per_hkl()
        recovered = {"pressure": jcpds_obj.pressure.nominal_value,
                     "pressure_err": jcpds_obj.pressure.std_dev,
                     "mod_pressure": unp.nominal_values(jcpds_obj.mod_pressure),
                     "temperature": jcpds_obj.temperature,
                     "stress":jcpds_obj.compute_stress_per_hkl()[0].nominal_value,
                     "stress_err":jcpds_obj.compute_stress_per_hkl()[0].std_dev,    
                     "ori":jcpds_obj.reflections[0].orientationobs
                     }
        all_recovered.append(recovered)
    all_recovered = pd.DataFrame(all_recovered)
            
    # plot stresses
    plots = {"pressure": {"given": "pressures",
                     "calc": "pressure",
                    "colours": "temperatures"},
             "temperature": {"given": "temperatures",
                              "calc": "temperature",
                             "colours": "pressures"},
             "stresses": {"given": "stresses",
                     "calc": "stress",
                    "colours": "pressures"},
            "orientations": {"given": "orientations",
                    "calc": "ori",
                   "colours": "pressures"},
            }
    
    
    fig, ax = plt.subplots(1,len(plots),figsize=(12, 8))
    try: 
        len(ax)
    except:
        ax = [ax]
    for pp in range(len(plots.keys())):
        p = list(plots.keys())[pp]
        ax[pp].set_title(p)
        
        if 1:
            plot_x = input_as_dict[plots[p]["given"]]
            plot_y = all_recovered[plots[p]["calc"]]
            ax[pp].plot([np.min(plot_x),np.max(plot_x) ], [np.min(plot_x),np.max(plot_x) ], 'k:')
            
            ax[pp].set_xlabel(f"input: {plots[p]['given']}")
            ax[pp].set_ylabel(f"output: {plots[p]["calc"]}")
        else:
            plot_x = input_as_dict[plots[p]["given"]]
            plot_y = all_recovered[plots[p]["calc"]] - plot_x
            ax[pp].plot([np.min(plot_x),np.max(plot_x) ], [0,0], 'k:')
            ax[pp].set_xlabel(f"input: {plots[p]['given']}")
            ax[pp].set_ylabel(f"delta output: {plots[p]["calc"]}")
        
        if "colours" in list(plots[p].keys()):
            try:
                plot_c = input_as_dict[plots[p]["colours"]]
            except:
                plot_c = all_recovered[plots[p]["colours"]]
                
        if "colours" in list(plots[p].keys()):
            plttd = ax[pp].scatter(plot_x, plot_y, s=2, c = plot_c, cmap="jet")
            cbar = plt.colorbar(plttd, shrink=0.6, location='bottom')
            cbar.set_label(plots[p]["colours"])
        else:
            plttd = ax[pp].scatter(plot_x, plot_y, s=2)
    
        plt.suptitle(titles)





# %% test using Nye approach. 
if 0:

    jcpds_file="../../Example2-MgO/MgO_ICSD.jcpds"
    num_samples = 1
    
    jcpds_nye = jcpds.jcpds()
    jcpds_nye_ax = jcpds.jcpds()
    jcpds_nye_rad = jcpds.jcpds()
    jcpds_nye.load_jcpds(jcpds_file)
    jcpds_nye_ax.load_jcpds(jcpds_file)
    jcpds_nye_rad.load_jcpds(jcpds_file)
    
    jcpds_nye.g0p=0
    jcpds_nye.g0p0=0
    jcpds_nye.k0p=0
    jcpds_nye.k0p0=0
    jcpds_nye_ax.g0p=0
    jcpds_nye_ax.g0p0=0
    jcpds_nye_ax.k0p=0
    jcpds_nye_ax.k0p0=0
    jcpds_nye_rad.g0p=0
    jcpds_nye_rad.g0p0=0
    jcpds_nye_rad.k0p=0
    jcpds_nye_rad.k0p0=0
    
    
    # for j in range(len(jcpds_nye.reflections)):
    #     if j != 0:
    #         jcpds_nye.remove_reflection(-1)
    #         jcpds_nye_ax.remove_reflection(-1)
    #         jcpds_nye_rad.remove_reflection(-1)
    jcpds_nye.compute_v0()
    jcpds_nye_ax.compute_v0()
    jcpds_nye_rad.compute_v0()
    
    
    all_recovered_nye = []
    for i in range(num_samples):
        
        
        P = 10#input_as_dict["pressures"][i]
        S = 0#input_as_dict["stresses"][i]
        T = 298
        
        # jcpds_nye.compute_volume(pressure=input_as_dict["pressures"][i], temperature=input_as_dict["temperatures"][i])
        jcpds_nye.compute_volume(pressure=P, temperature=T)
        
        # make minimum unit cell.     
        stress_min = P - S/3
        stress_max = P + 2*S/3
        jcpds_nye_rad.temperature = T
        jcpds_nye_rad.pressure = stress_min
        jcpds_nye_rad.compute_volume()#pressure=stress_min, temperature=298)   
        jcpds_nye_rad.compute_d()#pressure=stress_min, temperature=298)   
        jcpds_nye_ax.temperature = T
        jcpds_nye_ax.pressure = stress_max
        jcpds_nye_ax.compute_volume()#pressure=stress_max, temperature=298)
        jcpds_nye_ax.compute_d()#pressure=stress_min, temperature=298)   
        # recovered = {"volume_ax":     jcpds_nye_ax.v.nominal_value,
        #              "volume_ax_err": jcpds_nye_ax.v.std_dev,
        #              "volume_rad":    jcpds_nye_rad.v.nominal_value,
        #              "volume_rad_err":jcpds_nye_rad.v.std_dev,
        #              "temperature":  jcpds_nye.temperature,  
        #              }
        # g0t = jcpds_nye.g0 + jcpds_nye.dg0dt * (T - 298.)
        # g0pt = jcpds_nye.g0p0 + jcpds_nye.dg0pdt * (T - 298.)
        g = jcpds_nye.g0 #+ g0pt * (P)
        
        G = g
        K = jcpds_nye.k0# + jcpds_nye.dk0pdt * (T - 298.) #jcpds_nye.k0
        
        # E = (9*K*G)/(3*K+G)
        # n = (3*K-2*G)/2/(3*K+G)
        
        lamda = K - 2*G/3
        mu = G
        
        strain_ax = ( (jcpds_nye_ax.v0**(1/3)-jcpds_nye_ax.v**(1/3))/jcpds_nye_ax.v0**(1/3) )
        strain_rad = ( (jcpds_nye_rad.v0**(1/3)-jcpds_nye_rad.v**(1/3))/jcpds_nye_rad.v0**(1/3) )
        
        stress_ax = (2*mu+lamda)* strain_ax + lamda * strain_rad + lamda * strain_rad
        stress_rad = lamda* strain_ax + (2*mu+lamda) * strain_rad + lamda * strain_rad
    
        recovered_nye = {"volume_ax": unp.nominal_values(jcpds_nye_ax.v),
                     "volume_ax_err": unp.std_devs(jcpds_nye_ax.v),
                     "volume_rad":    unp.nominal_values(jcpds_nye_rad.v),
                     "volume_rad_err":unp.std_devs(jcpds_nye_rad.v),
                     "temperature":  unp.nominal_values(jcpds_nye.temperature),  
                     "stress_rad":    stress_rad,
                     "stress_ax":    stress_ax,
                     "pressure":  (stress_ax+2*stress_rad)/3,  
                     "stress":  stress_ax-stress_rad
                     }
        
        print(recovered_nye)
        
        stop
        
        all_recovered_nye.append(recovered_nye)
    all_recovered_mye = pd.DataFrame(all_recovered_nye)
        






"""


import cpf.output_formatters.convert_fit_to_crystallographic as cftc
from cpf.lmfit_model import coefficient_fit, initiate_params, gather_param_errs_to_list
import cpf.series_functions as sf
from lmfit import Parameters
from cpf.series_functions import series_properties
from cpf.output_formatters.convert_fit_to_crystallographic import (
    fourier_to_crystallographic,
)

import numpy as np
import matplotlib.pyplot as plt
from matplotlib import gridspec
# from scipy import optimize
from tqdm import trange


def Differential_strain(d0, Q, orientation, azimuths, dimensionality=3, compression="CompressionPositive"):
    """
    # retrun d-spacings around azimuth given d0, Q and orientation

    # after Singh et al (1998) and others.

    # base equation that we should be reproducting with the fourier series.
"""
    if azimuths is None:
        azimuths = np.linspace(0, 360, num=361)
    if compression=="CompressionPositive":
        out = d0 * (1 - (1 - dimensionality*(np.cos(np.deg2rad(azimuths-orientation))**2))* Q)
    else:
        out = d0 * (1 +  (1 - dimensionality*(np.cos(np.deg2rad(azimuths-orientation))**2))* Q)
    return out



def off_centre_strain(d0, Q, orientation, x0=0,y0=0, wavelength=0.1, det_dist=1000, azimuths=None, geometry="3d", compression="CompressionPositive"):
    """
    # Given a generic set of parameters make diffraction ring positions.

    # calculates d-spacing using d0, Q and orientation, 
    # Uses this to get two-theta using wavelengths,
    # converts to x, y, (pixels) using detector distance
    # and offset for x,y
    # the transforms back into an apparent two theta from x,y, positions in detector. 

    # Parameters
    # ----------
    # d0 : TYPE
    #     DESCRIPTION.
    # Q : TYPE
    #     DESCRIPTION.
    # orientation : TYPE
    #     DESCRIPTION.
    # x0 : TYPE
    #     DESCRIPTION.
    # y0 : TYPE
    #     DESCRIPTION.
    # azimuths : TYPE, optional
    #     DESCRIPTION. The default is None.

    # Returns
    # -------
    # None.

"""
    if azimuths is None:
        azimuths = np.linspace(0, 360, num=361)
    if cftc._sample_geometries(as_list=False)[geometry.lower()] == "2d":
        dims = 2
    else:
        dims=3
    dspace = Differential_strain(d0, Q, orientation, azimuths, dimensionality=dims, compression=compression)
    tth = np.rad2deg(2*np.arcsin(wavelength/2/dspace))
    # print(tth)

    # x_centred = dspace * np.cos(np.deg2rad(azimuths))
    # y_centred = dspace * np.sin(np.deg2rad(azimuths))

    x_centred = det_dist * np.tan(np.deg2rad(tth)) * np.cos(np.deg2rad(azimuths))
    y_centred = det_dist * np.tan(np.deg2rad(tth)) * np.sin(np.deg2rad(azimuths))
    x_offcentre = x_centred + x0
    y_offcentre = y_centred + y0
    # d_app = np.sqrt(x_offcentre**2 + y_offcentre**2)
    r = np.sqrt(x_offcentre**2 + y_offcentre**2)
    tth_app = np.rad2deg(np.arctan(r/det_dist))
    # plt.plot(tth, tth_app)
    azimuth_app = np.rad2deg(np.arctan(y_offcentre/x_offcentre))
    # unwrap new azimuths
    for i in range(len(azimuth_app)):
        if i==0:
            pass
        else:
            if azimuth_app[i-1] > azimuth_app[i]:
                azimuth_app[i:] += 180
    azimuth_app = azimuth_app % 360

    return tth_app, azimuth_app, x_offcentre, y_offcentre,



def fourier_series(coeffs, azimuths):
    """
    # Calculate fourier series at azimuths given coeffs.
"""
    if azimuths is None:
        azimuths = np.linspace(0, 360, num=361)    
    # coeffs = np.abs(coeffs)
    # print(coeffs)
    out = np.ones(azimuths.shape) * coeffs[0]
    orders = (len(coeffs)-1) /2
    for i in range(int(orders)):
        out += coeffs[2*i+1] * np.sin(np.deg2rad(azimuths*[i+1]))
        out += coeffs[2*i+2] * np.cos(np.deg2rad(azimuths*[i+1]))

    return out


def fourier_series_tth(coeffs, azimuths, wavelength, log=False):

    if azimuths is None:
        azimuths = np.linspace(0, 360, num=361)

    if log == True:
        coeffs = 10**coeffs

    # print(coeffs)
    dspace = fourier_series(coeffs, azimuths)
    # print(dspace.shape)
    # plt.plot(dspace)

    # print(np.min(dspace))
    out_tth = np.rad2deg(2*np.arcsin(wavelength/2/dspace))
    # print("\n\n", wavelength/2/dspace, out_tth)
    # plt.plot(out_tth)
    # stop
    return out_tth


wavelength = 0.2 # angstroms
det_dist = 500 #mm    

geometries = cftc._sample_geometries(as_list=False)
strains = ["CompressionPositive", "ExtensionPositive"]
num_samples = 100

for SampleGeometry in list(["vertical"]):#list(geometries.keys()):#    
    
    for SampleStrain in strains:
                        
        if SampleGeometry == "2d" or SampleGeometry == "shear" or SampleGeometry == "axial":
            d0 = [0.2, 6]
            deltad = [0, .3]
            orientation = [-180,180]
            
        elif SampleGeometry == "compression" or SampleGeometry == "3d": # 3d is assumed to be a compression geometry
            d0 = [0.2, 6]
            deltad = [0, .3]
            orientation = [-180,180]
            
        elif SampleGeometry == "extension":
            d0 = [0.2, 6]
            deltad = [-0.3, 0]
            orientation = [-180,180]
        
        elif SampleGeometry == "vertical" or SampleGeometry == "n-s" :
            d0 = [0.2, 6]
            deltad = [-.3, .3]
            orientation = [45,135]
        
        elif SampleGeometry == "horizontal" or SampleGeometry == "e-w":
            d0 = [0.2, 6]
            deltad = [-.3, .3]
            orientation = [-45,45]
        
        elif SampleGeometry == "ne-sw":
            d0 = [0.2, 6]
            deltad = [-.3, .3]
            orientation = [0,90]
        
        elif SampleGeometry == "nw-se":
            d0 = [0.2, 6]
            deltad = [-.3, .3]
            orientation = [-90,0]
            
        if 0:
            X0 = [0, 5]
            Y0 = [0, 5]
            deltad=[0,0]
            orientation = [0,0]
        else:
            X0 = [0, 0]
            Y0 = [0, 0]
    
        # solve for multiple instances -- then plot them all. 
        d0s           = np.random.uniform(low=d0[0], high=d0[1], size= num_samples)
        differentials = np.random.uniform(low=deltad[0], high=deltad[1], size= num_samples)  
        orientations  = np.random.uniform(low=0, high=0, size= num_samples) 
        x0s           = np.random.uniform(low=X0[0], high=X0[1], size= num_samples) 
        y0s           = np.random.uniform(low=Y0[0], high=Y0[1], size= num_samples) 
        input_as_dict = {"d0s": d0s,
                         "deltads": differentials,
                         "orientations": orientations,
                         "x0s": x0s,
                         "y0s": y0s
                        }
        
        all_properties = []
        for i in trange(num_samples, desc='Models', leave=True):
        
            #calculate new properties
            tth, o, x,y = off_centre_strain(d0s[i], differentials[i], orientations[i], x0s[i], y0s[i], wavelength, det_dist, geometry=SampleGeometry, compression=SampleStrain)
            d = wavelength/2/np.sin(np.deg2rad(tth/2))
            azim = o
        
            #use cpf to do the work
            # best fit paramets with fourier series.
            master_params = Parameters()  
            master_params = initiate_params(
                master_params,
                "peak_0",
                "d",
                coeff_type=0,
                trig_orders=2,
                limits=None,
                value=None,
                types=True,
            )
            out = coefficient_fit(d, o, master_params, param_str="peak_0_d")
            # recover values from fourier coefficients using cpf code. 
            p, p_err = gather_param_errs_to_list(out.params, "peak_0", "d")
        
            pp_coefs = {}
            for pps in range(len(p)):
                if "p"+str(pps) not in pp_coefs:
                    pp_coefs["p"+str(pps)] = []
                pp_coefs["p"+str(pps)].append(p[pps])
        
        
            #forge cpf style data structure for coefficients
            # should probably do this using cpf.lmfit_model methods
            cfp_data_structure = [{"peak":[{"d-space":p, 
                                            "d-space_type":"fourier",
                                            "d-space_err":np.abs(np.array(p)/100), 
                                           }]}]
            crystallographic_values = fourier_to_crystallographic(
                                cfp_data_structure,
                                SampleGeometry=SampleGeometry,
                                SampleStrain=SampleStrain,
                                subpattern=0,
                                peak=0,
                            )
            all_properties.append(crystallographic_values | pp_coefs)
            # properties = series_properties(
            #     cfp_data_structure, subpattern=0, peak=0, param="d-space",
            #     start_end = [0,360]
            # )
            # all_properties.append(properties)
            
            
            jcpds_file="../../Example2-MgO/MgO_ICSD.jcpds"
                
            jcpds_obj = jcpds.jcpds()
            jcpds_obj.load_jcpds(jcpds_file)
            
            for j in range(len(jcpds_obj.reflections)):
                if j != 0:
                    jcpds_obj.remove_reflection(-1)
            jcpds_obj.compute_v0()
            stop
            
            
            
            
            
            
            
        output_as_dict = {}
        for i in all_properties[0].keys():
            if i not in output_as_dict:
                output_as_dict[i] = []
            for ap in all_properties:
                output_as_dict[i].append(ap[i])
        
    
        #plot correlations  produced.
        
        plots = {"d mean": {"given": "d0s",
                         "calc": "dp",
                        "colours": "p3"},
                "Q/delta d": {"given": "deltads",
                         "calc": "Q",
                        "colours": "p4"},
                 "orientation": {"given": "orientations",
                         "calc": "orientation",
                        "colours": "p4"},
                }
        
        print("If all plots are 1-1 input vs. output then correct. Orientations might be a bit funny because of cycling round")
        fig, ax = plt.subplots(1,len(plots))
        for pp in range(len(plots.keys())):
            p = list(plots.keys())[pp]
            ax[pp].set_title(p)
            ax[pp].plot([np.min(input_as_dict[plots[p]["given"]]),np.max(input_as_dict[plots[p]["given"]]) ], [np.min(input_as_dict[plots[p]["given"]]),np.max(input_as_dict[plots[p]["given"]]) ], 'r:')
            if "colours" in list(plots[p].keys()):
                if plots[p]["colours"] in list(input_as_dict):
                    clrs = input_as_dict[plots[p]["colours"]]    
                else:
                    clrs = output_as_dict[plots[p]["colours"]]
                plttd = ax[pp].scatter(input_as_dict[plots[p]["given"]], output_as_dict[plots[p]["calc"]], s=2, c = clrs, cmap="jet")
                cbar = plt.colorbar(plttd, shrink=0.6, location='bottom')
                cbar.set_label(plots[p]["colours"], rotation=270)
            else:
                plttd = ax[pp].scatter(input_as_dict[plots[p]["given"]], output_as_dict[plots[p]["calc"]], s=2)
            ax[pp].set_xlabel(f"input: {plots[p]['given']}")
            ax[pp].set_ylabel(f"output: {plots[p]["calc"]}")
        fig.suptitle(f"{SampleGeometry} -- {SampleStrain}")
            
# also need to check some values are valid:
# differnetial = dmax-dmin



"""





