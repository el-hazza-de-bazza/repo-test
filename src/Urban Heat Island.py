import numpy as np
from scipy.optimize import fsolve
import matplotlib.pyplot as plt
from parameters import average_earth_radius ,g, co2_concentration, stefan_boltzmann, boltzmann, average_earth_radius, average_sun_radius, earth_sun_distance, c, sun_temperature, standard_earth_temp, average_albedo, standard_earth_pressure
from functions import planck_spectrum, schwarzschild_equation2, cross_section, pressure_atm, temperature_atm, spectral_irradiance
import pandas as pd
from pathlib import Path
from scipy.integrate import simpson
import math
import time
start_time = time.time()

#PARAMETERS:
co2_conc_city = co2_concentration
co2_conc_atm = co2_concentration



#Incoming solar radiation:
incoming_solar_irradiance_file = pd.read_csv(
    Path(__file__).with_name("astmg173.csv"),
    usecols=[0, 1, 2],
    header=0
)
df_inc_solar = pd.DataFrame(incoming_solar_irradiance_file)
wavelength = np.array(df_inc_solar[df_inc_solar.columns[0]].values.tolist()) *10**(-9) # in m
incoming_solar_irradiance = np.array(df_inc_solar[df_inc_solar.columns[2]].values.tolist()) *10**9 # in W/m^2/m
solar_intensity = simpson(incoming_solar_irradiance, wavelength)
print(solar_intensity)



#




end_time = time.time()
print(f"Execution time: {end_time - start_time} seconds")