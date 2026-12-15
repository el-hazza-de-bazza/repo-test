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
co2_conc_city = co2_concentration #ppm
co2_conc_atm = co2_concentration

city_radius = 10**4 # m
city_area = np.pi*city_radius**2

anthropogenic_heat = 15 # W/m^2

albedo_urban = 0.4
albedo_green = 0.2

solar_declination = 0
latitude = 45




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



#Incoming radiation on surfaces: section 2.7.1 and https://journals.ametsoc.org/view/journals/apme/8/6/1520-0450_1969_008_0908_anmotu_2_0_co_2.xml?tab_body=pdf
# Roof:
sunset_time_thing = np.arccos(-1*np.tan(latitude*(np.pi/180))*np.tan(solar_declination*(np.pi/180)))
average_sun_exposure_factor = (sunset_time_thing/np.pi)*np.sin(latitude*(np.pi/180))*np.sin(solar_declination*(np.pi/180)) + (np.sin(sunset_time_thing)/np.pi)*np.cos(latitude*(np.pi/180))*np.cos(solar_declination*(np.pi/180))
incoming_intensity_roof = solar_intensity * average_sun_exposure_factor
print(sunset_time_thing)
print(average_sun_exposure_factor)
print(incoming_intensity_roof)


#Anthropogenic Sources
power_anthropogenic = city_area * anthropogenic_heat








end_time = time.time()
print(f"Execution time: {end_time - start_time} seconds")