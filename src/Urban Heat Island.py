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

road_width = 10
building_height = 10
width_height_ratio = road_width/building_height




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
"""print(sunset_time_thing)
print(average_sun_exposure_factor)
print(incoming_intensity_roof)"""

# Road and walls:
integral_steps = 1000
solar_zenith_angle = np.linspace(0, np.pi/2, integral_steps) # half the actual sun above horizon time since we will do 12 hour period as the average is same as 24 hour
integral_resolution = solar_zenith_angle[1] - solar_zenith_angle[0]
print('near zero', solar_zenith_angle[500]-np.pi/4)
incoming_intensity_road = 0
incoming_intensity_wall = 0
for i in range(integral_steps):
    if solar_zenith_angle[i] == 0:
        theta_0 = np.arcsin(1)
    else:
        theta_0 = np.arcsin(min([width_height_ratio/np.tan(solar_zenith_angle[i]),1]))
    incoming_intensity_road_per_angle = incoming_intensity_roof * (2*theta_0/(np.pi) - (2*building_height)/(road_width*np.pi)*np.tan(solar_zenith_angle[i])*(1-np.cos(theta_0)))
    incoming_intensity_wall_per_angle = incoming_intensity_roof * (width_height_ratio*(0.5-theta_0/np.pi) + (np.tan(solar_zenith_angle[i])/np.pi)*(1-np.cos(theta_0)) )
    incoming_intensity_road += incoming_intensity_road_per_angle * integral_resolution
    incoming_intensity_wall += incoming_intensity_wall_per_angle * integral_resolution
incoming_intensity_road = incoming_intensity_road/np.pi # this is finding the average over a 12 hour period (not 24 hours because of symmetry and stuff so we can just do half a period)
incoming_intensity_wall = incoming_intensity_wall/np.pi
print('roof', incoming_intensity_roof)
print('road', incoming_intensity_road)
print('wall', incoming_intensity_wall)
print('near zero',incoming_intensity_roof - incoming_intensity_road - 2*width_height_ratio*incoming_intensity_wall)
#Anthropogenic Sources
power_anthropogenic = city_area * anthropogenic_heat








end_time = time.time()
print(f"Execution time: {end_time - start_time} seconds")