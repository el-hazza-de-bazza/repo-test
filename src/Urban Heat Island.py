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

emissivity_building = 1
emissivity_road = 1

building_width = 10
green_space_proportion = 0.1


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
integral_steps = 100
solar_hour_angle = np.linspace(0, 2*np.pi, integral_steps)
integral_resolution = solar_hour_angle[1] - solar_hour_angle[0]
incoming_intensity_road = 0
incoming_intensity_wall = 0
for h in range(len(solar_hour_angle)):
    sun_intensity_factor = np.sin(latitude)*np.sin(solar_declination) + np.cos(latitude)*np.cos(solar_declination)*np.cos(solar_hour_angle[h])
    solar_zenith_angle = np.arccos(sun_intensity_factor)
    if 0 <= solar_zenith_angle < np.pi/2:
        if solar_zenith_angle == 0:
            theta_0 = np.arcsin(1)
        else:
            theta_0 = np.arcsin(min([width_height_ratio/np.tan(solar_zenith_angle),1]))
        incoming_intensity_road_per_angle = solar_intensity * sun_intensity_factor * (2*theta_0/(np.pi) - (2*building_height)/(road_width*np.pi)*np.tan(solar_zenith_angle)*(1-np.cos(theta_0)))
        incoming_intensity_wall_per_angle = solar_intensity * sun_intensity_factor * (width_height_ratio*(0.5-theta_0/np.pi) + (np.tan(solar_zenith_angle)/np.pi)*(1-np.cos(theta_0)) )
        incoming_intensity_road += incoming_intensity_road_per_angle * integral_resolution
        incoming_intensity_wall += incoming_intensity_wall_per_angle * integral_resolution

incoming_intensity_road = incoming_intensity_road/(2*np.pi) # this is finding the average over a 24 hour period 
incoming_intensity_wall = incoming_intensity_wall/(2*np.pi)




# Incoming power
#No. of buildings:
buildings_no = 0
for i in range(round(city_radius/(building_width + road_width))):
    buildings_no += 4*np.sqrt(city_radius**2 - (((building_width + road_width)*i)**2))/(building_width + road_width) # the 4* is because the equation only counts a quarter of the circle
print(buildings_no)
buildings_no = (1 - green_space_proportion) * buildings_no
total_green_area = green_space_proportion * city_area
total_roof_area = buildings_no * (building_width**2)
total_road_area = city_area - total_roof_area - total_green_area
total_wall_area = 4 * buildings_no * building_height * building_width # the 4* is for four walls

roof_power_absorbed = albedo_urban * total_roof_area * incoming_intensity_roof
road_power_absorbed = albedo_urban * total_road_area * incoming_intensity_road
wall_power_absorbed = albedo_urban * total_wall_area * incoming_intensity_wall
green_power_absorbed = albedo_green * total_green_area * incoming_intensity_roof





#Anthropogenic Sources
power_anthropogenic = city_area * anthropogenic_heat



#CO2
HITRAN_data = pd.read_csv(
    Path(__file__).with_name("CO2Min.csv"),
    usecols=[0, 1, 2],
    header=0,
)
df_HITRAN = pd.DataFrame(HITRAN_data)
df_HITRAN_filtered = df_HITRAN[(df_HITRAN.iloc[:, 1] > 10**(-35))] # filtering out data that wont have much of an effect to make code faster
wavenumber = np.array(df_HITRAN_filtered[df_HITRAN_filtered.columns[0]].values.tolist()) * 10**2 # converts to /m
absorption_frequencies = wavenumber*(c) # converts wavenumber in /m to frequency in Hz
spectral_line_intensity = np.array(df_HITRAN_filtered[df_HITRAN_filtered.columns[1]].values.tolist()) * (10**(-2)) #converting units from whatever cursed units HITRAN is using to SI units
pressure_broadening = np.array(df_HITRAN_filtered[df_HITRAN_filtered.columns[2]].values.tolist()) * (10**(2)) #converting units from whatever cursed units HITRAN is using to SI units
print(len(df_HITRAN.iloc[:,1])/len(wavenumber)) # this is how much is filtered out
length_of_HITRAN_filtered = len(absorption_frequencies)
# cross section stuff
cross_section_co2 = np.zeros(length_of_HITRAN_filtered)
for r in range(length_of_HITRAN_filtered):
    for i in range(length_of_HITRAN_filtered):
        cross_section_co2[r] += cross_section(i, wavenumber[r], spectral_line_intensity, wavenumber, pressure_broadening)
print('co2 cross section calculated')

#parameters for loop:
tolerance = 10**10
error = tolerance * 10
trial_temps = np.array([200, 400], dtype = 'float')
freq_step_size = 10**12
min_freq = 10**11
max_freq = 10**14

total_earth_power_trial = np.array([0, 0])
for k in range(len(trial_temps)):
    earth_temp = trial_temps[k]
    length_of_HITRAN_filtered = length_of_HITRAN_filtered
    spectral_radiance_array = np.empty(length_of_HITRAN_filtered)
    z_0 = (boltzmann * earth_temp) / (g * average_mass_air_molecule)
    trop_temp = earth_temp + 0.00649 * z_0 * math.log((1 - 0.75), 10)
    atm_temp = earth_temp # yep this is a poor model assuming isothermal
    atm_number_density_CO2 = CO2_ppm * atm_pressure/(boltzmann*atm_temp)
    for i in range(length_of_HITRAN_filtered):
        optical_depth = atm_number_density_CO2 * cross_section_matrix[i] * z_0
        exp_optical_depth = np.exp( -1 * optical_depth)
        spectral_radiance_array[i] = (planck_spectrum(absorption_frequencies[i], earth_temp)*exp_optical_depth ) + ( planck_spectrum(absorption_frequencies[i], trop_temp) * (1 - exp_optical_depth))
    spectral_irradiance_array = 4 * (np.pi**2) * ((average_earth_radius+max_altitude)**2) * spectral_radiance_array # power per frequency becuase we integrate over solid angle and mutliply by surface area of sphere
    #Integrate over frequency:
    earth_power_co2 = simpson(spectral_irradiance_array, absorption_frequencies)
    
    # integrate other parts of earth spectrum: replace this with actual data at some point?
    frequencies_section_1 = np.arange(min_freq, absorption_frequencies[0], freq_step_size)
    SI_1 = np.zeros(len(frequencies_section_1))
    for i in range(len(frequencies_section_1)):
        SI_1[i] = spectral_irradiance(average_earth_radius, max_altitude + average_earth_radius, frequencies_section_1[i], earth_temp)
    earth_power_1 = simpson(4 * (np.pi) * ((average_earth_radius+max_altitude)**2) * SI_1, frequencies_section_1)
    frequencies_section_3 = np.arange(absorption_frequencies[-1], max_freq, freq_step_size)
    SI_3 = np.zeros(len(frequencies_section_3))
    for i in range(len(frequencies_section_3)):
        SI_3[i] = spectral_irradiance(average_earth_radius, max_altitude + average_earth_radius, frequencies_section_3[i], earth_temp)
    earth_power_3 = simpson(4 * (np.pi) * ((average_earth_radius+max_altitude)**2) * SI_3, frequencies_section_3) 
    
    total_earth_power_trial[k] = earth_power_1 + earth_power_co2 + earth_power_3
    print(f"{k+1} trial calculated")

assert total_earth_power_trial[0] < sun_power
assert total_earth_power_trial[1] > sun_power
iteration = 0

while abs(error) > tolerance:
    # schwarschild time!!
    # just doing single layer
    earth_temp = (trial_temps[0] + trial_temps[1]) / 2
    length_of_HITRAN_filtered = length_of_HITRAN_filtered
    spectral_radiance_array = np.empty(length_of_HITRAN_filtered)
    z_0 = (boltzmann * earth_temp) / (g * average_mass_air_molecule)
    trop_temp = earth_temp + 0.00649 * z_0 * math.log((1 - 0.75), 10)
    atm_temp = earth_temp # yep this is a poor model assuming isothermal
    atm_number_density_CO2 = CO2_ppm * atm_pressure/(boltzmann*atm_temp)
    for i in range(length_of_HITRAN_filtered):
        optical_depth = atm_number_density_CO2 * cross_section_matrix[i] * z_0
        exp_optical_depth = np.exp( -1 * optical_depth)
        spectral_radiance_array[i] = (planck_spectrum(absorption_frequencies[i], earth_temp)*exp_optical_depth ) + ( planck_spectrum(absorption_frequencies[i], trop_temp) * (1 - exp_optical_depth))
    spectral_irradiance_array = 4 * (np.pi**2) * ((average_earth_radius+max_altitude)**2) * spectral_radiance_array # power per frequency becuase we integrate over solid angle and mutliply by surface area of sphere
    #Integrate over frequency:
    earth_power_co2 = simpson(spectral_irradiance_array, absorption_frequencies)

    # integrate other parts of earth spectrum: replace this with actual data at some point?
    frequencies_section_1 = np.arange(min_freq, absorption_frequencies[0], freq_step_size)
    SI_1 = np.zeros(len(frequencies_section_1))
    for i in range(len(frequencies_section_1)):
        SI_1[i] = spectral_irradiance(average_earth_radius, max_altitude + average_earth_radius, frequencies_section_1[i], earth_temp)
    earth_power_1 = simpson(4 * (np.pi) * ((average_earth_radius+max_altitude)**2) * SI_1, frequencies_section_1) 
    frequencies_section_3 = np.arange(absorption_frequencies[-1], max_freq, freq_step_size)
    SI_3 = np.zeros(len(frequencies_section_3))
    for i in range(len(frequencies_section_3)):
        SI_3[i] = spectral_irradiance(average_earth_radius, max_altitude + average_earth_radius, frequencies_section_3[i], earth_temp)
    earth_power_3 = simpson(4 * (np.pi) * ((average_earth_radius+max_altitude)**2) * SI_3, frequencies_section_3) 

    total_earth_power = earth_power_1 + earth_power_co2 + earth_power_3
    if total_earth_power < sun_power:
        trial_temps[0] = earth_temp
    if total_earth_power > sun_power:
        trial_temps[1] = earth_temp
    error = total_earth_power - sun_power
    iteration += 1
    print(f"{iteration} iteration calculated with temperature {earth_temp} K")

print(total_earth_power)
print(sun_power)
print(earth_temp)







#multiple greenhouse gases
#two layer model



end_time = time.time()
print(f"Execution time: {end_time - start_time} seconds")