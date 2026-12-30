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

albedo_urban = 0.15
albedo_green = 0.15

solar_declination = 0
latitude = 45

road_width = 10
building_height = 10
width_height_ratio = road_width/building_height
height_width_ratio = building_height/road_width
sky_view_factor_road = np.sqrt((height_width_ratio)**2 + 1) - (height_width_ratio)
sky_view_factor_wall = (height_width_ratio + 1 - np.sqrt((height_width_ratio)**2 + 1))/(2*height_width_ratio)

emissivity_building = 0.9
emissivity_road = 0.9

building_width = 100
green_space_proportion = 0.1

heat_input_factor = 1 # what proportion of heat flux is actually absorbed into materials

average_mass_air_molecule = 4.81 * 10**(-26)

boundary_height = 1500 #m
atm_height = 32000 #m
CO2_ppm = 430 * 10 ** (-6) # 430ppm is current
CO2_ppm_city = 450 * 10 ** (-6)
atm_pressure = standard_earth_pressure





# Incoming extraterrestrial solar spectrum; geometry below applies the solar angles.
incoming_solar_irradiance_file = pd.read_csv(
    Path(__file__).with_name("astmg173.csv"),
    usecols=["Wvlgth nm", "Etr W*m-2*nm-1"],
    header=0
)
df_inc_solar = pd.DataFrame(incoming_solar_irradiance_file)
wavelength = np.array(df_inc_solar["Wvlgth nm"].values.tolist()) *10**(-9) # in m
incoming_solar_irradiance = np.array(df_inc_solar["Etr W*m-2*nm-1"].values.tolist()) *10**9 # in W/m^2/m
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
latitude_rad = np.deg2rad(latitude)
declination_rad = np.deg2rad(solar_declination)
"""incoming_intensity_road = 0
incoming_intensity_wall = 0
for h in range(len(solar_hour_angle)):
    sun_intensity_factor = np.sin(latitude_rad)*np.sin(declination_rad) + np.cos(latitude_rad)*np.cos(declination_rad)*np.cos(solar_hour_angle[h])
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

incoming_intensity_road = incoming_intensity_road/(2*np.pi)
incoming_intensity_wall = incoming_intensity_wall/(2*np.pi)"""

sun_intensity_factor = np.sin(latitude_rad)*np.sin(declination_rad) + np.cos(latitude_rad)*np.cos(declination_rad)*np.cos(0)
solar_zenith_angle = np.arccos(sun_intensity_factor)
if solar_zenith_angle == 0:
    theta_0 = np.arcsin(1)
else:
    theta_0 = np.arcsin(min([width_height_ratio/np.tan(solar_zenith_angle),1]))
incoming_intensity_roof = solar_intensity * sun_intensity_factor
incoming_intensity_road = solar_intensity * sun_intensity_factor * (2*theta_0/(np.pi) - (2*building_height)/(road_width*np.pi)*np.tan(solar_zenith_angle)*(1-np.cos(theta_0)))
incoming_intensity_wall = solar_intensity * sun_intensity_factor * (width_height_ratio*(0.5-theta_0/np.pi) + (np.tan(solar_zenith_angle)/np.pi)*(1-np.cos(theta_0)) )

assert math.isclose(0, incoming_intensity_roof - incoming_intensity_road - 2*height_width_ratio*incoming_intensity_wall)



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

#Reflections:
M_road = (albedo_urban*incoming_intensity_road + (1-sky_view_factor_road)*albedo_urban*(albedo_urban*incoming_intensity_wall + sky_view_factor_wall*albedo_urban*albedo_urban*incoming_intensity_road)) / (1 - (1-2*sky_view_factor_wall)*albedo_urban + (1-sky_view_factor_road)*sky_view_factor_wall*albedo_urban*albedo_urban )
M_wall = (albedo_urban*incoming_intensity_wall + sky_view_factor_wall * albedo_urban * albedo_urban * incoming_intensity_road) / (1 - (1-2*sky_view_factor_wall)*albedo_urban + (1-sky_view_factor_road)*sky_view_factor_wall*albedo_urban*albedo_urban )
reflected_intensity_road = (1-albedo_urban)*incoming_intensity_road + (1-albedo_urban)*(1-sky_view_factor_road)*M_wall
reflected_intensity_wall = (1-albedo_urban)*incoming_intensity_wall + (1-albedo_urban)*(1-2*sky_view_factor_wall)*M_wall + (1-albedo_urban)*sky_view_factor_wall*M_road

roof_power_absorbed = total_roof_area * incoming_intensity_roof
road_power_absorbed = total_road_area * reflected_intensity_road
wall_power_absorbed = total_wall_area * reflected_intensity_wall
green_power_absorbed = total_green_area * incoming_intensity_roof





#Anthropogenic Sources
power_anthropogenic = city_area * anthropogenic_heat




#Total input
total_input_power = heat_input_factor*power_anthropogenic + roof_power_absorbed + road_power_absorbed + wall_power_absorbed + green_power_absorbed
rural_input_power = (1-albedo_green) * city_area * incoming_intensity_roof



#CO2
HITRAN_data = pd.read_csv(
    Path(__file__).with_name("CO2Min.csv"),
    usecols=[0, 1, 2],
    header=0,
)
df_HITRAN = pd.DataFrame(HITRAN_data)
df_HITRAN_filtered = df_HITRAN[(df_HITRAN.iloc[:, 1] > 10**(-24))] # filtering out data that wont have much of an effect to make code faster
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











#Output
#parameters for loop:
relative_tolerance = 1e-4
error = np.inf
trial_temps = np.array([100, 400], dtype = 'float')
freq_step_size = 10**12
min_freq = 10**11
max_freq = 10**14

total_output_power_trial = np.array([0, 0])
for k in range(len(trial_temps)):
    urban_temp = trial_temps[k]
    spectral_radiance_array = np.empty(length_of_HITRAN_filtered)
    z_1 = ((boltzmann * urban_temp) / (g * average_mass_air_molecule) ) * (boundary_height/atm_height)
    boundary_temp = urban_temp + 0.00649 * z_1 * math.log(1 - 0.75,10)
    z_2 = ((boltzmann * urban_temp) / (g * average_mass_air_molecule) ) * ((atm_height - boundary_height)/atm_height)
    trop_temp = boundary_temp + 0.00649 * z_2 * math.log(1 - 0.75,10)
    atm_temp = urban_temp # yep this is a poor model assuming isothermal
    city_number_density_CO2 = CO2_ppm_city * atm_pressure/(boltzmann*atm_temp)
    atm_number_density_CO2 = CO2_ppm * atm_pressure/(boltzmann*atm_temp)
    for i in range(length_of_HITRAN_filtered):
        optical_depth_city = city_number_density_CO2 * cross_section_co2[i] * z_1
        optical_depth_atm = atm_number_density_CO2 * cross_section_co2[i] * z_2
        exp_optical_depth_city = np.exp( -1 * optical_depth_city)
        exp_optical_depth_atm = np.exp( -1 * optical_depth_atm)
        planck_radiance = planck_spectrum(absorption_frequencies[i], urban_temp)
        road_radiance = emissivity_road*planck_radiance - emissivity_road*emissivity_building*(1-sky_view_factor_road)*planck_radiance - emissivity_building*emissivity_road*(1-emissivity_building)*(1-sky_view_factor_road)*(1-2*sky_view_factor_wall)*planck_radiance - (emissivity_road**2)*(1-emissivity_building)*(1-sky_view_factor_road)*sky_view_factor_wall*planck_radiance
        wall_radiance = emissivity_building*planck_radiance - emissivity_building*sky_view_factor_wall*emissivity_road*planck_radiance - (emissivity_building**2)*(1-2*sky_view_factor_wall)*planck_radiance - (emissivity_building**2)*(1-emissivity_building)*((1-2*sky_view_factor_wall)**2)*planck_radiance - (emissivity_building**2)*(1-emissivity_road)*sky_view_factor_wall*(1-sky_view_factor_road)*planck_radiance - emissivity_building*(1-emissivity_building)*sky_view_factor_wall*(1-2*sky_view_factor_wall)*emissivity_road*planck_radiance
        surface_spectral_radiance = total_road_area*road_radiance + total_wall_area*wall_radiance + total_roof_area*planck_radiance + total_green_area*planck_radiance   # this actually isnt radiance, it is power per solid angle per frequency or something
        boundary_spectral_radiance = (surface_spectral_radiance * exp_optical_depth_city) + (city_area * planck_spectrum(absorption_frequencies[i], boundary_temp) * (1 - exp_optical_depth_city))
        spectral_radiance_array[i] = (boundary_spectral_radiance * exp_optical_depth_atm) + (city_area * planck_spectrum(absorption_frequencies[i], trop_temp) * (1 - exp_optical_depth_atm))
    spectral_irradiance_array = np.pi * spectral_radiance_array # this is actually power per frequency now
    #CHECK IF SOLID ANGLE CONVERSION ABOVE IS CORRECT
    #Integrate over frequency:
    earth_power_co2 = simpson(spectral_irradiance_array, absorption_frequencies)

    # integrate other parts of earth spectrum: replace this with actual data at some point?
    frequencies_section_1 = np.arange(min_freq, absorption_frequencies[0], freq_step_size)
    SI_1 = np.zeros(len(frequencies_section_1))
    for i in range(len(frequencies_section_1)):
        planck_radiance = planck_spectrum(frequencies_section_1[i], urban_temp)
        road_radiance = emissivity_road*planck_radiance - emissivity_road*emissivity_building*(1-sky_view_factor_road)*planck_radiance - emissivity_building*emissivity_road*(1-emissivity_building)*(1-sky_view_factor_road)*(1-2*sky_view_factor_wall)*planck_radiance - (emissivity_road**2)*(1-emissivity_building)*(1-sky_view_factor_road)*sky_view_factor_wall*planck_radiance
        wall_radiance = emissivity_building*planck_radiance - emissivity_building*sky_view_factor_wall*emissivity_road*planck_radiance - (emissivity_building**2)*(1-2*sky_view_factor_wall)*planck_radiance - (emissivity_building**2)*(1-emissivity_building)*((1-2*sky_view_factor_wall)**2)*planck_radiance - (emissivity_building**2)*(1-emissivity_road)*sky_view_factor_wall*(1-sky_view_factor_road)*planck_radiance - emissivity_building*(1-emissivity_building)*sky_view_factor_wall*(1-2*sky_view_factor_wall)*emissivity_road*planck_radiance
        surface_spectral_radiance = total_road_area*road_radiance + total_wall_area*wall_radiance + total_roof_area*planck_radiance + total_green_area*planck_radiance   # this actually isnt radiance, it is power per solid angle per frequency or something
        SI_1[i] = np.pi*surface_spectral_radiance
    earth_power_1 = simpson(SI_1, frequencies_section_1)

    frequencies_section_3 = np.arange(absorption_frequencies[-1], max_freq, freq_step_size)
    SI_3 = np.zeros(len(frequencies_section_3))
    for i in range(len(frequencies_section_3)):
        planck_radiance = planck_spectrum(frequencies_section_3[i], urban_temp)
        road_radiance = emissivity_road*planck_radiance - emissivity_road*emissivity_building*(1-sky_view_factor_road)*planck_radiance - emissivity_building*emissivity_road*(1-emissivity_building)*(1-sky_view_factor_road)*(1-2*sky_view_factor_wall)*planck_radiance - (emissivity_road**2)*(1-emissivity_building)*(1-sky_view_factor_road)*sky_view_factor_wall*planck_radiance
        wall_radiance = emissivity_building*planck_radiance - emissivity_building*sky_view_factor_wall*emissivity_road*planck_radiance - (emissivity_building**2)*(1-2*sky_view_factor_wall)*planck_radiance - (emissivity_building**2)*(1-emissivity_building)*((1-2*sky_view_factor_wall)**2)*planck_radiance - (emissivity_building**2)*(1-emissivity_road)*sky_view_factor_wall*(1-sky_view_factor_road)*planck_radiance - emissivity_building*(1-emissivity_building)*sky_view_factor_wall*(1-2*sky_view_factor_wall)*emissivity_road*planck_radiance
        surface_spectral_radiance = total_road_area*road_radiance + total_wall_area*wall_radiance + total_roof_area*planck_radiance + total_green_area*planck_radiance   # this actually isnt radiance, it is power per solid angle per frequency or something
        SI_3[i] = np.pi*surface_spectral_radiance
    earth_power_3 = simpson(SI_3, frequencies_section_3)
    
    total_output_power_trial[k] = earth_power_1 + earth_power_co2 + earth_power_3
    print(f"{k+1} trial calculated")

assert total_output_power_trial[0] < total_input_power
assert total_output_power_trial[1] > total_input_power
iteration = 0

while abs(error) > relative_tolerance * total_input_power:
    urban_temp = (trial_temps[0] + trial_temps[1]) / 2
    spectral_radiance_array = np.empty(length_of_HITRAN_filtered)
    z_1 = ((boltzmann * urban_temp) / (g * average_mass_air_molecule) ) * (boundary_height/atm_height)
    boundary_temp = urban_temp + 0.00649 * z_1 * math.log(1 - 0.75,10)
    z_2 = ((boltzmann * urban_temp) / (g * average_mass_air_molecule) ) * ((atm_height - boundary_height)/atm_height)
    trop_temp = boundary_temp + 0.00649 * z_2 * math.log(1 - 0.75,10)
    atm_temp = urban_temp # yep this is a poor model assuming isothermal
    city_number_density_CO2 = CO2_ppm_city * atm_pressure/(boltzmann*atm_temp)
    atm_number_density_CO2 = CO2_ppm * atm_pressure/(boltzmann*atm_temp)
    for i in range(length_of_HITRAN_filtered):
        optical_depth_city = city_number_density_CO2 * cross_section_co2[i] * z_1
        optical_depth_atm = atm_number_density_CO2 * cross_section_co2[i] * z_2
        exp_optical_depth_city = np.exp( -1 * optical_depth_city)
        exp_optical_depth_atm = np.exp( -1 * optical_depth_atm)
        planck_radiance = planck_spectrum(absorption_frequencies[i], urban_temp)
        road_radiance = emissivity_road*planck_radiance - emissivity_road*emissivity_building*(1-sky_view_factor_road)*planck_radiance - emissivity_building*emissivity_road*(1-emissivity_building)*(1-sky_view_factor_road)*(1-2*sky_view_factor_wall)*planck_radiance - (emissivity_road**2)*(1-emissivity_building)*(1-sky_view_factor_road)*sky_view_factor_wall*planck_radiance
        wall_radiance = emissivity_building*planck_radiance - emissivity_building*sky_view_factor_wall*emissivity_road*planck_radiance - (emissivity_building**2)*(1-2*sky_view_factor_wall)*planck_radiance - (emissivity_building**2)*(1-emissivity_building)*((1-2*sky_view_factor_wall)**2)*planck_radiance - (emissivity_building**2)*(1-emissivity_road)*sky_view_factor_wall*(1-sky_view_factor_road)*planck_radiance - emissivity_building*(1-emissivity_building)*sky_view_factor_wall*(1-2*sky_view_factor_wall)*emissivity_road*planck_radiance
        surface_spectral_radiance = total_road_area*road_radiance + total_wall_area*wall_radiance + total_roof_area*planck_radiance + total_green_area*planck_radiance   # this actually isnt radiance, it is power per solid angle per frequency or something
        boundary_spectral_radiance = (surface_spectral_radiance * exp_optical_depth_city) + (city_area * planck_spectrum(absorption_frequencies[i], boundary_temp) * (1 - exp_optical_depth_city))
        spectral_radiance_array[i] = (boundary_spectral_radiance * exp_optical_depth_atm) + (city_area * planck_spectrum(absorption_frequencies[i], trop_temp) * (1 - exp_optical_depth_atm))
    spectral_irradiance_array = np.pi * spectral_radiance_array # this is actually power per frequency now
    #CHECK IF SOLID ANGLE CONVERSION ABOVE IS CORRECT
    #Integrate over frequency:
    earth_power_co2 = simpson(spectral_irradiance_array, absorption_frequencies)

    # integrate other parts of earth spectrum: replace this with actual data at some point?
    frequencies_section_1 = np.arange(min_freq, absorption_frequencies[0], freq_step_size)
    SI_1 = np.zeros(len(frequencies_section_1))
    for i in range(len(frequencies_section_1)):
        planck_radiance = planck_spectrum(frequencies_section_1[i], urban_temp)
        road_radiance = emissivity_road*planck_radiance - emissivity_road*emissivity_building*(1-sky_view_factor_road)*planck_radiance - emissivity_building*emissivity_road*(1-emissivity_building)*(1-sky_view_factor_road)*(1-2*sky_view_factor_wall)*planck_radiance - (emissivity_road**2)*(1-emissivity_building)*(1-sky_view_factor_road)*sky_view_factor_wall*planck_radiance
        wall_radiance = emissivity_building*planck_radiance - emissivity_building*sky_view_factor_wall*emissivity_road*planck_radiance - (emissivity_building**2)*(1-2*sky_view_factor_wall)*planck_radiance - (emissivity_building**2)*(1-emissivity_building)*((1-2*sky_view_factor_wall)**2)*planck_radiance - (emissivity_building**2)*(1-emissivity_road)*sky_view_factor_wall*(1-sky_view_factor_road)*planck_radiance - emissivity_building*(1-emissivity_building)*sky_view_factor_wall*(1-2*sky_view_factor_wall)*emissivity_road*planck_radiance
        surface_spectral_radiance = total_road_area*road_radiance + total_wall_area*wall_radiance + total_roof_area*planck_radiance + total_green_area*planck_radiance   # this actually isnt radiance, it is power per solid angle per frequency or something
        SI_1[i] = np.pi*surface_spectral_radiance
    earth_power_1 = simpson(SI_1, frequencies_section_1)

    frequencies_section_3 = np.arange(absorption_frequencies[-1], max_freq, freq_step_size)
    SI_3 = np.zeros(len(frequencies_section_3))
    for i in range(len(frequencies_section_3)):
        planck_radiance = planck_spectrum(frequencies_section_3[i], urban_temp)
        road_radiance = emissivity_road*planck_radiance - emissivity_road*emissivity_building*(1-sky_view_factor_road)*planck_radiance - emissivity_building*emissivity_road*(1-emissivity_building)*(1-sky_view_factor_road)*(1-2*sky_view_factor_wall)*planck_radiance - (emissivity_road**2)*(1-emissivity_building)*(1-sky_view_factor_road)*sky_view_factor_wall*planck_radiance
        wall_radiance = emissivity_building*planck_radiance - emissivity_building*sky_view_factor_wall*emissivity_road*planck_radiance - (emissivity_building**2)*(1-2*sky_view_factor_wall)*planck_radiance - (emissivity_building**2)*(1-emissivity_building)*((1-2*sky_view_factor_wall)**2)*planck_radiance - (emissivity_building**2)*(1-emissivity_road)*sky_view_factor_wall*(1-sky_view_factor_road)*planck_radiance - emissivity_building*(1-emissivity_building)*sky_view_factor_wall*(1-2*sky_view_factor_wall)*emissivity_road*planck_radiance
        surface_spectral_radiance = total_road_area*road_radiance + total_wall_area*wall_radiance + total_roof_area*planck_radiance + total_green_area*planck_radiance   # this actually isnt radiance, it is power per solid angle per frequency or something
        SI_3[i] = np.pi*surface_spectral_radiance
    earth_power_3 = simpson(SI_3, frequencies_section_3)
    
    total_output_power = earth_power_1 + earth_power_co2 + earth_power_3
    if total_output_power < total_input_power:
        trial_temps[0] = urban_temp
    if total_output_power > total_input_power:
        trial_temps[1] = urban_temp
    error = total_output_power - total_input_power
    iteration += 1
    print(f"{iteration} iteration calculated with temperature {urban_temp} K")

print('urban input', total_input_power)
print('urban output', total_output_power)
print('urban equilibrium temp', urban_temp)

spectral_irradiance_array = spectral_irradiance_array
power_per_freq_1 = SI_1
power_per_freq_3 = SI_3
power_per_freq = np.append(power_per_freq_1, spectral_irradiance_array)
urban_power_per_freq = np.append(power_per_freq, power_per_freq_3)
freq_sections = np.append(frequencies_section_1, absorption_frequencies)
urban_freq_sections = np.append(freq_sections, frequencies_section_3)

#multiple greenhouse gases???









# Rural:
#parameters for loop:
relative_tolerance = 1e-4
error = np.inf
trial_temps = np.array([100, 400], dtype = 'float')
freq_step_size = 10**12
min_freq = 10**11
max_freq = 10**14

total_output_power_trial = np.array([0, 0])
for k in range(len(trial_temps)):
    rural_temp = trial_temps[k]
    spectral_radiance_array = np.empty(length_of_HITRAN_filtered)
    z_1 = ((boltzmann * rural_temp) / (g * average_mass_air_molecule) )
    trop_temp = rural_temp + 0.00649 * z_1 * math.log(1 - 0.75,10)
    atm_temp = rural_temp # yep this is a poor model assuming isothermal
    atm_number_density_CO2 = CO2_ppm * atm_pressure/(boltzmann*atm_temp)
    for i in range(length_of_HITRAN_filtered):
        optical_depth_atm = atm_number_density_CO2 * cross_section_co2[i] * z_1
        exp_optical_depth_atm = np.exp( -1 * optical_depth_atm)
        spectral_radiance_array[i] = (city_area * planck_spectrum(absorption_frequencies[i], rural_temp) * exp_optical_depth_atm) + (city_area * planck_spectrum(absorption_frequencies[i], trop_temp) * (1 - exp_optical_depth_atm))
    spectral_irradiance_array = np.pi * spectral_radiance_array # this is actually power per frequency now
    #CHECK IF SOLID ANGLE CONVERSION ABOVE IS CORRECT
    #Integrate over frequency:
    earth_power_co2 = simpson(spectral_irradiance_array, absorption_frequencies)

    # integrate other parts of earth spectrum: replace this with actual data at some point?
    frequencies_section_1 = np.arange(min_freq, absorption_frequencies[0], freq_step_size)
    SI_1 = np.zeros(len(frequencies_section_1))
    for i in range(len(frequencies_section_1)):
        planck_radiance = planck_spectrum(frequencies_section_1[i], rural_temp)
        surface_spectral_radiance = planck_radiance * city_area  # this actually isnt radiance, it is power per solid angle per frequency or something
        SI_1[i] = np.pi*surface_spectral_radiance
    earth_power_1 = simpson(SI_1, frequencies_section_1)

    frequencies_section_3 = np.arange(absorption_frequencies[-1], max_freq, freq_step_size)
    SI_3 = np.zeros(len(frequencies_section_3))
    for i in range(len(frequencies_section_3)):
        planck_radiance = planck_spectrum(frequencies_section_3[i], rural_temp)
        surface_spectral_radiance = planck_radiance * city_area  # this actually isnt radiance, it is power per solid angle per frequency or something
        SI_3[i] = np.pi*surface_spectral_radiance
    earth_power_3 = simpson(SI_3, frequencies_section_3)
    
    total_output_power_trial[k] = earth_power_1 + earth_power_co2 + earth_power_3
    print(f"{k+1} trial calculated")

assert total_output_power_trial[0] < rural_input_power
assert total_output_power_trial[1] > rural_input_power
iteration = 0

while abs(error) > relative_tolerance * rural_input_power:
    rural_temp = (trial_temps[0] + trial_temps[1]) / 2
    spectral_radiance_array = np.empty(length_of_HITRAN_filtered)
    z_1 = ((boltzmann * rural_temp) / (g * average_mass_air_molecule) )
    trop_temp = rural_temp + 0.00649 * z_1 * math.log(1 - 0.75,10)
    atm_temp = rural_temp # yep this is a poor model assuming isothermal
    atm_number_density_CO2 = CO2_ppm * atm_pressure/(boltzmann*atm_temp)
    for i in range(length_of_HITRAN_filtered):
        optical_depth_atm = atm_number_density_CO2 * cross_section_co2[i] * z_1
        exp_optical_depth_atm = np.exp( -1 * optical_depth_atm)
        spectral_radiance_array[i] = (city_area * planck_spectrum(absorption_frequencies[i], rural_temp) * exp_optical_depth_atm) + (city_area * planck_spectrum(absorption_frequencies[i], trop_temp) * (1 - exp_optical_depth_atm))
    spectral_irradiance_array = np.pi * spectral_radiance_array # this is actually power per frequency now
    #CHECK IF SOLID ANGLE CONVERSION ABOVE IS CORRECT
    #Integrate over frequency:
    earth_power_co2 = simpson(spectral_irradiance_array, absorption_frequencies)

    # integrate other parts of earth spectrum: replace this with actual data at some point?
    frequencies_section_1 = np.arange(min_freq, absorption_frequencies[0], freq_step_size)
    SI_1 = np.zeros(len(frequencies_section_1))
    for i in range(len(frequencies_section_1)):
        planck_radiance = planck_spectrum(frequencies_section_1[i], rural_temp)
        surface_spectral_radiance = planck_radiance * city_area  # this actually isnt radiance, it is power per solid angle per frequency or something
        SI_1[i] = np.pi*surface_spectral_radiance
    earth_power_1 = simpson(SI_1, frequencies_section_1)

    frequencies_section_3 = np.arange(absorption_frequencies[-1], max_freq, freq_step_size)
    SI_3 = np.zeros(len(frequencies_section_3))
    for i in range(len(frequencies_section_3)):
        planck_radiance = planck_spectrum(frequencies_section_3[i], rural_temp)
        surface_spectral_radiance = planck_radiance * city_area  # this actually isnt radiance, it is power per solid angle per frequency or something
        SI_3[i] = np.pi*surface_spectral_radiance
    earth_power_3 = simpson(SI_3, frequencies_section_3)

    total_output_power = earth_power_1 + earth_power_co2 + earth_power_3
    if total_output_power < rural_input_power:
        trial_temps[0] = rural_temp
    if total_output_power > rural_input_power:
        trial_temps[1] = rural_temp
    error = total_output_power - rural_input_power
    iteration += 1
    print(f"{iteration} iteration calculated with temperature {rural_temp} K")

print('rural input', rural_input_power)
print('rural output', total_output_power)
print('rural equilibrium temp', rural_temp)

spectral_irradiance_array = spectral_irradiance_array
power_per_freq_1 = SI_1
power_per_freq_3 = SI_3
power_per_freq = np.append(power_per_freq_1, spectral_irradiance_array)
rural_power_per_freq = np.append(power_per_freq, power_per_freq_3)
freq_sections = np.append(frequencies_section_1, absorption_frequencies)
rural_freq_sections = np.append(freq_sections, frequencies_section_3)


UHI = urban_temp - rural_temp
print('UHI', UHI)

end_time = time.time()
print(f"Execution time: {end_time - start_time} seconds")

#plot this bad boy
import matplotlib as mpl
import matplotlib.font_manager
from IPython.core.display import HTML
mpl.rcParams['font.family'] = 'cmr10'
fig, ax = plt.subplots(figsize=(8, 4), dpi=150)

spectral_irradiance_array = spectral_irradiance_array
power_per_freq_1 = SI_1
power_per_freq_3 = SI_3
power_per_freq = np.append(power_per_freq_1, spectral_irradiance_array)
power_per_freq = np.append(power_per_freq, power_per_freq_3)
freq_sections = np.append(frequencies_section_1, absorption_frequencies)
freq_sections = np.append(freq_sections, frequencies_section_3)
ax.plot(urban_freq_sections / 10**12, urban_power_per_freq / city_area * 10**12, color = "#1F289C", label="Urban")
ax.plot(rural_freq_sections / 10**12, rural_power_per_freq / city_area * 10**12, color = "#1F9C30", label="Rural")
#ax.plot(freq_sections / 10**12, np.pi * planck_spectrum(freq_sections, urban_temp) * 10**12)

ax.set_xlabel("Frequency (THz)", fontsize=18, fontweight="bold")
ax.set_ylabel("Spectral flux density (W m$^{-2}$ THz$^{-1}$)", fontsize=18, fontweight="bold")
ax.tick_params(axis="both", which="major", labelsize=14, direction="in", length=6, width=1.2)
ax.tick_params(axis="both", which="minor", direction="in", length=3, width=1)
ax.minorticks_on()
#ax.grid(True, which="major", linestyle="--", alpha=0.5)
ax.legend(fontsize=16, facecolor = "#1F289C", framealpha = 0)
#ax.set_xlim(-1.5, 61)
fig.tight_layout()

plt.savefig("UHI_tests.png", dpi=150)
plt.show()