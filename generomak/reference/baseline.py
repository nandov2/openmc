import openmc
import numpy as np
import random as rand
import matplotlib.pyplot as plt
import matplotlib


#Problem 1
def cdf_sample_1(N,a):
  values = a*np.random.rand(1,N)
  mean = np.mean(values)
  std = np.std(values)
  var = np.var(values)
  var_mean = 1/(N-1)*1/N*(np.sum(values**2-mean**2))
  print(f'F1 with {N} samples \nmean is {mean} \nvariance is {var} \nvariance of mean is {var_mean} \nstandard deviation is {std}\n')
  return values, mean, var, var_mean, std

def cdf_sample_2(N,L):
  values = np.log((1-np.random.rand(1,N)))/(-L)
  mean = np.mean(values)
  std = np.std(values)
  var = np.var(values)
  var_mean = 1/(N-1)*1/N*(np.sum(values**2-mean**2))
  print(f'F2 with {N} samples \nmean is {mean} \nvariance is {var} \nvariance of mean is {var_mean} \nstandard deviation is {std}\n')
  return values, mean, var, var_mean, std

def cdf_sample_3(N,L):
  values = []
  for i in range(N):
    low = 0
    high = 10*np.sqrt(2/(L**2))
    rand = np.random.rand()
    guess = (high + low)/2
    f = 1 - L * guess * np.exp(-L*guess) - np.exp(-L*guess)
    while f < (rand-5e-5) or f > (rand+5e-5):
      guess = (high + low)/2
      f = 1 - L * guess * np.exp(-L*guess) - np.exp(-L*guess)
      if f > rand:
        high = guess
      else:
        low = guess

    values.append(guess)
  values = np.array(values)

  mean = np.mean(values)
  var = np.var(values)
  var_mean = 1/(N-1)*1/N*(np.sum(values**2-mean**2))
  std = np.std(values)
  print(f'F3 with {N} samples \nmean is {mean} \nvariance is {var} \nvariance of mean is {var_mean} \nstandard deviation is {std}\n')
  return values, mean, var, var_mean, std

def cdf_sample_4(N,a):
  values = np.tan(np.pi*np.random.rand(1,N))*1
  mean = np.mean(values)
  std = np.std(values)
  var = np.var(values)
  var_mean = 1/(N-1)*1/N*(np.sum(values**2-mean**2))
  print(f'F4 with {N} samples \nmean is {mean} \nvariance is {var} \nvariance of mean is {var_mean} \nstandard deviation is {std}\n')
  return values, mean, var, var_mean, std



values1_4, mean1_5, var1_4, var_mean1_4, sd1_4 = cdf_sample_1(10000,2)
fig,ax = plt.subplots()
ax.hist(values1_4.flatten(), bins=50)
ax.set_xlabel('X_Values')
ax.set_ylabel('Counts')
ax.set_title('Function 1')
plt.show()

values2_4, mean2_5, var2_4, var_mean2_4, sd2_4 = cdf_sample_2(10000,2)
fig,ax = plt.subplots()
ax.hist(values2_4.flatten(), bins=50)
ax.set_xlabel('X_Values')
ax.set_ylabel('Counts')
ax.set_title('Function 2')
plt.show()

values3_4, mean3_5, var3_4, var_mean3_4, sd3_4 = cdf_sample_3(10000,4)
fig,ax = plt.subplots()
ax.hist(values3_4.flatten(), bins=50)
ax.set_xlabel('X_Values')
ax.set_ylabel('Counts')
ax.set_title('Function 3')
plt.show()

values4_4, mean4_5, var4_4, var_mean4_4, sd4_4 = cdf_sample_4(10000,2)
fig,ax = plt.subplots()
ax.hist(values4_4.flatten(), bins=50)
ax.set_xlabel('X_Values')
ax.set_ylabel('Counts')
ax.set_title('Function 4')
plt.show()


values1_5, mean1_5, var1_5, var_mean1_5, sd1_5 = cdf_sample_1(100000,2)
values2_5, mean2_5, var2_5, var_mean2_5, sd2_5 = cdf_sample_2(100000,2)
# values3_5, mean3_5, var3_5, var_mean3_5, sd3_5 = cdf_sample_3(100000,4)
values4_5, mean4_5, var4_5, var_mean4_5, sd4_5 = cdf_sample_4(100000,2)

values1_6, mean1_6, var1_6, var_mean1_6, sd1_6 = cdf_sample_1(1000000,2)
values2_6, mean2_6, var2_6, var_mean2_6, sd2_6 = cdf_sample_2(1000000,2)
# values3_6, mean3_6, var3_6, var_mean3_6, sd3_6 = cdf_sample_3(1000000,4)
values4_6, mean4_6, var4_6, var_mean4_6, sd4_6 = cdf_sample_4(1000000,2)


#Problem 3

openmc.config['cross_sections'] = '/home/nandov2/nuclear_data/endfb-vii.1-hdf5/cross_sections.xml'
model = openmc.Model()

tungsten = openmc.Material(name='tungsten')
iron = openmc.Material(name='iron')
LiF = openmc.Material(name='LiF')
BeF2 = openmc.Material(name='BeF2')
FLiBe = openmc.Material(name="FLiBe")
beryllium = openmc.Material(name='beryllium')

tungsten.add_element('W', 1.0, 'ao')
tungsten.set_density('g/cm3', 19.0)

iron.add_element('Fe', 1.0, 'ao')
iron.set_density('g/cm3', 8.0)

LiF.add_element('Li', 1.0, 'ao')
LiF.add_element('F', 1.0, 'ao')
LiF.set_density('g/cm3', 2.635)
BeF2.add_element('Be', 1.0, 'ao')
BeF2.add_element('F', 2.0, 'ao')
BeF2.set_density('g/cm3', 1.99)


FLiBe = openmc.Material(name="FLiBe")
FLiBe.add_element('Li', 0.67, 'ao')
FLiBe.add_element('Be', 0.33, 'ao')
FLiBe.add_element('F', 0.67 + 2*0.33, 'ao')  # 1.33
FLiBe.set_density('g/cm3', 1.94)

beryllium.add_element('Be', 1.0, 'ao')
beryllium.set_density('g/cm3', 1.85)

a = 400 #major radius in cm
b = 175 #minor axis parallel to rev
c = 100 #minor axis perpendicular to rev

plasma_p = openmc.ZTorus(a = a, b = b, c = c) #plasma perimeter
first_wall_p = openmc.ZTorus(a = a, b = b+1, c = c+1) #first wall perimeter
inner_vac_p = openmc.ZTorus(a = a, b = b+2, c = c+2) #inner vacuum perimeter
coolant_chan_p = openmc.ZTorus(a = a, b = b+4, c = c+4) #coolant channel perimeter
neutron_mult_p = openmc.ZTorus(a = a, b = b+5, c = c+5) #neutron multiplier perimeter
outer_vac_p = openmc.ZTorus(a = a, b = b+7, c = c+7) #outer vacuum perimeter
blanket_p = openmc.ZTorus(a = a, b = b+107, c = c+107) #blanket perimeter
blanket_tank_p = openmc.ZTorus(a = a, b = b+110, c = c+110, boundary_type = 'vacuum') #blanket tank perimeter
# bounding_p = openmc.ZTorus(a = a, b = b+112, c = c+112, boundary_type='vacuum')  # Well outside torus


plasma = -plasma_p #plasma region
first_wall = +plasma_p & -first_wall_p #first wall region
inner_vac = +first_wall_p & -inner_vac_p #inner vacuum region
coolant_chan = +inner_vac_p & -coolant_chan_p #coolant channel region
neutron_mult = +coolant_chan_p & -neutron_mult_p #neutron multiplier region
outer_vac = +neutron_mult_p & -outer_vac_p #outer vacuum region
blanket = +outer_vac_p & -blanket_p #blanket region
blanket_tank = +blanket_p & -blanket_tank_p #blanket tank region
void = +blanket_tank_p

plasma_cell = openmc.Cell(region = plasma, fill = None)
first_wall_cell = openmc.Cell(region = first_wall, fill = tungsten)
inner_vac_cell = openmc.Cell(region = inner_vac, fill = iron)
coolant_chan_cell = openmc.Cell(region = coolant_chan, fill = FLiBe)
neutron_mult_cell = openmc.Cell(region = neutron_mult, fill = beryllium)
outer_vac_cell = openmc.Cell(region = outer_vac, fill = iron)
blanket_cell = openmc.Cell(region = blanket, fill = FLiBe)
blanket_tank_cell = openmc.Cell(region = blanket_tank, fill = iron)
outer_bound = openmc.Cell(region = void, fill = None)

all_cells = [plasma_cell,
    first_wall_cell,
    inner_vac_cell,
    coolant_chan_cell,
    neutron_mult_cell,
    outer_vac_cell,
    blanket_cell,
    blanket_tank_cell,
    outer_bound]

cell_names = ['plasma',
    'first_wall',
    'inner_vac',
    'coolant_chan',
    'neutron_mult',
    'outer_vac',
    'blanket',
    'blanket_tank',
    'outer_bound']

model.geometry = openmc.Geometry(
    all_cells
    )

#settings def
settings = openmc.Settings(run_mode = 'fixed source')
settings.particles = 1000
settings.batches = 100

source = openmc.IndependentSource()
source.space = openmc.stats.CylindricalIndependent(
    r=openmc.stats.Discrete([a], [1.0]),      # Fixed at r=400 cm
    phi=openmc.stats.Uniform(0, 2*np.pi),      # Uniform around the ring
    z=openmc.stats.Discrete([0.0], [1.0]),     # Fixed at z=0
    origin=(0.0, 0.0, 0.0)
)
source.energy = openmc.stats.Discrete([14e6],[1])
source.angle = openmc.stats.Isotropic()
settings.source = source
model.settings = settings

#define mesh filter
r_grid = np.linspace(200,600,101)
phi_grid = [0, 2*np.pi]
z_grid = np.linspace(-300,300,101)
mesh = openmc.CylindricalMesh(r_grid = r_grid, phi_grid = phi_grid, z_grid = z_grid)
volumes = mesh.volumes.squeeze()

mesh_filter = openmc.MeshFilter(mesh)
cell_filter = openmc.CellFilter(
    all_cells
)
spec_cell_filter = openmc.CellFilter([first_wall_cell, blanket_cell])
energy_filter = openmc.EnergyFilter.from_group_structure('CCFE-709')

flux_tally = openmc.Tally(name='flux_tally')
flux_tally.scores = ['flux']
flux_tally.filters = [mesh_filter]

spectrum_tally = openmc.Tally(name='spectrum_tally')
spectrum_tally.filters = [spec_cell_filter, energy_filter]
spectrum_tally.scores = ['flux']

tritium_tally = openmc.Tally(name='tritium_tally')
tritium_tally.filters = [cell_filter]
tritium_tally.scores = ['(n,Xt)']

heating_tally = openmc.Tally(name='heating_tally')
heating_tally.filters = [cell_filter]
heating_tally.scores = ['heating-local']

model.tallies = openmc.Tallies([tritium_tally, flux_tally, heating_tally, spectrum_tally])



#Usually, flux tally has units of n/[cm2*source_particle]
#Real flux = Real source rate * Flux tally
#In openmc, flux tally [n*cm/source_particle] : Source * Flux tally / Volume
sp_file = model.run()

real_source = 500 * 6.214*10**18 / 14.1 # MW : MJ/s * MeV/MJ / (MeV/Neutron) : [Neutrons / s]
print(f'Source Strength for 500MW is {real_source} Neutrons/s ')
with openmc.StatePoint(sp_file) as sp:
    #part b
    tritium_data = sp.get_tally(name = 'tritium_tally')

    tritium_data *= real_source
    tritium_mean = tritium_data.mean.flatten()
    tritium_std = tritium_data.std_dev.flatten()
    tritium_rel_error = tritium_std / tritium_mean * 100
    print("\n" + "="*90)
    print(f"{'Region Name':<25} {'TBR':<18}{'Tritium (yr-kg)':<18} {'Rel. Error (%)':<15}")
    print("="*90)

    total_tbr = 0
    total_tritium = 0
    for i, name in enumerate(cell_names):
        tbr = tritium_mean[i] / real_source
        total_tbr += tbr

        tritium = tritium_mean[i] / (6.023*10**23) * 3.023 / 1000 *60 *60 *24 * 365
        total_tritium += tritium

        print(f"{name:<25} {tbr:<18.7f} {tritium:<18.7f} {tritium_rel_error[i]:<15.2f}")

    print(f'TBR is {total_tbr}\n')
    print(f'Total Tritium Produced in One Year is {total_tritium} kg')


    #part c
    r_edge = mesh.r_grid
    z_edge = mesh.z_grid
    r_grid, z_grid = np.meshgrid(r_edge,z_edge, indexing = 'ij')
    r_grid = np.linspace(200,600,101)
    z_grid = np.linspace(-300,300,101)
    flux_data = sp.get_tally(name = 'flux_tally')
    flux_data = flux_data.get_reshaped_data(expand_dims = True).squeeze()
    flux_data = flux_data[:,:]
    volumes = mesh.volumes.squeeze()
    flux_data /= volumes[:,:]
    flux_data *= real_source

    fig, ax = plt.subplots(figsize=(10, 10))
    flux_data +=1e-10
    im = ax.pcolormesh(r_grid, z_grid, flux_data, shading = 'flat',
                       cmap='plasma', norm=matplotlib.colors.LogNorm(vmin = 1e12, vmax = flux_data.max()))
    ax.set_xlabel('R (cm)')
    ax.set_ylabel('Z (cm)')
    ax.set_title('Neutron Flux Distribution (n/cm²/s)')
    cbar = plt.colorbar(im, ax=ax)
    cbar.set_label('Flux (n/cm²/s)')
    plt.savefig('Neutron Flux Pt C')
    plt.show()


    #part d
    tally_data = sp.get_tally(name = 'spectrum_tally')
    flux_data = tally_data.get_reshaped_data(expand_dims=True).squeeze()
    flux_data *= real_source
    e_values = tally_data.find_filter(openmc.EnergyFilter).values


    def torus_volume(a, b, c):
        return 2 * np.pi**2 * a * b * c

    volumes = np.array([
        torus_volume(a+1, b+1, c+1) - torus_volume(a, b, c),      # First wall
        torus_volume(a+107, b+107, c+107) - torus_volume(a+7, b+7, c+7)  # Blanket
    ], dtype=float)  # Explicitly set dtype to float

    flux_data /= volumes[:,np.newaxis]


    fig, ax = plt.subplots(figsize=(10, 6))
    ax.plot(e_values[:-1], flux_data[0, :], drawstyle='steps-post',
            label='First Wall', linewidth=2)
    ax.plot(e_values[:-1], flux_data[1, :], drawstyle='steps-post',
            label='Bulk Blanket', linewidth=2)
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.set_xlabel('Energy (eV)')
    ax.set_ylabel('Flux (n·cm/source neutron/s)')
    ax.set_title('Neutron Flux Spectrum')
    ax.legend()
    ax.grid(True, alpha=0.3)
    plt.savefig('Neutron Flux Spectrum Pt D')

    plt.show()


    #part e
    heating_data = sp.get_tally(name = 'heating_tally')

    heating_data *= real_source
    heating_mean = heating_data.mean.flatten()
    heating_std = heating_data.std_dev.flatten()
    heating_rel_error = heating_std / heating_mean * 100
    print("\n" + "="*90)
    print(f"{'Region Name':<25} {'Heating (MW)':<18} {'Rel. Error (%)':<15}")
    print("="*90)

    total_heating = 0
    for i, name in enumerate(cell_names):
        heating = heating_mean[i] * 1.602e-25 #MW
        total_heating += heating

        print(f"{name:<25} {heating:<18.2f} {heating_rel_error[i]:<15.2f}")

    print(f'Total Heating is {total_heating} MW\n')
    print(f'The total heating exceeds the initial 500MW source due to energy released during exothermic reactions')
