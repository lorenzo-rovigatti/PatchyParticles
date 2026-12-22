# ![](patchy_particle.png) PatchyParticles ![](patchy_particle.png)

`PatchyParticles` is a code for perfoming Monte Carlo simulations of hard particles decorated with four patches modelled through the [Kern-Frenkel](http://www.sklogwiki.org/SklogWiki/index.php/Kern_and_Frenkel_patchy_model) pair interaction potential. The code accompanies the Colloquium paper [How to simulate patchy particles](https://doi.org/10.1140/epje/i2018-11667-x), *Eur. Phys. J. E* (2018) **41**: 59, and it is *educational* in the sense that it is meant to be read as much as meant to be used.

Compared to the version described in the paper, this version also supports:

* [mixtures of particles with coloured patches](#coloured-patches-and-mixtures), where only patches of compatible colours can bind;
* a [three-body potential](#three-body-potential) that acts on patches involved in more than one bond;
* [distorted tetrahedral particles](#particle-geometry);
* biased successive umbrella sampling, and umbrella sampling along the size of the largest crystalline cluster;
* a [crystalline order parameter](#crystalline-order-parameter).

## Compilation

`PatchyParticles` does not require any dependencies but a C compiler, the standard C library and GNU's `make`. The default compiler, specified in the `makefile` file, is gcc, but the code can be compiled with icc as well. The compilation has been tested with gcc >= 4.8 and icc >= 13.

In order to compile the code it is sufficient to launch make within the main folder: 

	$ make 

Depending on the platform, it might be necessary to explicitly pass the makefile to `make`. This can be done by issuing

	$ make -f makefile

The code can be compiled with icc with the command 

	$ make -f makefile.icc
	
The default behaviour is to compile `PatchyParticles` with full optimisations enabled (that is, with the options `-O3 -ffast-math -DNDEBUG` or `-fast -DNDEBUG` if the code is compiled with gcc or icc, respectively). The code can also be compiled with optimisations and debug flags (`make g=1`) or with debug flags only (`make dbg=1`).

At the end of the compilation stage there will be three executables: `PatchyParticles`, `generator` and `PatchyParticles_gibbs`. The latter runs Gibbs ensemble simulations and is not covered here. Use `make all` to compile the first two only.

## Usage

The `PatchyParticles` program takes one mandatory argument, the input file. The syntax of the file is quite simple, as it is just a list of "key = value" lines. The [next section](#input-file) has a list of mandatory options. The Examples folder contains some simple input files that can be used as starting points. 

The `generator` binary can be used to generate initial configurations of N particles at density ρ, with ρ < 0.7. It requires two arguments (an integer for N and a decimal number for ρ). The program prints the configuration in a new file named `generated.rrr`. The generator knows nothing about species: to simulate a mixture you also have to write a [species file](#species-file).

## Input file

Lines starting with `#` are ignored. Please refer to the input files in the `Examples` folder for common values. Unless stated otherwise, the options listed in the first four sections are mandatory whenever they apply to the chosen ensemble and dynamics.

### Simulation options

* `Dynamics = <int>`: use 0 for rototranslations, 1 for VMMC and 2 for AVB.
* `Ensemble = <int>`: the available ensembles are
	* 0: NVT
	* 1: Grand Canonical (muVT)
	* 3: Successive Umbrella Sampling (SUS). Note that the histogram of the number of particles is currently not printed: use ensemble 4 to compute it
	* 4: Biased Successive Umbrella Sampling (BSUS)
	* 5: NPT
	* 7: NPT with umbrella sampling on the size of the largest crystalline cluster
* `Temperature = <float>`: temperature of the simulation, in units of the patch-patch bond.
* `Steps = <int>`: length of the simulation, in Monte Carlo steps.
* `Seed = <int>`: seed of the random number generator. Optional, by default it is set from the current time.

### Input/output options

* `Initial_conditions_file = <string>`: initial configuration.
* `Print_every = <int>`: output frequency for energy, density, acceptances and bonds.
* `Save_every = <int>`: output frequency for configurations.
* `Configuration_folder = <string>`: name of the folder where configuration files will be stored. The folder must exist.

### Kern-Frenkel options

* `KF_delta = <float>`: Radial width of the Kern-Frenkel patches.
* `KF_cosmax = <float>`: Angular width of the Kern-Frenkel patches.

### Monte Carlo moves options

* `Disp_max = <float>`: maximum trial displacement for translations.
* `Theta_max = <float>`: maximum trial angular displacement for rotations, in radians.
* `vmmc_max_move = <float>`: maximum allowed displacement for VMMC moves: if a vmmc move attempts to move a particle for more than this value, the move will be rejected.
* `vmmc_max_cluster = <int>`: maximum cluster size for VMMC moves: if a vmmc move attempts to move more than this number of particles, the move will be rejected.
* `avb_p = <float>`: if `Dynamics = 2`, the probability of attempting a regular rototranslation. AVB moves are attempted with probability `1 - avb_p`. Optional, defaults to 0.5.

### Ensemble-specific options

Grand Canonical, SUS and BSUS simulations:

* `Activity = <float>`: activity of the particles. In BSUS simulations of mixtures the same value is used for all species.
* `GC_N_max = <int>`: maximum number of particles, above which the simulation will be stopped. Grand Canonical simulations only.
* `Umbrella_sampling_min = <int>` and `Umbrella_sampling_max = <int>`: minimum and maximum number of particles. The initial configuration must be within this range. SUS and BSUS only.
* `Umbrella_sampling_folder = <string>`: name of the (existing) folder where the BSUS output will be stored. SUS and BSUS only.
* `Initial_bsus_file = <string>`: collection matrix used to initialise the bias, in the format of the `last_bsus_collect.dat` file printed by a previous simulation with the same particle range. BSUS only, optional.

NPT simulations (ensembles 5 and 7):

* `P = <float>`: pressure of the simulation, in units of the patch-patch bond over the cube of the particle diameter.
* `rescale_factor_max = <float>`: maximum trial displacement for volume changes. The proposed new volume is computed as `ln_final_V = log(initial_V) + (R - 0.5)*rescale_factor_max`, where `R` is a `[0, 1]` number extracted from a uniform distribution. Each move changes a single side of the box.
* `Piston_direction = <int>`: the side of the box changed by volume moves (0, 1 or 2 for x, y or z). Optional, by default the side is chosen at random for each move.

All the other ensembles support an additional move that changes the shape of the box:

* `Lx_move = <int>`: if set to 1, enable a move that changes the Lx side of the box while keeping the volume and the `Ly / Lz` ratio constant. Optional, defaults to 0.
* `Lx_change_max = <float>`: maximum trial changes for the `Lx` box side.
* `Lyz_min = <float>` and `Lyz_max = <float>`: minimum and maximum values allowed for `Ly` and `Lz`. These are absolute lengths, **not** fractions of the initial box side, and the initial `Ly` must lie between them.

Umbrella sampling on the crystalline cluster size (ensemble 7), which also requires the NPT and [order parameter](#crystalline-order-parameter) options:

* `US_OP_0 = <float>`: reference cluster size of the bias.
* `US_MIN_OP = <float>` and `US_MAX_OP = <float>`: minimum and maximum cluster size. The initial configuration must be within this range.
* `US_bias_type = <int>`: use 1 for a bias that has the functional form of the classical nucleation theory barrier, any other value for a harmonic one.
* `US_harmonic_amplitude = <float>`: strength of the bias. For the harmonic bias this is the spring constant, for the nucleation one it is the chemical potential difference between the two phases divided by the temperature, with `US_OP_0` being the critical size.
* `US_steps = <int>`: required but currently unused, since the length of each trajectory is fixed to 5 NPT sweeps.
* `Pn_prefix`, `Nn_prefix` and `Nc_unconstrained_prefix`: prefixes of the [histogram files](#output-files). Optional, they default to `Pn_`, `Nn_` and `Br_`. Use `none` to disable the output of a histogram.

### Some useful non-mandatory options

* `Energy_file = <string>`: name of the output file for the energy. Defaults to `energy.dat`.
* `Density_file = <string>`: name of the output file for the density. Defaults to `density.dat`.
* `Acceptance_file = <string>`: name of the output file for the acceptance probabilities. Defaults to `acceptance.dat`.
* `Configuration_last = <string>`: name of the last configuration file, printed with frequencies `Print_every` and `Save_every` and at the end of the simulation. Defaults to `last.rrr`.
* `Specie_last = <string>`: name of the last species file. Defaults to `last_specie.rrr`.
* `Save_also_as_mgl = <int>`: if not 0, PatchyParticles will output an additional mgl file, which can be directly visualised with [cogli1](https://sourceforge.net/projects/cogli1/), whenever configurations are printed. Defaults to 0.
* `Print_bonds = <int>`: if not 0, print the list of bonded neighbours of each particle. Available in NVT simulations only. Defaults to 0.
* `Bonds_folder = <string>`: name of the (existing) folder where the bond files will be stored. Mandatory if `Print_bonds` is enabled.
* `Restart_step_counter = <int>`: true by default, if set to false (0) will restart the simulation from the time step found in the initial configuration file and append the energy, density and acceptance output to their respective files.
* `Log_file = <string>`: if the input file contains this option, PatchyParticles will write its log messages to the specified file as well as to the standard error.

## Interaction potential

Particles are hard spheres of unit diameter decorated with four patches. Two particles are bonded if their distance is smaller than `1 + KF_delta`, and if the line connecting their centres passes through a patch on each particle and those two patches can bind. Each bond contributes -1 to the energy. By default all particles are identical and any two patches can bind.

### Particle geometry

By default patches are arranged on the vertices of a regular tetrahedron. A distorted geometry can be selected with the following options:

* `Distorted_tetrahedra = <int>`: set to 1 to enable it. Defaults to 0.
* `Distortion_angle_acceptor = <float>`: **half** of the angle between patches 0 and 2, in radians.
* `Distortion_angle_donor = <float>`: **half** of the angle between patches 1 and 3, in radians.

The regular tetrahedron corresponds to both angles being ≈ 0.9553. The names of the options do not have any effect on the interaction: use colours to make donors bind to acceptors only.

### Coloured patches and mixtures

Particles can belong to different species. Each species assigns a colour to each of its four patches, and two patches can bind only if their colours are declared as interacting. Species, patches and colours are all identified by integers starting from 0. This feature is enabled by setting **both** these options:

* `Initial_colors_file = <string>`: the file defining species and colours.
* `Initial_species_file = <string>`: the file containing the species of each particle.

If either is missing, the other is ignored and the simulation is run with a single species with identical patches.

#### Colours file

The file contains two types of lines:

* `B(c1,c2)`: patches of colour `c1` can bind to patches of colour `c2`. The order is irrelevant and each pair must be listed only once. Use `B(c,c)` for a self-interacting colour. A colour can appear in more than one pair.
* `C(s,p,c)`: patch `p` of species `s` has colour `c`. There must be exactly one line for each patch of each species.

Lines must not start with spaces, and lines starting with any other character are ignored. The number of species and of colours are determined by the largest indexes found in the `C` and `B` lines, respectively, so each colour used by a patch should not be larger than the largest one listed in the `B` lines.

For example, this file defines a binary mixture with four colours, where colour 0 binds to 1 and colour 2 binds to 3:

```
B(0,1)
B(2,3)
C(0,0,0)
C(0,1,1)
C(0,2,2)
C(0,3,3)
C(1,0,3)
C(1,1,2)
C(1,2,1)
C(1,3,0)
```

#### Species file

The first line contains the number of particles and the number of species, which must match the one in the colours file. It is followed by one line per particle containing its species, in the same order as in the configuration file. For example, for four particles of the mixture above:

```
4 2
0
1
0
1
```

At the end of the simulation the species of the particles are printed in the same format to the `Specie_last` file, which can thus be used, together with the last configuration, to start a new simulation.

#### Supported ensembles

Mixtures can be simulated at fixed composition (NVT and NPT, with any dynamics) or in the BSUS ensemble, where each insertion or removal acts on a species chosen at random. Grand Canonical and SUS simulations do not assign a species to the inserted particles and should be used with a single species only.

### Three-body potential

With narrow patches geometry alone guarantees that each patch is involved in at most one bond. This is the case if `sin(theta) < 1 / (2 * (1 + KF_delta))`, where `cos(theta) = KF_cosmax`. With wider patches multiple bonds per patch are possible and, by default, each contributes -1 to the energy.

* `Three_body = <int>`: set to 1 to enable the three-body potential. Defaults to 0.

The three-body potential adds a repulsion of +1 for each pair of bonds that share a patch. A patch involved in `n` bonds thus contributes `n(n - 1) / 2` to the energy, and the total energy is

	E = -(number of bonds) + sum over all patches of n(n - 1) / 2

As a result, a patch with two bonds has the same energy as a patch with a single bond (-2 + 1 = -1), so that a particle can replace the bonding partner of another one without having to break a bond first. Adding a third bond costs energy. The potential can be combined with coloured patches, and it has no effect if the single-bond-per-patch condition above is fulfilled.

The three-body potential is currently supported **only in NVT simulations** (`Ensemble = 0`, without `Lx_move`) with rototranslations or AVB (`Dynamics = 0` or `Dynamics = 2`). In particular:

* VMMC moves do not take the three-body term into account;
* moves that change the number of particles, the volume or the shape of the box do not update it correctly.

These combinations are not rejected at startup, but they yield wrong energies and usually stop with an `Energy check failed` error.

AVB moves only add particles to empty patches and only remove particles from patches with a single bond, whether the three-body potential is enabled or not. Patches with multiple bonds are sampled by the rototranslations, and therefore `avb_p` should always be larger than 0. Note that AVB can handle at most four bonds per patch.

## Crystalline order parameter

The code can identify crystalline particles through the bond-orientational order parameters and compute the size of the largest crystalline cluster. Two neighbours are connected if the normalised scalar product of their order parameter vectors is larger than a threshold, and a particle is crystalline if it has enough connections. The number of particles must be constant. The options are

* `Order_parameter_method = <int>`: set to 1 to enable the calculation. Defaults to 0, in which case the options below are ignored.
* `Order_parameter_code = <char>`: `q` for the local order parameters, `Q` for the ones averaged over the neighbours.
* `Order_parameter_l = <int>`: order of the spherical harmonics.
* `Order_parameter_neighbours_range = <float>`: maximum distance between neighbours.
* `Order_parameter_max_neighbours = <int>`: maximum number of neighbours considered for each particle.
* `Order_parameter_coherence_threshold = <float>`: threshold above which two neighbours are connected.
* `Order_parameter_solid_threshold = <int>`: minimum number of connections of a crystalline particle.
* `Order_parameter_file = <string>`: file where the size of the largest cluster is printed every `Print_every` steps. Optional.
* `Stop_at_crystalline_fraction = <float>`: stop the simulation when the fraction of particles in the largest cluster exceeds this value. Optional. Unless `Ensemble = 7`, it requires `Order_parameter_file`.

## Output files

A simulation will produce at least two files, which by default are `energy.dat` and `acceptance.dat`. In all ensembles but NVT there will also be a `density.dat` file. The first column of these files is the time step. The other columns are

* `energy.dat`: the energy per particle.
* `density.dat`: the number density, the number of particles and the number of particles of each species.
* `acceptance.dat`: the acceptance probabilities, see below.

The moves to which acceptance probabilities refer depend on the chosen ensemble and dynamics:

* `Dynamics = 0`: one column for the rototranslation acceptance
* `Dynamics = 1`: one column for the VMMC acceptance
* `Dynamics = 2`: two columns for the rototranslations and AVB acceptances

These are followed by the columns relative to the ensemble:

* `Ensemble = 1`, `3` or `4`: two columns for particle additions and deletions
* `Ensemble = 5`: one column for the volume moves
* `Ensemble = 7`: two columns for the volume moves and the umbrella sampling trajectories

If `Lx_move = 1` there is an additional last column for the acceptance of the box shape moves, and the three sides of the box are printed to `boxshape.dat`.

Other files are printed depending on the options:

* **Species**: the `Specie_last` file is always printed at the end of the simulation. BSUS simulations also print it, together with a `specie_<step>.rrr` file in the configuration folder, whenever configurations are saved.
* **Bonds** (`Print_bonds = 1`): `bonds_<step>.dat` files in the `Bonds_folder`. The first line is the number of particles, followed by two lines per particle: the first contains its index and its number of bonds, the second (which may be empty) the indexes of its bonded neighbours.
* **BSUS**: `bsus-<step>.dat` files in the `Umbrella_sampling_folder`, printed every `Save_every` steps. The two columns are the number of particles N and the logarithm of its probability at the given activity, up to an additive constant. The latest version is also printed to `last_bsus.dat`, while the collection matrix is printed to `last_bsus_collect.dat`, which can be used as `Initial_bsus_file`.
* **Cluster size umbrella sampling**: every `Save_every` steps three histograms are printed and reset: the size of the largest cluster (`Pn_<step>`), and the cluster size distribution with the bias (`Nn_<step>`) and after its removal (`Br_<step>`). The first line of each file is the number of samples.

## Configuration files

PatchyParticles uses plain-text configuration files to store some information about the system and the positions and orientations of each particle. The first (header) line contains the time step of the configuration, the number of particles and the size of the box along the x, y and z directions.

The remaining part of the file contains the orientations and positions of the particles. The information about each particle takes up three lines. The first two store the two upper rows of the orientation matrix, while the third is the position of a particle's centre of mass.

The species of the particles are not part of the configuration but are stored in a separate [species file](#species-file).

## Code organisation

We have tried to logically split the code up in modules. We have also tried to use naming conventions that make it easier to understand the purpose of each module, function and (to a lesser extent) variable. 

The code is commented lightly. However, we have tried to highlight what is done in the most important sections of the code. 

* The `main.c` file contains calls to the initialisation functions, the calculation of the initial energy, the main loop and calls to the cleanup functions.
* The general data structures used throughout the code, as well as some useful macros, are stored in the `defs.h` file.
* The `MC.c, MC.h` pair contains the main logic of the code. It manages the calculation of the energy, the particle rototranslations, the simulation of the different ensembles, *etc.* 
* The `avb.c, avb.h` and `vmmc.c, vmmc.h` pairs contain the data structures and functions pertaining to the Aggregation-Volume-Bias and Virtual-Move-Monte-Carlo moves that can be optionally enabled to speed up the calculations.
* The `cells.c, cells.h` pair contain the data structures and functions pertaining to the linked-lists used to keep track of the list of neighbours of each particle.
* The `utils.c, utils.h` pair contains commonly-used functions to work with vectors and matrices.
* The `system.c, system.h` pair contains the functions used to initialise and cleanup the main data structure (`System`).
* The `output.c, output.h` pair contains the functions used to initialise and cleanup the data structure responsible for printing the output (`Output`), as well as the functions that actually print most of the output.
* The `parse_input.c, parse_input.h` pair contains the data structures, logic and functions used by the code to parse the input file passed to `PatchyParticles`.
* The `order_parameters.c, order_parameters.h` pair contains the calculation of the crystalline order parameter.
* The `jr_sus.c, jr_sus.h` pair contains the histograms used by the umbrella sampling on the crystalline cluster size.
* The other `jr_*` files contain support data structures (vectors, linked and cell lists, clusters, *etc.*). Among these, the `jr_bilista.c, jr_bilista.h` pair is used to keep track of the patches affected by a move when the three-body potential is enabled.
* The `main_gibbs.c` file contains the main function of the Gibbs ensemble code.

The parts of the code that deal with the new interactions are:

* `MC_would_interact` in `MC.c` checks whether two particles overlap or are bonded, taking into account the colours of the patches.
* `MC_energy` in `MC.c` computes the two-body energy, while the `MC_energy_system`, `MC_energy_particle`, `MC_energy_old` and `MC_energy_new` functions also include the three-body term. The functions to be used are set in `MC_init`.
* `system_readColors` and `system_readSpecies` in `system.c` parse the colours and species files.
* `AVBMC_dynamics_colors` in `avb.c` is the AVB move, generalised to coloured patches and to multiple bonds per patch.

## Acknowledgements

The code has been developed by Lorenzo Rovigatti (Dipartimento di Fisica, Sapienza University of Rome), John Russo (School of Mathematics, University of Bristol) and Flavio Romano (Dipartimento di Scienze Molecolari e Nanosistemi, Università Ca' Foscari di Venezia). Feel free to contact us if you have any questions/comments, and if you use the code in your project please consider adding a reference to the [`PatchyParticles` paper](https://doi.org/10.1140/epje/i2018-11667-x).
