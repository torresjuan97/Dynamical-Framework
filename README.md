# A unified dynamical framework for multi-forcing residual circulation in semi-enclosed basins

_Torres-Córdoba, J. Álvarez-Silva, Ó, & Valle-Levinson, A. (2026). A unified dynamical framework for multi-forcing residual circulation in semi-enclosed basins? XXX. https://doi.org/XXXXX_

## Overview
This repository contains the implementation of a unified dynamical framework for analyzing and visualizing residual circulation in semi-enclosed basins under multiple forcing mechanisms.

The framework introduces two complementary geometric representations:

* **Triangular Prism (PRISM) → for local forcings only**
* **Tetrahedral Diagram → for local + remote forcings**

These tools allow a **physically consistent, multi-dimensional classification** of estuarine and coastal systems based on the relative contribution of:

* Wind stress
* Tidal forcing
* Density (buoyancy) gradients
* Remote pressure gradients (shelf forcing)

## Scientific Background
Residual circulation in semi-enclosed basins arises from the interaction of multiple forcing mechanisms. Traditional frameworks have classified semi-enclosed basin using parameter spaces that compare competing pairs of processes, thereby limiting their generality in systems influenced simultaneously by multiple drivers.

This framework overcomes that limitation by:

* Representing multiple **forcings simultaneously in a unified geometric space**
* Using **non-dimensional number** to quantify the competition among forcings
* Providing a **consistent basis for comparison across different basins**

## Governing Dynamics
The framework is based on the tidally averaged along-basin momentum balance:
<img width="567" height="127" alt="image" src="https://github.com/user-attachments/assets/07c768bb-d82a-4ed5-bda3-6219db1843dc" />
</p>

* **Drivers:**
    * Barotropic pressure gradient (including remote forcing)
    * Baroclinic pressure gradient (density-driven)
    * Tidal stresses
* **Modifiers:**
    * Coriolis acceleration
    * Vertical friction

## Non-Dimensional Parameters

The relative importance of forcing mechanisms is quantified using:

* Wedderburn Number (We) → wind vs density
* Stress Number (Sr) → wind vs tide
* Densimetric Tidal Froude Number (Fr₀²) → tide vs density
* Ekman Number (Ek) → friction vs rotation

For the tetrahedral framework:

* Remote Wind Stress Number (Sr_RW)
* Remote Pressure Number (Rp)
* Remote Tidal Stress Number (Sr_RT)

## Triangular Prism
### Description
The PRISM representation visualizes the balance between three primary forcings:
* Wind
* Density
* Tides

in a **ternary diagram extended vertically by the Ekman number.**

### Key Features
* Base: **Ternary forcing space**
* Vertical axis: **Ekman number (dynamical depth)**
* Each point represents a **state of the system**
* Clouds of points represent **spatiotemporal variability**

### Interpretation
* Vertices → dominance of a single forcing
* Edges → two-forcing balance
* Interior → mixed regimes

## Tetrahedral Framework
### Description
The tetrahedral representation extends the PRISM framework by including:
* Remote pressure gradients as a fourth forcing

### Key Features
* Four vertices:
    * Wind
    * Density
    * Tide
    * Remote forcing
* Interior → full multi-forcing interaction
* **Ekman number represented by color shading**

### Interpretation
* Captures **shelf-estuary interactions**
* Enables classification of systems influenced by **external ocean dynamics**

### What This Repository Does
This repository provides tools to:

* Compute forcing magnitudes from physical inputs
* Calculate non-dimensional parameters
* Normalize forcing contributions
* Generate:
    * 3D **triangular prism plots**
    * 3D **tetrahedral diagrams**
* Visualize:
    * Dominant forcing regimes
    * Transitions between regimes
    * Variability as point clouds

### Inputs
**Common Inputs (PRISM & TETRAHEDRON)**
* Tidal velocity amplitude
* Tidal period
* Surface & bottom salinity
* Mean depth
* Wind speed
* Salt intrusion length
* Latitude
* Eddy viscosity
  
**Additional (Tetrahedron only)**
* Remote sea-level variation
* Remote length scale

### Outputs
* 3D visualizations (prism or tetrahedron)
* Structure containing:
    * Forcing magnitudes
    * Non-dimensional parameters
    * Log-scaled values
    * Normalized forcing contributions (%)
