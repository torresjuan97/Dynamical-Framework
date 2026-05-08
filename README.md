# A unified dynamical framework for multi-forcing residual circulation in semi-enclosed basins

_Torres-Córdoba, J. Álvarez-Silva, Ó, & Valle-Levinson, A. (2026). A unified dynamical framework for multi-forcing residual circulation in semi-enclosed basins? XXX. https://doi.org/XXXXX_

## Abstract
<p align="justify">
Residual circulation in semi-enclosed basins emerges from interacting wind, tidal, density-driven, and sometimes remote forcing, yet existing classifications typically compare only pairs of processes, limiting generality. We introduce a unified conceptual and quantitative dynamical framework that synthesizes estuarine and coastal dynamics into a coherent structure with broad applicability across semi-enclosed basins. A triangular prism represents the relative contributions of wind stress, tidal forcing, and density-driven pressure gradients, with vertices denoting asymptotic process dominance and the vertical axis defined by the Ekman number to capture frictional versus rotational effects. Pairwise interactions are quantified using established nondimensional parameters, including the Wedderburn, Stress, and densimetric tidal Froude numbers. For systems influenced by remote pressure gradients, the framework extends to a tetrahedral representation incorporating remote forcing as a fourth component, with Ekman number shown through color shading. This approach enables dynamically consistent comparisons of semi-enclosed basins across diverse regimes.
</p>

## Conceptual foundations and governing equations
Residual circulation in semi-enclosed basins results from the interaction between external and internal forcings acting within a geometrically constrained domain. External forcings impose momentum or pressure signal at the boundaries, whereas internal forcings arise from density structure and tidal dynamics within the basin. The resulting circulation reflects the balance among these processes and the mechanisms that redistribute momentum. This balance can be expressed formally through the tidally averaged along-basin (x) momentum equation. Under the hydrostatic and Boussinesq approximations, it can be written as (Valle-Levinson, 2021):

<p align="center">
<img width="567" height="127" alt="image" src="https://github.com/user-attachments/assets/07c768bb-d82a-4ed5-bda3-6219db1843dc" />
</p>

The overbar denotes tidal averaging. In this formulation, $g$ is gravitational acceleration, $\eta$ is free-surface elevation, and $\rho _0$ is a reference water density. $H$ denotes depth, and $\rho$ is variable water density; $f$ is the Coriolis parameter, and $A_Z$ is the vertical eddy viscosity. The variables $u$ and $v$ represent along- and cross-basin velocities, respectively. The vertical coordinate $z$ is positive upward.The equation separates terms that drive residual circulation (left-hand side) and terms that modify it (right-hand side).

Wind stress does not appear explicitly in the eaution because it enters through the surface boundary condition. Wind introduces horizontal momentum at the surface, which is transmitted vertically through friction.

* ## Triangular prism representation
<p align="justify">
The unified prism framework provides a geometric representation of the relative dominance of the three primary forcings in semi-enclosed basins: density gradients, tidal stress, and wind stress. The horizontal base of the prism is formulated in ternary coordinates (Figure 1b), in which each vertex (or corner) represents the asymptotic dominance of one forcing. At a vertex, one single mechanism accounts for the total dynamic forcing (100%), while the other two contributions are negligible. Interior locations represent regimes in which the three forcings coexist in different proportions. Shaded regions extending from each vertex indicate one-forcing dominance (80%) regions.
</p>

<img width="1916" height="762" alt="image" src="https://github.com/user-attachments/assets/29714d13-bdb8-400c-924e-1e576ff5bb49" />
</p>
<p align="justify">
   <strong>Figure 1.</strong> Triangular prism space of the unified dynamical framework for semi-enclosed basins.  a) Three-dimensional forcing (base) vs. Ekman space (vertical) in which the corners represent the relative dominance of wind (orange), density-gradients (blue), and tidal forcing (yellow). The vertical axis corresponds to the Ekman number (Ek, black). Shaded regions extending from each vertex indicate forcing dominance (80%). A red circle illustrates an example case, at one time and one location of the basin, affected by normalized forcing contributions (arrows) and its ${log}_{10}{(Ek)}$ value. The upper-left inset lists the logarithmic values of the governing non-dimensional parameters. b) Plan view of the ternary forcing space showing the horizontal projection of the example basin. Percentages indicate the relative contribution of each forcing. The sides of the triangle represent dynamical regimes affected exclusively by two forcings.
</p>

The triangular prism represents three forcing:
- Wind $\rightarrow \tau/\rho_0H$ 
- Tides $\rightarrow V_0^2/L_0$ 
- Density gradients $\rightarrow g'H/L_\rho$

Each forcing is normalized such that:

$$\hat{F_i}=\frac{F_i}{F_{wind}+F_{dens}+F_{tide}}$$

where $i$ denotes wind, density-gradient, or tidal forcing, and $\hat{F_i}$ represents the fraction of the total acceleration contributed by each mechanism. By definition, $\hat{F}{wind} + \hat{F}{dens} + \hat{F}{tide} = 1$, and the triplet $(\hat{F}{wind}, \hat{F}{dens}, \hat{F}{tide})$ uniquely determines the position of a system within the ternary base of the prism (Figure 1b). Each forcing scale is computed from the dynamical formulation, ensuring dimensional consistency prior to normalization. This normalization does not imply equivalence in the absolute strength of forcing among different systems. Instead, it quantifies the relative dynamical importance of each mechanism within an individual basin.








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
