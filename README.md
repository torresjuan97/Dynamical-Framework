# A unified dynamical framework for multi-forcing residual circulation in semi-enclosed basins

_Torres-Córdoba, J. Álvarez-Silva, Ó, & Valle-Levinson, A. (2026). A unified dynamical framework for multi-forcing residual circulation in semi-enclosed basins XXX. https://doi.org/XXXXX_

## Abstract
<p align="justify">
Residual circulation in semi-enclosed basins emerges from interacting wind, tidal, density-driven, and sometimes remote forcing, yet existing classifications typically compare only pairs of processes, limiting generality. We introduce a unified conceptual and quantitative dynamical framework that synthesizes estuarine and coastal dynamics into a coherent structure with broad applicability across semi-enclosed basins. A triangular prism represents the relative contributions of wind stress, tidal forcing, and density-driven pressure gradients, with vertices denoting asymptotic process dominance and the vertical axis defined by the Ekman number to capture frictional versus rotational effects. Pairwise interactions are quantified using established nondimensional parameters, including the Wedderburn, Stress, and densimetric tidal Froude numbers. For systems influenced by remote pressure gradients, the framework extends to a tetrahedral representation incorporating remote forcing as a fourth component, with Ekman number shown through color shading. This approach enables dynamically consistent comparisons of semi-enclosed basins across diverse regimes.
</p>

## Conceptual foundations and governing equations
<p align="justify">
Residual circulation in semi-enclosed basins results from the interaction between external and internal forcings acting within a geometrically constrained domain. External forcings impose momentum or pressure signal at the boundaries, whereas internal forcings arise from density structure and tidal dynamics within the basin. The resulting circulation reflects the balance among these processes and the mechanisms that redistribute momentum. This balance can be expressed formally through the tidally averaged along-basin (x) momentum equation. Under the hydrostatic and Boussinesq approximations, it can be written as (Valle-Levinson, 2021):
</p>

<p align="center">
<img width="567" height="127" alt="image" src="https://github.com/user-attachments/assets/07c768bb-d82a-4ed5-bda3-6219db1843dc" />
</p>

<p align="justify">
The overbar denotes tidal averaging. In this formulation, $g$ is gravitational acceleration, $\eta$ is free-surface elevation, and $\rho _0$ is a reference water density. $H$ denotes depth, and $\rho$ is variable water density; $f$ is the Coriolis parameter, and $A_Z$ is the vertical eddy viscosity. The variables $u$ and $v$ represent along- and cross-basin velocities, respectively. The vertical coordinate $z$ is positive upward.The equation separates terms that drive residual circulation (left-hand side) and terms that modify it (right-hand side).

Wind stress does not appear explicitly in the eaution because it enters through the surface boundary condition. Wind introduces horizontal momentum at the surface, which is transmitted vertically through friction.
</p>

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

<p align="justify">
where $i$ denotes wind, density-gradient, or tidal forcing, and $\hat{F_i}$ represents the fraction of the total acceleration contributed by each mechanism. By definition, $\hat{F}{wind} + \hat{F}{dens} + \hat{F}{tide} = 1$, and the triplet $(\hat{F}{wind}, \hat{F}{dens}, \hat{F}{tide})$ uniquely determines the position of a system within the ternary base of the prism (Figure 1b). Each forcing scale is computed from the dynamical formulation, ensuring dimensional consistency prior to normalization. This normalization does not imply equivalence in the absolute strength of forcing among different systems. Instead, it quantifies the relative dynamical importance of each mechanism within an individual basin.

To counterbalance or modify the forcings, the relative importance of the two modifiers processes, Coriolis acceleration and vertical friction, is represented by the vertical Ekman number, $Ek$, also interpreted as a dynamical depth, as: $Ek=\frac{A_Z}{fH^2}$.

The Ekman number indicates whether frictional effects extend throughout the water column $(Ek \gg 1)$ or confined to a fraction of it $(Ek \ll 1)$. Together, these non-dimensional parameters provide a systematic framework to evaluate the relative importance of forcing mechanisms in semi-enclosed basins. $Fr_0^2$ indicates whether tidal stresses dominate over density-driven exchange, We measures the capacity of wind stress to modify or dominate gravitational circulation, and $Sr$ quantifies whether wind stress exceeds tidal forcing. Combined with $Ek$, these parameters provide a compact description of the dynamical regime controlling residual circulation.
</p>

* ## Tetrahedral Representation
When remote forcing becomes comparable to wind, tidal, or density-driven forcing, the three-vertex prism representation (Figure 1) becomes incomplete. In these situations, the dynamical framework can be further generalized from a triangular prism to a tetrahedral geometry.
</p>

<img width="1688" height="1051" alt="image" src="https://github.com/user-attachments/assets/28af8eda-97af-4280-ab63-560d58123589" />
</p>
<p align="justify">
   <strong>Figure 3.</strong> Variability of semi-enclosed basin dynamics within a unified tetrahedral representation with four forcings. a) Conceptual basin classes defined by the parameter ranges listed in Table S1, complemented by Table S3. b) Application to representative natural systems: i) Guafo Mouth (Ross et al., 2025), ii) Frenchman Bay (Bailey et al., 2025), iii) Mobile Bay, and iv) Tampa Bay (Valle-Levinson, 2021). Colored clouds represent ensembles generated from 1,000 parameter combinations, illustrating the range of dynamical states expected within each class or system. Stars denote mean conditions. c) Example for Frenchman Bay highlighting how Ekman number ($Ek$) is represented in the tetrahedral space. Individual realizations and their convex hull envelope colored according to ${log}_{10}{(Ek)}$, as indicated by the colorbar. The inset legend lists logarithmic values of the governing non-dimensional parameters.


In the tetrahedral configuration, each vertex represents the asymptotic dominance of one forcing mechanism: wind stress, tidal stresses, density gradients, and remote pressure gradients ($g\frac{\Delta\eta_R}{L_R}$). At a vertex, for example, a single mechanism accounts for the total forcing and the remaining three contributions are negligible. Interior locations, i.e., away from the vertices, represent regimes in which all four forcings contribute dynamically in different proportions. The edges of the tetrahedron correspond to limiting two-forcing regimes, where the influence of the other two mechanisms is negligible. Along these edges, competitions between the dominant processes can be quantified using non-dimensional parameters that compare their characteristic forcing scale. The edges associated with wind-density, wind-tide, and tide-density interactions correspond to the previously defined $We$, $Sr$, and $Fr_0^2$, respectively. Introduction of remote pressure gradients adds three pairwise comparisons, resulting in three new non-dimensional parameters.

Because the tetrahedron already represents the partitioning among four forcing components, the vertical Ekman dimension used in the prism representation is incorporated through color coding or shading. Individual realizations are colored according to the value of ${log}_{10}{(Ek)}$, allowing the influence of frictional and rotational effects to be visualized without introducing an additional spatial dimension. This approach preserves the interpretation of the $Ek$ as a modifier of circulation while enabling simultaneous comparisons of the four dominant forcings mechanisms.
</p>

## Key points
* Unified framework synthesizes estuarine and coastal dynamics across semi-enclosed basins.
* Triangular prism and tetrahedron classify competing wind, tidal, density, and remote forcing.
* Ekman number incorporates frictional and rotational effects into basin classification.

## Data Availability
<p align="justify">
Routines used to implement the unified dynamical framework, including its triangular prism and tetrahedral representations, have been developed in both MATLAB and Python. These scripts enable researchers to reproduce the results presented in this study and to apply the framework to other semi-enclosed basins using system-specific parameters. The complete set of codes is available here or through Figshare [[https://figshare.com/s/ba37095f9f8d9c268c39](https://doi.org/10.6084/m9.figshare.32002473)]
</p>

