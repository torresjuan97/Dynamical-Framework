#Libraries
import numpy as np                                       # numerical arrays & math operations
import matplotlib.pyplot as plt                          # 2D plotting
from mpl_toolkits.mplot3d.art3d import Poly3DCollection  # 3D polygon surfaces
from scipy.stats import gaussian_kde                     # kernel density estimation
from scipy.spatial import ConvexHull                     # convex hull computation (geometry/meshes)
import matplotlib as mpl                                 # set plot font

def PlotPrism(Ut, T, Ss, Sb, H, Vw, Ls, Lat, Az, showNodes=True):
    """    
    ========================================================================
    INTEGRATING REMOTE FORCING IN SEMI-ENCLOSED BASINS
                INTO A DYNAMICAL FRAMEWORK (PRISM)
    ------------------------------------------------------------------------
    DESCRIPTION:
    -------------------------------------------------------------------------
    This function generates a 3D logarithmic *ternary prism diagram* for classifying
    the hydrodynamics of semi-enclosed coastal systems. The visualization is based 
    on the PRISM framework, which integrates the relative contributions of wind, 
    tidal, and buoyancy forcing in determining circulation regimes.

    The diagram consists of three horizontal triangular planes (upper, mid, lower),
    each corresponding to a constant **Ekman number (Ek)**. The vertices of each 
    triangle represent the primary energetic drivers:

        (1) Wind forcing (τ/ρH)
        (2) Buoyancy or density forcing (g'H/L_ρ)
        (3) Tidal forcing (U_T²/L_T)

    The vertical axis represents the Ekman number, which quantifies the balance 
    between vertical friction and the Coriolis effect, effectively acting as the
    *dynamical depth* of the system:

            Ek = A_z/(f*H²)
    
    The edges connecting these vertices define four key *non-dimensional ratios* 
    that quantify the relative importance between pairs of forcings o modifiers:

        1. Wind/Buoyancy ....... Wedderburn Number ........... [We]
        2. Wind/Tide ........... Stress Number ............... [Sr]
        3. Tide/Buoyancy ....... Densimetric Froude Number ... [Fr₀²]
       *4. Friction/Coriolis ... Ekman Number ................ [Ek]

    These ratios highlight transitional regimes within the triangular plane and 
    provide a compact visualization of how local forcings interact to shape 
    circulation, stratification, and energy distribution in semi-enclosed basins.

    Color shading along the prism's vertical axis (Ekman number) emphasizes the 
    relative effect of turbulent viscosity on the system's dynamics.

    Additionally, the diagram highlights three dominant forcing regimes:
    - Yellow: Tidal-driven
    - Blue  : Density-driven
    - Red   : Wind-driven
    ------------------------------------------------------------------------
    INPUTS:
    Ut        : [m/s]  Tidal velocity amplitude ................ Required
    T         : [hr]   Tidal period ............................ Required
    Ss        : [g/kg] Surface salinity ........................ Required
    Sb        : [g/kg] Bottom salinity ......................... Required
    H         : [m]    Mean depth .............................. Required
    Vw        : [m/s]  Wind speed .............................. Required
    Ls        : [m]    Salt intrusion length ................... Required
    Lat       : [°]    Latitude ................................ Required
    Az        : [m²/s] Eddy viscosity .......................... Required
    showNodes : Logical flag to display node labels ............ Optional
                true  → show node labels
                false → hide node labels
                (default = true)

    ------------------------------------------------------------------------
    MODE DETECTION:
    The function automatically determines the simulation mode:
        • Deterministic mode (state = 0) - All physical parameters are scalars.
        • Range mode (state = 1) - All physical parameters are two-element vectors [min max].

    Mixed scalar and range inputs are not allowed.

    ------------------------------------------------------------------------
    OUTPUT:
    figHandle     : Handle to the generated figure.
    outputStruct  : Structure containing:
                    • **Forcings**: Calculated values for wind, density, tide, and remote forcings.
                    • **Non-dimensionalNumbers**: Non-dimensional ratios quantifying the relative influence between forcing agents.
                    • **LogValues**: Logarithmic values of the non-dimensional numbers for scaling.
                    • **MeanContributionPercent**: Mean forcing contributions (normalized percentage).

    ------------------------------------------------------------------------
    REFERENCE CONCEPTS:
        - Wedderburn Number [We] .................. τ*L_ρ/(ρ*g'H²)
        - Stress Number [Sr] ...................... τ*L_T/(ρ*U_T²*H)
        - Densimetric Tidal Froude Number [Fr₀²] .. (L_ρ*U_T²)/(L_T*g'*H) → γ*(U_T²/g'*H) 

    ------------------------------------------------------------------------
    REFERENCES:
    Arnoldo Valle-Levinson,
    Dynamics-based classification of semienclosed basins,
    Regional Studies in Marine Science,
    Volume 46, 2021, 101866, ISSN 2352-4855,
    https://doi.org/10.1016/j.rsma.2021.101866.
    
    Shimura, T., & Kemp, A. I. 
    Tetrahedral plot diagram: A geometrical solution for quaternary systems. 
    American Mineralogist
    Volume 100, 2015, pp. 2545‑2547, ISSN 2545-2547, 
    https://doi.org/10.2138/am-2015-5371
    
    ------------------------------------------------------------------------
    Developed for research and teaching purposes
    Authors: Juan Torres-Córdoba; Oscar Alvarez-Silva; Arnoldo Valle-Levinson
    Last Updated: 20 April 2026

    =========================================================================
    """
# ---- Detect mode automatically (internal variable 'state') ----
# state: 0 = deterministic mode (all scalars)
#        1 = range mode (all 2-element vectors)

    # Convert to arrays 
    Ut  = np.atleast_1d(Ut)
    Ss  = np.atleast_1d(Ss)
    Sb  = np.atleast_1d(Sb)
    H   = np.atleast_1d(H)
    Vw  = np.atleast_1d(Vw)
    Ls  = np.atleast_1d(Ls)
    Lat = np.atleast_1d(Lat)
    Az  = np.atleast_1d(Az)

    names = ['Ut', 'Ss', 'Sb', 'H', 'Vw', 'Ls', 'Lat', 'Az']
    inputs = [Ut, Ss, Sb, H, Vw, Ls, Lat, Az]

    is_scalar = [len(x) == 1 for x in inputs]
    is_range  = [len(x) == 2 for x in inputs]

    scalarVars = [name for name, flag in zip(names, is_scalar) if flag]
    rangeVars  = [name for name, flag in zip(names, is_range) if flag]

    if all(is_scalar):
        state = 0
        print("PlotPrism: deterministic mode detected (state = 0)")
    elif all(is_range):
        state = 1
        print("PlotPrism: parameter ranges detected (state = 1)")
    else:
        raise ValueError(
                "Mixed scalar and range inputs detected.\n\n"
                f"Scalar inputs : {', '.join(scalarVars)}\n"
                f"Range inputs : {', '.join(rangeVars)}\n\n"
                "All inputs must be either:\n"
                "  • scalars  -> deterministic mode (state=0)\n"
                "  • ranges   -> stochastic mode (state=1)\n"
        )

    mpl.rcParams['font.family'] = 'Times New Roman'
    
    ## 0. Compute random values within specified ranges -----------------------
    if state == 1:
        n = 1000          # Number of points
        np.random.seed(0) # Set the seed (0 can be replaced by any integer)

        def rand_range(r):
            return np.concatenate([
                [r[0]],
                r[0] + (r[1] - r[0]) * np.random.rand(n - 2), # guaranteed min and max
                [r[1]]
            ])

        Ut  = rand_range(Ut)
        Ss  = rand_range(Ss)
        Sb  = rand_range(Sb)
        H   = rand_range(H)
        Vw  = rand_range(Vw)
        Ls  = rand_range(Ls)
        Lat = rand_range(Lat)
        Az  = rand_range(Az)

    ## 1. Physical constants --------------------------------------------------
    g = 9.81                                # [m/s^2]     Gravitational acceleration 
    Rho_0 = 1000                            # [kg/m^3]    Reference water density
    Rho_w = 1.22                            # [kg/m^3]    Air density
    W = 2*np.pi/(24*3600)                   # [Hz]        Earth's angular frequency
    B = 0.77                                # [kg/(g/kg)] Salinity contraction coefficient
    f = np.abs(2*W*np.sin(np.deg2rad(Lat))) # [1/s]       Coriolis frequency - abs to avoid negative Ek values in the Southern Hemisphere

    ## 2. Initial calculations ------------------------------------------------
    D_Rho = np.abs(Sb - Ss) * B # [kg/m^3]    Density difference 

    Cd = np.zeros_like(Vw, dtype=float) # Wind drag coefficient - Large & Pond (1981)

    mask1 = (Vw <= 11)
    mask2 = (Vw > 11) & (Vw <= 25)
    mask3 = (Vw > 25)

    Cd[mask1] = 1.2e-3
    Cd[mask2] = (0.49 + 0.065 * Vw[mask2]) * 1e-3
    Cd[mask3] = 2.0e-3       

    g_red = g * D_Rho / Rho_0  # [m/s^2] Reduced Gravity
    Tw = Cd * Rho_w * Vw**2    # [N/m^2] Wind stress
    Lt = Ut * T * 3600 / np.pi # [m]     Tidal excursion

    ## 3. Forcings ------------------------------------------------------------
    F_wind = Tw / (Rho_0 * H)  # Wind-driven
    F_dens = (g_red * H) / Ls  # Density-driven
    F_tide = Ut**2 / Lt        # Tide-driven

    ## 4. Non-dimensional paramenters and log10 transformation ----------------
    We = F_wind / F_dens  # [We]     Wedderburn Number  
    Sr = F_wind / F_tide  # [Sr]    Stress Number 
    Fr = F_tide / F_dens  # [Fr₀²]  Densimetric Tidal Froude Number 
    Ek = Az / (f * H**2)  # [Ek]    Ekman Number

    variables = [We, Sr, Fr, Ek]
    var_names = ['We', 'Sr', 'Fr', 'Ek']

    for var, name in zip(variables, var_names):
        var = np.asarray(var)
        if np.any(var <= 0) or np.any(~np.isfinite(var)):
            raise ValueError(
                "PlotPrism: invalid values detected.\n"
                f"Variables ({', '.join(badVarNames)}) contain values <= 0 or non-finite.\n"
                "Check the inputs."
            )
    We_Log = np.log10(We)
    Sr_Log = np.log10(Sr)
    Fr_Log = np.log10(Fr)
    Ek_Log = np.log10(Ek)

    Log_vec = np.array([We_Log, Sr_Log, Fr_Log, Ek_Log])

    ## 5. Define prism nodes --------------------------------------------------
    Tvert = np.array([0.5, np.sqrt(3)/2])  # Wind - Top
    Lvert = np.array([0, 0])               # Density - Left
    Rvert = np.array([1, 0])               # Tide - Right
    v = np.array([Tvert, Lvert, Rvert])

    # Z-levels
    z_main = np.array([-4, 0, 4])
    z_extra = np.arange(-4, 5, 1)

    labels = [
        r'$\tau/\rho H$',     # Wind
        r"$g'H/L_\rho$",      # Density
        r'$U_T^2/L_T$'        # Tide
        ]

    node_colors = np.array([
        [0.85, 0.33, 0.10],  # reddish (wind)
        [0.00, 0.45, 0.74],  # blueish (density)
        [0.93, 0.69, 0.13]   # yellow-orange (tide)
        ])

    ## 6. Create figure -------------------------------------------------------
    fig = plt.figure(figsize=(11, 9), facecolor='white')
    ax = fig.add_axes([0, 0, 1, 1], projection='3d') 
    ax.set_axis_off()
    ax.view_init(elev=20, azim=235)

    ## 7. Plot nodes ----------------------------------------------------------
    n = len(labels)

    # Default label height (top)
    labelZ = np.max(z_main)*1.1*np.ones(n)

    # Special case: density node goes to bottom
    labelZ[1] = np.min(z_main)*1.15

    for i in range(n):
        ax.scatter(v[i,0], v[i,1], np.max(z_main),
            s=30, color=node_colors[i], edgecolors='k')

        if showNodes:
            ax.text(
                v[i,0], v[i,1], labelZ[i],
                rf'$\mathbf{{{labels[i].replace("$","")}}}$',
                ha='center',
                color=node_colors[i],
                fontsize=15
            )

    ## 8. Plot main shape and grid ------------------------------------------
    nGrid = 10  # Grid resolution (%)
    tickVals = np.arange(0.1, 1.0, 0.1)

    # Define each edge as (start, end)
    edges_per = [
        (Tvert, Lvert),
        (Lvert, Rvert),
        (Rvert, Tvert)
        ]

    # Draw triangles and grid at each z-level
    for f in range(len(z_main)):
        z = z_main[f]

        # Draw triangle frame and vertical lines
        if f != 1:
            ax.plot(
            [v[:,0].tolist() + [v[0,0]]],
            [v[:,1].tolist() + [v[0,1]]],
            [z, z, z, z],
            color='k',
            linewidth=1.5
            )

        for s in range(len(edges_per)):
            V1 = edges_per[s][0]
            V2 = edges_per[s][1]
            for t in tickVals:
                P = (1 - t) * V1 + t * V2  # Linear interpolation
                if t == 0.5:
                    ax.scatter(P[0], P[1], z,
                        s=16,
                        color='k',
                        edgecolors='k')
                else:
                    ax.scatter(P[0], P[1], z,
                    s=10,
                    color='k',
                    edgecolors='k')

                if f == 0:
                    if s == 0:
                        ax.text(
                            P[0]-0.04, P[1], z,
                            f"{int(t*100)}",
                            fontsize=15,
                            ha='center',
                            va='center',
                            color=node_colors[1] # Density - Blueish
                            )
                    elif s == 1:
                        ax.text(
                            P[0]-0.03, P[1]-0.06, z,
                            f"{int(t*100)}",
                            fontsize=15,
                            ha='center',
                            va='center',
                            color=node_colors[2] # Tide - yellow-orange
                            )

                elif f == 2 and s == 2:
                    ax.text(
                        P[0]+0.06, P[1]+0.05, z,
                        f"{int(t*100)}",
                        fontsize=15,
                        ha='center',
                        va='center',
                        color=node_colors[0] # Wind - redish
                        )

        # vertical lines
        ax.plot(
            np.repeat(v[f,0], len(z_main)),  # x-coordinates
            np.repeat(v[f,1], len(z_main)),  # y-coordinates
            z_main,                          # z-coordinates
            color='k',
            linewidth=1.5
            )

        # Draw triangular grid
        for gi in range(nGrid - 1):
            g = (gi + 1) / nGrid

            P1t = g*Tvert + (1-g)*Lvert
            P2t = g*Tvert + (1-g)*Rvert
            P1l = g*Lvert + (1-g)*Tvert
            P2l = g*Lvert + (1-g)*Rvert
            P1r = g*Rvert + (1-g)*Tvert
            P2r = g*Rvert + (1-g)*Lvert

            lw = 0.5 + (gi == nGrid/2) #thicker mid-line

            ax.plot([P1t[0], P2t[0]], [P1t[1], P2t[1]], [z, z],
                    linestyle=':', color=[.8, .8, .8], linewidth=lw)

            ax.plot([P1l[0], P2l[0]], [P1l[1], P2l[1]], [z, z],
                    linestyle=':', color=[.8, .8, .8], linewidth=lw)

            ax.plot([P1r[0], P2r[0]], [P1r[1], P2r[1]], [z, z],
                    linestyle=':', color=[.8, .8, .8], linewidth=lw)

    # Extra triangles (gray, dotted) 
    for j in range(len(z_extra)):
        z = z_extra[j]
        ax.plot(
            [v[:,0].tolist() + [v[0,0]]],
            [v[:,1].tolist() + [v[0,1]]],
            [z, z, z, z],
            linestyle=':',
            color=[.5, .5, .5],
            linewidth=0.5
            )

    ##  9. Draw triangle fans at each node (80%) extended in the vertical -----
    n = len(v)
    frac = 0.20

    for i in range(n):
        current_node = v[i]
        connected_nodes = [j for j in range(n) if j != i] # two neighbors
        edge_points = np.zeros((2,2)) # Points along edges toward neighbors

        for j in range(2):
            neighbor_node = v[connected_nodes[j]]
            edge_points[j,:] = current_node + (neighbor_node - current_node) * frac
    
        # Base triangle (corner dominance region)
        base2D = np.vstack([current_node, edge_points])
            
        # Bottom and top faces
        Xb = base2D[:,0]
        Yb = base2D[:,1]
        Zb = np.min(z_main)*np.ones(3)

        Xt = Xb.copy()
        Yt = Yb.copy()
        Zt = np.max(z_main) * np.ones(3)

        # Draw bottom and top
        ax.plot_trisurf(Xb, Yb, Zb, color=node_colors[i], alpha=0.25)
        ax.plot_trisurf(Xt, Yt, Zt, color=node_colors[i], alpha=0.25)
        
        # Draw vertical faces (fan-style)
        faces = []

        for k in range(3):
            k2 = (k + 1) % 3

            face = [
                [Xb[k],  Yb[k],  Zb[k]],
                [Xb[k2], Yb[k2], Zb[k2]],
                [Xt[k2], Yt[k2], Zt[k2]],
                [Xt[k],  Yt[k],  Zt[k]]
            ]

            faces.append(face)
        
        # Draw vertical faces (fan-style)
        poly = Poly3DCollection(
            faces,
            facecolor=node_colors[i],
            alpha=0.3,
            edgecolor=[0.5, 0.5, 0.5],
            linewidths=0.2
        )

        ax.add_collection3d(poly)

    ## 10. Define and plot edges labels ---------------------------------------
    # Edges: pairs of vertices
    edge_labels = ['We', 'Sr', 'Fr_0^2']  # Edge labels (non-dimensional numbers)
    edges = np.array([[0,1],[0,2],[1,2]]) # edge 1 = v1-v2, edge 2 = v1-v3, edge3=v2-v3

    # Per-edge offsets: [dx dy dz]
    offsets = np.array([
        [0.02, -0.04, 0],     # edge 1
        [0.00,  0.00, -0.6],  # edge 2
        [0.02,  0.04, -0.04]  # edge 3
        ])

    zTop = np.max(z_main)  # reference z level
    labelOffset = 0.06;    # base offset

    for e in range(len(edges)):

        idx = edges[e]

        # Midpoint in XY plane
        mid = np.mean(v[idx,:], axis=0) # [xm ym zm]

        # Apply offsets 
        xm = mid[0] + offsets[e,0]
        ym = mid[1] + offsets[e,1]
        zm = zTop   + offsets[e,2]

        ax.text(
            xm, ym, zm,
            r'$\mathbf{' + edge_labels[e] + '}$',
            fontsize=14,
            ha='center',
            va='bottom'
            )

    Ek_ticks = np.arange(-4, 5, 1)
    for i in range(n):
        x0 = v[i,0]
        y0 = v[i,1]

        # Label (offset outward from triangle center)
        dir_vec = v[i] - np.mean(v, axis=0)          # outward direction
        dir_vec = dir_vec / np.linalg.norm(dir_vec)  # normalize

        if i == 0:
            ax.text(
                x0 + labelOffset*2.3*dir_vec[0],
                y0 + labelOffset*2.3*dir_vec[1],
                0,
                r'$\log_{10}(\mathbf{Ek})$',
                fontsize=15,
                zdir='z',
                rotation=90,   
                ha='center',
                va='center'
            )
                
        for z in Ek_ticks: # Labels z-axis

            ax.scatter(x0, y0, z, s=10, color='k')

            if i == 0:
                ax.text(
                    x0 + labelOffset*dir_vec[0],
                    y0 + labelOffset*dir_vec[1],
                    z,
                    f"{z}",
                    fontsize=15,
                    ha='center',
                    va='center'
                    )

    ## 11. Add the system as an interior point --------------------------------
    t0 = F_wind
    r0 = F_tide
    l0 = F_dens
    e0 = Ek_Log

    # Normalize and map to triangle coordinates
    Ssum = t0 + r0 + l0
    tnorm = t0 / Ssum
    lnorm = l0 / Ssum
    rnorm = r0 / Ssum  # 1 - tnorm - lnorm;

    x = (rnorm + 1 - lnorm) / 2
    y = (np.sqrt(3)/2) * tnorm

    if state == 0:
        ax.scatter(
            x, y, e0,
            s=80,
            c='r',
            edgecolors='k',
            linewidths=1.2
            )
    else:
        xm = (np.mean(rnorm) + 1 - np.mean(lnorm)) / 2
        ym = (np.sqrt(3)/2) * np.mean(tnorm)

        ax.scatter(x, y, e0, s=1.5, c='r', edgecolors='none')
        points = np.column_stack((x, y, e0))
        K = ConvexHull(points)
        ax.plot_trisurf(
            x, y, e0,
            triangles=K.simplices,
            color='r',
            alpha=0.2,
            edgecolor='r',
            linewidth=0.5
        )
        ax.plot(
            xm, ym, np.mean(e0),
            marker=(8, 2, 0),
            color='k',
            markersize=12,
            linewidth=2
        )

    ## 12. Text with non-dimensional numbers values ---------------------------
    numbers = ['We', 'Sr', 'Fr_0^2', 'Ek']

    # Build LaTeX string
    strLines = []

    if state == 0:
        values = [We_Log, Sr_Log, Fr_Log, Ek_Log]

        for i in range(len(numbers)):
            line = r'$\log_{10}(\mathrm{%s}) = %.2f$' % (numbers[i],values[i].item())
            strLines.append(line)
        
        pos = (1.5, 0.6, 70) 

    else:  # state == 1
        # Min/Max values (log10)
        Log_vec = np.array([We_Log, Sr_Log, Fr_Log, Ek_Log])

        minVals = np.min(Log_vec, axis=1)
        maxVals = np.max(Log_vec, axis=1)

        for i in range(len(numbers)):
            line = r'$\log_{10}(\mathrm{%s}) \in [%.2f,\ %.2f]$' % (
                numbers[i], minVals[i], maxVals[i]
            )
            strLines.append(line)

        pos = (0.7, 0.6, 70)

    # Join lines
    fullStr = "\n".join(strLines)

    # Place LaTeX textbox on figure
    ax.text(
        pos[0], pos[1], pos[2],
        fullStr,
        transform=ax.transAxes,
        fontsize=14,
        verticalalignment='top',
        bbox=dict(
            facecolor='white',
            edgecolor='black'
        )
    )

    ## 13. Density plot (range condition) -------------------------------------
    if state == 1:

        colors = np.array([
            [0.1216, 0.4667, 0.7059],  # Blue   - We
            [1.0000, 0.4980, 0.0549],  # Orange - Sr
            [0.1725, 0.6275, 0.1725],  # Green  - Fr₀²
            [0.8392, 0.1529, 0.1569]   # Red    - Ek
        ])

        fig2, ax2 = plt.subplots(figsize=(9, 3), facecolor='white')

        for s in range(len(numbers)):

            # Compute KDE
            data = Log_vec[s, :]
            kde = gaussian_kde(data)

            xi = np.linspace(
                np.min(data) - 3*np.std(data),
                np.max(data) + 3*np.std(data),
                300
            )
            f = kde(xi)
            f = f / np.max(f) # Normalize to 1

            # Plot KDE curve
            ax2.plot(xi, f, linewidth=1, color=colors[s])

            # Fill under the curve
            ax2.fill_between(xi, f, 0,
                            color=colors[s],
                            alpha=0.3)

        # Vertical line at zero
        ax2.axvline(0, linestyle='--', linewidth=1.5, color='k')

        # Axis limits and formatting
        M_Ek = np.max(np.abs(Log_vec))
        lmax = np.ceil(M_Ek * 2) / 2
        lmin = -lmax

        ax2.set_xlim([lmin, lmax])
        ax2.xaxis.set_major_locator(plt.MultipleLocator(1))
        ax2.set_ylim([0, 1.5])

        ax2.set_xlabel(
            r'$\log_{10}(\mathrm{non\!-\!dimensional\ number})$',
            fontsize=16,
            fontweight='bold'
        )

        ax2.set_ylabel(
            'Density',
            fontsize=17,
            fontweight='bold'
        )

        ax2.grid(True, linestyle=':', color='k')

        ax2.tick_params(
            axis='both',
            which='both',
            labelsize=17
        )

        # Minor ticks
        ax2.minorticks_on()
        ax2.tick_params(
            which='both',
            direction='in',
            top=True,
            right=True
        )
        for spine in ax2.spines.values():
            spine.set_linewidth(1.2)

        # Format y ticks
        ax2.yaxis.set_major_formatter(plt.FormatStrFormatter('%.1f'))

        # Create dummy patches for legend
        handles = []
        for l in range(len(numbers)):
            patch = plt.Rectangle((0, 0), 1, 1,
                                color=colors[l],
                                alpha=0.5)
            handles.append(patch)

        # Create LaTeX legend labels
        legendLabels = [rf'${name}$' for name in numbers]

        ax2.legend(
            handles,
            legendLabels,
            loc='upper center',
            ncol=len(numbers),
            fontsize=13,
            frameon=False
        )

    ## 14. Mean normalized contributions (%) ----------------------------------
    # Compute mean normalized contributions
    meanWind    = np.mean(tnorm) * 100
    meanDensity = np.mean(lnorm) * 100
    meanTide    = np.mean(rnorm) * 100

    # Store names and values together
    names = ['Wind', 'Density', 'Tide']
    vals  = np.array([meanWind, meanDensity, meanTide])

    # Sort in descending order
    idx = np.argsort(vals)[::-1]
    vals_sorted  = vals[idx]
    names_sorted = [names[i] for i in idx]

    # Print
    print('\n--------------------------------------------------')
    print('Mean Forcing Contributions (Normalized Percent)')
    print('--------------------------------------------------')
    for i in range(len(vals_sorted)):
        print(f'{names_sorted[i]:<8}: {vals_sorted[i]:6.3f} %')
    print('--------------------------------------------------\n')

    ## 15. Create output structure --------------------------------------------
    outputStruct = {
        'Forcing': {
            'Wind': F_wind,
            'Density': F_dens,
            'Tide': F_tide
        },
        'DimensionlessNumbers': {
            'We': We,
            'Sr': Sr,
            'Fr': Fr,
            'Ek': Ek
        },
        'LogValues': {
            'We_Log': We_Log,
            'Sr_Log': Sr_Log,
            'Fr_Log': Fr_Log,
            'Ek_Log': Ek_Log
        },
        'MeanContributionPercent': {
            'Wind': meanWind,
            'Density': meanDensity,
            'Tide': meanTide
        }
    }

    plt.show()
    return fig, outputStruct