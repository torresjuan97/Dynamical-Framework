# Libraries
import numpy as np                                       # numerical arrays & math operations
import matplotlib.pyplot as plt                          # 2D plotting
from mpl_toolkits.mplot3d.art3d import Poly3DCollection  # 3D polygon surfaces
from scipy.stats import gaussian_kde                     # kernel density estimation
from scipy.spatial import ConvexHull                     # convex hull computation (geometry/meshes)
import matplotlib as mpl                                 # core matplotlib utilities/configuration
from matplotlib import cm                                # colormap handling and access
from matplotlib.colors import Normalize                  # data normalization for color scaling
import cmocean                                           # perceptually balanced colormaps for oceanography
import matplotlib as mpl                                 # set plot font

def PlotTetrahedron(Ut, dEta_R, T, Ss, Sb, H, Vw, Ls, Lr, Lat, Az, showNodes=True, cmap=cmocean.cm.thermal):
    """
    ========================================================================
    INTEGRATING REMOTE FORCING IN SEMI-ENCLOSED BASINS
                INTO A DYNAMICAL FRAMEWORK
    ------------------------------------------------------------------------
    DESCRIPTION:
    -------------------------------------------------------------------------
    This script generates a 3D *tetrahedral dynamical diagram* that integrates
    local and remote forcing mechanisms controlling circulation in 
    semi-enclosed coastal basins. The four apexes of the tetrahedron
    represent the principal energetic drivers:

        (1) Wind forcing (τ/ρH)
        (2) Remote shelf forcing (gΔη_R/L_R)
        (3) Buoyancy or density forcing (g'H/L_ρ)
        (4) Tidal forcing (U_T²/L_T)

    The *interior of the tetrahedron* can be populated with points colored by 
    the *Ekman number* (Ek), which is also referred to as the *dynamical depth* 
    in the context of this framework:

            Ek = A_z/(f*H²)

    The edges connecting these vertices define six key *non-dimensional ratios* that
    quantify the relative importance between pairs of forcings. An additional ratio 
    characterizes the balance between rotarional and fictional effects (modifiers):

        1. Wind/Buoyancy ....... Wedderburn Number ........... [We]
        2. Wind/Tide ........... Stress Number ............... [Sr]
        3. Wind/Shelf .......... Remote Stress Number ........ [Sr_RW]
        4. Shelf/Buoyancy ...... Remote pressure Number ...... [Rp]
        5. Shelf/Tide .......... Remote Tidal Stress Number .. [Sr_RT]
        6. Tide/Buoyancy ....... Densimetric Froude Number ... [Fr₀²]
        *7. Friction/Coriolis ... Ekman Number ................ [Ek]

    Each edge of the tetrahedron represents a *dynamical ratio* comparing the 
    energetic contribution of one forcing mechanism relative to another. 
    These ratios reveal transitional regimes within the tetrahedral space and 
    provide a compact visualization of how local forcings (tide, wind, buoyancy) 
    and remote forcings (shelf processes) interact to shape the net circulation 
    and stratification response in semi-enclosed basins.

    The Ekman number quantifies the relative importance of vertical friction 
    versus rotational effects. Coloring points by Ek highlights how turbulent 
    viscosity modulates the overall dynamical balance, adding an extra dimension 
    to the tetrahedral framework.

    Additionally, the diagram highlights three dominant forcing regimes:
    - Yellow: Tidal-driven
    - Blue:   Density-driven
    - Red:    Wind-driven
    - Green:  Remote-driven
    ------------------------------------------------------------------------
    INPUTS:
    Ut        : [m/s]  Tidal velocity amplitude ................ Required
    dEta_R    : [m/s]  Remote sea-level variation .............. Required
    T         : [hr]   Tidal period ............................ Required
    Ss        : [g/kg] Surface salinity ........................ Required
    Sb        : [g/kg] Bottom salinity ......................... Required
    H         : [m]    Mean depth .............................. Required
    Vw        : [m/s]  Wind speed .............................. Required
    Ls        : [m]    Salt intrusion length ................... Required
    Lr        : [m]    Remote shelf length scale ............... Required
    Lat       : [°]    Latitude ................................ Required
    Az        : [m²/s] Eddy viscosity .......................... Required
    showNodes : Logical flag to display node labels ............ Optional
                true  → show node labels
                false → hide node labels
                (default = true)
    cmap      : Colormap for visualizing the dynamical depth (Ekman number) ...... [Optional]
                (default = jet)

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
                    • **MeanContributionPercent**: Mean forcing contributions (normalized percect).

    ------------------------------------------------------------------------
    REFERENCE CONCEPTS:
        - Wedderburn Number [We] .................. τ*L_ρ/(ρ*g'H²)
        - Stress Number [Sr] ...................... τ*L_T/(ρ*U_T²*H)
        - Remote Wind Stress Number [Sr_RW] ....... τ*L_R/(g*ρ*H*dEta_R)
        - Remote pressure Number [Rp] ............. (g*dEta_R/L_R)/(g'*H/L_ρ) → γ_R*(g*dEta_R/g'*H)
        - Remote Tidal Stress Number [Sr_RT] ...... (g*dEta_R/L_R)/(U_T²/L_T) → γ_RT*(g*dEta_R/U_T²)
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

    ========================================================================
    """

# ---- Detect mode automatically (internal variable 'state') ----
# state: 0 = deterministic mode (all scalars)
#        1 = range mode (all 2-element vectors)

    # Convert to arrays 
    Ut  = np.atleast_1d(Ut)
    dEta_R = np.atleast_1d(dEta_R)
    Ss  = np.atleast_1d(Ss)
    Sb  = np.atleast_1d(Sb)
    H   = np.atleast_1d(H)
    Vw  = np.atleast_1d(Vw)
    Ls  = np.atleast_1d(Ls)
    Lr  = np.atleast_1d(Lr)
    Lat = np.atleast_1d(Lat)
    Az  = np.atleast_1d(Az)

    inputs = [Ut, dEta_R, Ss, Sb, H, Vw, Ls, Lr, Lat, Az]
    names  = ['Ut','dEta_R','Ss','Sb','H','Vw','Ls','Lr','Lat','Az']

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
        dEta_R = rand_range(dEta_R)
        Ss  = rand_range(Ss)
        Sb  = rand_range(Sb)
        H   = rand_range(H)
        Vw  = rand_range(Vw)
        Ls  = rand_range(Ls)
        Lr  = rand_range(Lr)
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
    F_remo = g * dEta_R / Lr   # Remote-driven

    ## 4. Non-dimensional paramenters and log10 transformation ----------------
    We    = F_wind / F_dens # [We]     Wedderburn Number  
    Sr    = F_wind / F_tide # [Sr]    Stress Number
    Sr_RW = F_wind / F_remo # [Sr_RW] Remote Wind Stress Number
    Rp    = F_remo / F_dens # [Rp]    Remote pressure Number
    Sr_RT = F_remo / F_tide # [Sr_RT] Remote Tidal Stress Number
    Fr    = F_tide / F_dens # [Fr]    Froude Number
    Ek = Az / (f * H**2)    # [Ek]    Ekman Number

    variables = [We, Sr, Sr_RW, Rp, Sr_RT, Fr, Ek]
    var_names = ['We', 'Sr', 'Sr_RW', 'Rp', 'Sr_RT', 'Fr', 'Ek']

    for var, name in zip(variables, var_names):
        var = np.asarray(var)
        if np.any(var <= 0) or np.any(~np.isfinite(var)):
            raise ValueError(
                "PlotPrism: invalid values detected.\n"
                f"Variables ({', '.join(badVarNames)}) contain values <= 0 or non-finite.\n"
                "Check the inputs."
            )
    We_Log    = np.log10(We)
    Sr_Log    = np.log10(Sr)
    Sr_RW_Log = np.log10(Sr_RW)
    Rp_Log    = np.log10(Rp)
    Sr_RT_Log = np.log10(Sr_RT)
    Fr_Log    = np.log10(Fr)
    Ek_Log    = np.log10(Ek)

    Log_vec = np.array([We_Log, Sr_Log, Sr_RW_Log, Rp_Log, Sr_RT_Log, Fr_Log, Ek_Log])

    ## 5. Define prism nodes --------------------------------------------------
    Tvert = np.array([0.5, np.sqrt(3)/2, 0])  # Wind - Top
    Lvert = np.array([0, 0, 0])               # Density - Left
    Rvert = np.array([1, 0, 0])               # Tide - Right
    Fvert = np.array([0.5, np.sqrt(3)/6, np.sqrt(6)/3])  # Remote - Front (centered)
    v = np.array([Tvert, Lvert, Rvert, Fvert])

    labels = [
        r'$\tau/\rho H$',     # Wind
        r"$g'H/L_\rho$",      # Density
        r'$U_T^2/L_T$',       # Tide
        r'$g\eta_R/L_R$'      # Remote
        ]

    node_colors = np.array([
        [0.85, 0.33, 0.10],  # reddish (wind)
        [0.00, 0.45, 0.74],  # blueish (density)
        [0.93, 0.69, 0.13],  # yellow-orange (tide)
        [0.47, 0.67, 0.19]   # greenish (remote)
        ])

    ## 6. Create figure -------------------------------------------------------
    fig = plt.figure(figsize=(11, 9), facecolor='white', constrained_layout=True)
    ax = fig.add_axes([0, 0, 1, 1], projection='3d')
    ax.set_axis_off()
    ax.view_init(elev=20, azim=235)

    ## 7. Plot nodes ----------------------------------------------------------
    n = len(labels)

    # Define y-offsets for nodes
    yOffset = [ 0.03, -0.035, -0.04,  0.05]  # nodes 1-4 up, nodes 2-3 down
    xOffset = [-0.04, -0.03,   0.042, 0.02] 

    # Default label height (top)
    labelZ = [0, -0.02, 0, 0.82] 

    for i in range(n):
        ax.scatter(v[i,0], v[i,1], v[i,2],
            s=30, color=node_colors[i], edgecolors='k')

        if showNodes:
            ax.text(
                v[i,0]+xOffset[i], v[i,1]+yOffset[i], labelZ[i],
                rf'$\mathbf{{{labels[i].replace("$","")}}}$',
                ha='center',
                color=node_colors[i],
                fontsize=15
            )

    ## 8. Define and plot edges -----------------------------------------------
    edges = np.array([ # all combinations of 2 nodes
        (0,1),
        (0,2),
        (0,3),
        (1,2),
        (1,3),
        (2,3)
    ])    

    edge_labels = [
        'We',     # Edge 1: Wedderburn Number (Wind - Density)
        'Sr',      # Edge 2: Stress Number (Wind - Tide)
        'Sr_{RW}', # Edge 3: Remote Wind Stress Number (Wind - Shelf)
        'Fr_{0}^2',    # Edge 4: Densimetric Tidal Froude Number (Tide - Density)
        'Rp',      # Edge 5: Remote Pressure Number (Shelf - Density)
        'Sr_{RT}'  # Edge 6: Remote  Tidal Stress Number (Shelf - Tide)
        ]

    # Per-edge offsets: [dx dy dz]
    offsets = np.array([
        [-0.043,  0.43,   0   ],  # edge 1
        [ 0.51,  -0.32,   0   ],  # edge 2
        [ 0.18,  -0.195, -0.07],  # edge 3
        [ 0.2,   -0.82,  -0.52 ],  # edge 4
        [-0.017, -0.685, -0.07],  # edge 5
        [ 0.49,  -0.685, -0.07]   # edge 6
    ])

    mid = np.zeros((edges.shape[0], 3)) # store all mid points

    for e in range(edges.shape[0]):
        p1 = v[edges[e, 0]]
        p2 = v[edges[e, 1]]

        # Plot edge
        ax.plot(
            [p1[0], p2[0]],
            [p1[1], p2[1]],
            [p1[2], p2[2]],
            '-k', linewidth=1.5
        )

        # Midpoint for edge label
        mid[e, :] = (p1 + p2) / 2
        ax.scatter(mid[e, 0], mid[e, 1], mid[e, 2], s=20, c='k')

        # Apply offsets 
        xm = mid[0, 0] + offsets[e, 0]
        ym = mid[1, 0] + offsets[e, 1]
        zm = mid[2, 0] + offsets[e, 2]

        ax.text(
            xm, ym, zm,
            r'$\mathbf{' + edge_labels[e] + '}$',
            fontsize=14,
            ha='center',
            va='bottom'
        )

    # Connect midpoints sharing a vertex
    for i in range(edges.shape[0]):
        for j in range(i + 1, edges.shape[0]):

            # Check if edges i and j share a vertex
            if len(np.intersect1d(edges[i, :], edges[j, :])) > 0:

                ax.plot(
                    [mid[i, 0], mid[j, 0]],
                    [mid[i, 1], mid[j, 1]],
                    [mid[i, 2], mid[j, 2]],
                    linestyle=':',
                    color=(0.5, 0.5, 0.5),
                    linewidth=1
                )

    # Tetrahedron tick marks (0–1 scale)
    tickVals = np.arange(0.1, 1.0, 0.1)

    # Define each edge [start, end]
    edges_per = [
        (Tvert, Lvert),
        (Lvert, Rvert),
        (Rvert, Tvert),
        (Tvert, Fvert),
        (Lvert, Fvert),
        (Rvert, Fvert)
    ]

    for V1, V2 in edges_per:

        for t in tickVals:

            # Linear interpolation (same as MATLAB: (1 - t)*V1 + t*V2)
            P = (1 - t) * V1 + t * V2

            ax.scatter(
                P[0], P[1], P[2],
                c='k',
                s=10
            )
    ## 9. Draw triangle fans at each node (80%) -------------------------------
    frac = 0.20
    for i in range(n):
        current_node = v[i, :]
        connected_nodes = np.delete(np.arange(n), i)
        edge_points = np.zeros((3,3)) # Get points 1/3 along each edge toward neighbors

        for j in range(3):
            neighbor_node = v[connected_nodes[j], :]
            edge_points[j,:] = current_node + (neighbor_node - current_node) * frac
    
        # Draw 3 triangles forming a fan from the corner to inner triangle
        for k in range(3):
            p1 = edge_points[k, :]
            p2 = edge_points[(k + 1) % 3, :]  # wrap around 

            tri = np.array([
                current_node,
                p1,
                p2
            ])

            ax.add_collection3d(
                Poly3DCollection(
                    [tri],
                    facecolors=node_colors[i, :],
                    edgecolors=(0.5, 0.5, 0.5),
                    linewidths=0.8,
                    alpha=0.4
                )
            )

    ## 10. Add the system as an interior point colored by computed Ekman number
    t0 = F_wind
    r0 = F_tide
    l0 = F_dens
    f0 = F_remo
    e0 = Ek_Log

    # Normalize and map to triangle coordinates
    Ssum = t0 + r0 + l0 + f0
    tnorm = t0 / Ssum
    lnorm = l0 / Ssum
    rnorm = r0 / Ssum  
    fnorm = f0 / Ssum  # 1 - tnorm - lnorm - rnorm

    x = (rnorm + 1 - lnorm) / 2
    y = (np.sqrt(3)/2) * tnorm + (np.sqrt(3)/6) * fnorm
    z = np.sqrt(6)/3 * fnorm

    if state == 0:
        sc = ax.scatter(
            x, y, z,
            c=e0, s=80,
            cmap=cmap,
            edgecolor='k',
            linewidth=1.2
            )

        M_Ek = np.abs(e0)
        cbmax = np.ceil(M_Ek.max() * 2) / 2
        cbmin = -cbmax    

    else:
        xm = (np.mean(rnorm) + 1 - np.mean(lnorm)) / 2
        ym = (np.sqrt(3) / 2) * np.mean(tnorm) + (np.sqrt(3) / 6) * np.mean(fnorm)
        zm = (np.sqrt(6) / 3) * np.mean(fnorm)

        sc = ax.scatter(
            x, y, z,
            c=e0, s=6,
            cmap=cmap
            )
        
        points = np.column_stack((x, y, z))
        K = ConvexHull(points)
        ax.plot_trisurf(
            x, y, z,
            triangles=K.simplices,
            cmap=cmap,
            alpha=0.6,
            edgecolor='0.75'
            )

        ax.scatter(
            xm, ym, zm,
            s=60,
            c='r',
            edgecolor='k'
            )

        cbmin = np.min(e0)
        cbmax = np.max(e0)


    # Colormap
    norm = Normalize(vmin=cbmin, vmax=cbmax)
    sc.set_norm(norm)
    mappable = cm.ScalarMappable(norm=norm, cmap=cmap)
    mappable.set_array(e0)
    cb = fig.colorbar(mappable, ax=ax, orientation='horizontal', pad=0.01, fraction=0.01)
    cb.set_label(r'$\log_{10}(\mathrm{Ek})$', fontsize=14)
    cb.ax.set_position([0.61, 0.12, 0.2, 0.06])
    cb.ax.tick_params(labelsize=14)

    # Label 
    cb.set_label(
        r'$\log_{10}(\mathrm{Ek})$',
        fontsize=14,
    )
    ticks_val = np.linspace(cbmin, cbmax, 5)
    ticks_val = np.unique(ticks_val)
    cb.set_ticks(ticks_val)
    cb.set_ticklabels([f"{t:.2f}" for t in ticks_val])

    ## 11. Text with non-dimensional numbers values ---------------------------
    numbers = ['We', 'Sr', 'Sr_{RW}', 'Fr_0^2', 'Rp', 'Sr_{RT}', 'Ek']

    # Build LaTeX string
    strLines = []

    if state == 0:
        values = [We_Log, Sr_Log, Sr_RW_Log, Fr_Log, Rp_Log, Sr_RT_Log, Ek_Log]

        for i in range(len(numbers)):
            line = r'$\log_{10}(\mathrm{%s}) = %.2f$' % (numbers[i],values[i].item())
            strLines.append(line)

    else:  # state == 1
        # Min/Max values (log10)
        Log_vec = np.array([We_Log, Sr_Log, Sr_RW_Log, Fr_Log, Rp_Log, Sr_RT_Log, Ek_Log])

        minVals = np.min(Log_vec, axis=1)
        maxVals = np.max(Log_vec, axis=1)

        for i in range(len(numbers)):
            line = r'$\log_{10}(\mathrm{%s}) \in [%.2f,\ %.2f]$' % (
                numbers[i], minVals[i], maxVals[i]
            )
            strLines.append(line)
       
    # Join lines
    fullStr = "\n".join(strLines)
    
    # Place LaTeX textbox on figure
    ax.text(
        9.2, 1, 7.8,  
        fullStr,
        transform=ax.transAxes,
        fontsize=14,
        verticalalignment='top',
        bbox=dict(
            facecolor='white',
            edgecolor='black'
        )
    )

    ## 12. Density plot (range condition) -------------------------------------
    if state == 1:

        colors = np.array([
            [0.1216, 0.4667, 0.7059],  # Blue
            [1.0000, 0.4980, 0.0549],  # Orange
            [0.1725, 0.6275, 0.1725],  # Green
            [0.8392, 0.1529, 0.1569],  # Red
            [0.5804, 0.4039, 0.7412],  # Purple
            [0.5490, 0.3373, 0.2941],  # Brown
            [0.8900, 0.4660, 0.7600]   # Pink
        ])

        fig2, ax2 = plt.subplots(figsize=(9, 3))
        fig2.patch.set_facecolor('white')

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
            fontweight='bold',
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
            frameon=False,
            columnspacing=0.6,   
            handletextpad=0.3,   
            borderaxespad=0.2
        )

    ## 13. Mean normalized contributions (%) ----------------------------------
    # Compute mean normalized contributions
    meanWind    = np.mean(tnorm) * 100
    meanDensity = np.mean(lnorm) * 100
    meanTide    = np.mean(rnorm) * 100
    meanRemote  = np.mean(fnorm) * 100

    # Store names and values together
    names = ['Wind', 'Density', 'Tide', 'Remote']
    vals  = np.array([meanWind, meanDensity, meanTide, meanRemote])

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

    ## 14. Create output structure --------------------------------------------
    outputStruct = {
        'Forcing': {
            'Wind': F_wind,
            'Density': F_dens,
            'Tide': F_tide,
            'Remote': F_remo
        },
        'DimensionlessNumbers': {
            'We': We,
            'Sr': Sr,
            'Sr_RW': Sr_RW,
            'Rp': Rp,
            'Sr_RT': Sr_RT,
            'Fr': Fr,
            'Ek': Ek
        },
        'LogValues': {
            'We_Log': We_Log,
            'Sr_Log': Sr_Log,
            'Sr_RW_Log': Sr_RW_Log,
            'Rp_Log': Rp_Log,
            'Sr_RT_Log': Sr_RT_Log,
            'Fr_Log': Fr_Log,
            'Ek_Log': Ek_Log
        },
        'MeanContributionPercent': {
            'Wind': meanWind,
            'Density': meanDensity,
            'Tide': meanTide,
            'Remote': meanRemote
        }
    }
    ax.set_xlim(0.3, 1.15)
    ax.set_ylim(0, .8)
    ax.set_zlim(0, .8)
    plt.show()
    return fig, outputStruct
