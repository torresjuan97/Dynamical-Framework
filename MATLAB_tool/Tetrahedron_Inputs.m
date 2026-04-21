%% ========================================================================
% TETRAHEDRON INPUT PARAMETERS
% -------------------------------------------------------------------------
% DESCRIPTION:
% This script defines the input parameters required for the **PlotTetrahedron.m**
% function, which generates a 3D tetrahedral diagram to integrate and visualize
% local and remote forcing mechanisms in semi-enclosed coastal basins.
%
% The four vertices of the tetrahedron correspond to the principal forcing
% mechanisms that influence circulation and stratification within these systems:
% 
%     (1) Wind forcing (τ/ρH)
%     (2) Remote shelf forcing (gΔη_R/L_R)
%     (3) Buoyancy or density forcing (g'H/L_ρ)
%     (4) Tidal forcing (U_T²/L_T)
%
% The inputs include environmental parameters related to these forcings, as well
% as the choice to display or hide node labels within the diagram.
%
% Each input corresponds to a specific physical or environmental parameter 
% that will be used in the PlotTetrahedron function to calculate the 
% relative contributions of each forcing mechanism and generate the 3D diagram.
%
% -------------------------------------------------------------------------
% INPUTS:
%   Ut        : Tidal velocity amplitude [m/s]  ........ Required
%   Δηr       : Remote sea-level variation [m] ......... Required
%   T         : Tidal period Required [hr] ............. Required
%   Ss        : Surface salinity [g/kg] ................ Required
%   Sb        : Bottom salinity [g/kg] ................. Required
%   H         : Mean depth [m] ......................... Required
%   Vw        : Wind speed [m/s] ....................... Required
%   Ls        : Salt intrusion length [m] .............. Required
%   Lr        : Remote shelf length scale [m] .......... Required
%   Lat       : Latitude [°] ........................... Required
%   Az        : Eddy viscosity [m²/s] .................. Required
%   showNodes : Boolean flag (true/false) to display node labels on the diagram ... [Optional]
%   cmap      : Color map for visualizing the dynamical depth (Ekman number) ...... [Optional]
%
% OUTPUT:
%   figHandle     : Handle to the generated figure.
%   outputStruct  : Structure containing:
%                   • **Forcings**: Calculated values for wind, density, tide, and remote forcings.
%                   • **DimensionlessNumbers**: Dimensionless ratios quantifying the relative influence between forcing agents.
%                   • **LogValues**: Logarithmic values of the dimensionless numbers for scaling.
%
% -------------------------------------------------------------------------
% NOTES:
%   - All input values must be physical quantities with appropriate units.
%   - The function **PlotTetrahedron.m** will utilize these inputs to generate
%     a 3D tetrahedral diagram, where each point's position is determined by 
%     the relative contributions of the forcings (calculated using the input 
%     parameters).
%   - The optional inputs ("showNodes", "cmap") allow for customization of 
%     the plot appearance, such as whether the node labels are shown and whi
%     which color map is used to represent the Ekman number (dynamical depth).
%   - A colormap file ("cmocean_thermal.rgb") is provided and can be used as 
%     input for "cmap". This colormap is adapted from the NCL Color Table 
%     Gallery (National Center for Atmospheric Research), available at:
%     https://www.ncl.ucar.edu/Document/Graphics/color_table_gallery.shtml
%
% -------------------------------------------------------------------------
% EXAMPLE USAGE:
%   % Define the input parameters for the tetrahedral diagram
%   %% Average conditions (single point)
%   Ut = 0.8;     % [m/s]  Tidal velocity amplitude
%   DrhoR = 0.1;  % [m]    Remote preassure gradient
%   T = 24.9;     % [hr]   Tidal period
%   Ss = 1;       % [g/kg] Surface salinity
%   Sb = 35;      % [g/kg] Bottom salinity
%   H = 5;        % [m]    Mean depth
%   Vw = 10;      % [m/s]  Wind speed
%   Ls = 1000;    % [m]    Salt intrusion length
%   Lr = 5000;    % [m]    Remote shelf length scale
%   Lat = 10;     % [°]    Latitude
%   Az = 1e-3;    % [m²/s] Eddy viscosity

%::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::
%   %%% Range conditions (cloud of points)
%   Ut  = [0.5 1];       % [m/s]   Tidal velocity amplitude 
%   DrhoR = [0.05 0.15]; % [m]     Remote preassure gradient
%   T   = 24.9;          % [hr]    Tidal period
%   Ss  = [30 33];       % [g/kg]  Surface salinity
%   Sb  = [31.3 42];     % [g/kg]  Bottom salinity
%   H   = [5 15];        % [m]     Depth 
%   Vw  = [4.4 10];      % [m/s]   Wind speed
%   Ls  = [3.5e4 5e4];   % [m]     Salt intrusion length 
%   Lr  = [2000 6000];   % [m]     Remote shelf length scale
%   Lat = [27.6 27.95];  % [°]     Latitude
%   Az  = [.001 .01];    % [m²/s]  Eddy viscosity 
%
%   % Call the PlotTetrahedron function with the input parameters
%   [figHandle, outputStruct] = PlotTetrahedron(Ut, DrhoR, T, Ss, Sb, H, Vw, Ls, Lr, Lat, Az, true, cmap);
%
% -------------------------------------------------------------------------
% REFERENCES:
%   Arnoldo Valle-Levinson,
%   Dynamics-based classification of semienclosed basins,
%   Regional Studies in Marine Science,
%   Volume 46, 2021, 101866, ISSN 2352-4855,
%   https://doi.org/10.1016/j.rsma.2021.101866.
%
% -------------------------------------------------------------------------
%  Developed for research and teaching purposes
%  Authors: Juan Torres-Córdoba; Oscar Alvarez-Silva; Arnoldo Valle-Levinson
%  Last Updated: 20 April 2026
%
% ========================================================================

%% 1. Input Data  
clear; close all; clc
figs_before = findall(0,'Type','figure');

%%%%%%%%%%%% AVERAGE CONDITIONS %%%%%%%%%%%%  
Ut     = 0.8;   % [m/s]  Tidal velocity amplitude
dEta_R = 0.1;   % [m]    Remote sea-level variation
T      = 24.9;  % [hr]   Tidal period
Ss     = 10;    % [g/kg] Surface salinity
Sb     = 35;    % [g/kg] Bottom salinity
H      = 5;     % [m]    Mean depth
Vw     = 10;    % [m/s]  Wind speed
Ls     = 1000;  % [m]    Salt intrusion length
Lr     = 5000;  % [m]    Remote shelf length scale
Lat    = 10;    % [°]    Latitude
Az     = 1e-3;  % [m²/s] Eddy viscosity

%%%%%%%%%%%% RANGE CONDITIONS %%%%%%%%%%%%
Ut     = [0.5 1];       % [m/s]  Tidal velocity amplitude 
dEta_R = [0.05 0.15];   % [m]    Remote sea-level variation
T      = 24.9;          % [hr]   Tidal period
Ss     = [30 33];       % [g/kg] Surface salinity
Sb     = [31.3 42];     % [g/kg] Bottom salinity
H      = [5 15];        % [m]    Depth 
Vw     = [4.4 10];      % [m/s]  Wind speed
Ls     = [3.5e4 5e4];   % [m]    Salt intrusion length 
Lr     = [2000 60000];  % [m]    Remote shelf length scale
Lat    = [27.6 27.95];  % [°]    Latitude
Az     = [.001 .01];    % [m²/s] Eddy viscosity 

% Load colormap 
cmap = load('cmocean_thermal.rgb');
I = max(cmap,[],'all','omitnan');   cmap = cmap/I; cmap(1:30,:) = ''; 

% Call function
[figHandle, outputStruct] = PlotTetrahedron(Ut, dEta_R, T, Ss, Sb, H, Vw, Ls, Lr, Lat, Az, true, cmap);


%%%%%%%%%% Save figures %%%%%%%%%%
% Get figures after running the script
figs_after = findall(0,'Type','figure');
new_figs = setdiff(figs_after, figs_before);

output_fig = fullfile(pwd, 'figures');
if ~exist(output_fig,'dir'); mkdir(output_fig); end
for i = 1:length(new_figs)
    filename = sprintf('Figure_Tetra_%02d.tif', i);
    exportgraphics(new_figs(i), fullfile(output_fig, filename), 'Resolution',500);
end