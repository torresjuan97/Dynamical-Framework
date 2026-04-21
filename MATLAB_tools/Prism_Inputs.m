%% ========================================================================
% PRISM INPUT PARAMETERS
% -------------------------------------------------------------------------
% DESCRIPTION:
% This script defines the input parameters required for the **PlotPrism.m**
% function, which generates a 3D ternary prism diagram to clasify the
% dominat hydrodynamic forcing mechanisms in semi-enclosed coastal basins.
%
% The prism integrates the relative contributions of:
%
%     (1) Wind forcing (τ/ρH)
%     (2) Buoyancy or density forcing (g'H/L_ρ)
%     (3) Tidal forcing (U_T²/L_T)
%
% The vertical axis of the prism represents the **Ekman number (Ek)**,
% which acts as a dynamical depth parameter, quantifying the balance between
% vertical friction and the Coriolis effect.
%
% Each point within the prism is positioned based on the normalized relative
% magnitude of the three forcings, while its vertical location corresponds
% to log₁₀(Ek).
%
% -------------------------------------------------------------------------
% INPUTS (used by PlotPrism):
%   Ut        : Tidal velocity amplitude [m/s] .............. Required
%   T         : Tidal period [hr] ........................... Required
%   Ss        : Surface salinity [g/kg] ..................... Required
%   Sb        : Bottom salinity [g/kg] ...................... Required
%   H         : Mean depth [m] .............................. Required
%   Vw        : Wind speed [m/s] ............................ Required
%   Ls        : Salt intrusion length [m] ................... Required
%   Lat       : Latitude [°] ................................ Required
%   Az        : Eddy viscosity [m²/s] ....................... Required
%   showNodes : Boolean flag (true/false) to display node labels on the diagram...... [Optional]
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
%   - The function **PlotPrism.m** computes the forcing magnitudes, derives
%     the relevant dimensionless numbers (We, Sr, Fr₀², Ek), and maps the
%     system state within the prism.
%   - The Ekman number (dynamical depth) is plotted on a logarithmic vertical axis.
%   - The optional input ("showNodes") allow for customization of the plot
%     appearance, whether the node labels are shown
%
% -------------------------------------------------------------------------
% EXAMPLE USAGE:. 
%   % Define the input parameters for the tetrahedral diagram
%   %% Average conditions (single point)
%   Ut  = 0.8;     % [m/s]  Tidal velocity amplitude
%   T   = 12.4206; % [hr]   Tidal period
%   Ss  = 1;       % [g/kg] Surface salinity
%   Sb  = 35;      % [g/kg] Bottom salinity
%   H   = 5;       % [m]    Mean depth
%   Vw  = 10;      % [m/s]  Wind speed
%   Ls  = 10000;   % [m]    Salt intrusion length
%   Lat = 10;      % [°]    Latitude
%   Az  = 1e-3;    % [m²/s] Eddy viscosity
%::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::
%   %%% Range conditions (cloud of points)
%   Ut  = [.4 .8];      % [m/s]  Tidal velocity amplitude 
%   T   = 12.4206;      % [hr]   Tidal period
%   Ss  = [30 33];      % [g/kg] Surface salinity
%   Sb  = [31.3 42];    % [g/kg] Bottom salinity
%   H   = [5 15];       % [m]    Depth 
%   Vw  = [4.4 9];      % [m/s]  Wind speed
%   Ls  = [3.5e4 5e4];  % [m]    Salt intrusion length 
%   Lat = [27.6 27.95]; % [°]    Latitude
%   Az  = [.001 .01];   % [m²/s] Eddy viscosity 
%
%   % Call the PlotTetrahedron function with the input parameters
%   [figHandle, outputStruct] = PlotPrism(Ut, T, Ss, Sb, H, Vw, Ls, Lat, Az, true);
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
Ut  = 0.8;     % [m/s]  Tidal velocity amplitude
T   = 12.4206; % [hr]   Tidal period
Ss  = 1;       % [g/kg] Surface salinity
Sb  = 35;      % [g/kg] Bottom salinity
H   = 5;       % [m]    Mean depth
Vw  = 10;      % [m/s]  Wind speed
Ls  = 10000;   % [m]    Salt intrusion length
Lat = 10;      % [°]    Latitude
Az  = 1e-3;    % [m²/s] Eddy viscosity

%%%%%%%%%%%% RANGE CONDITIONS %%%%%%%%%%%%
Ut  = [.4 .8];      % [m/s]  Tidal velocity amplitude 
T   = 12.4206;      % [hr]   Tidal period
Ss  = [30 33];      % [g/kg] Surface salinity
Sb  = [31.3 42];    % [g/kg] Bottom salinity
H   = [5 15];       % [m]    Depth 
Vw  = [4.4 9];      % [m/s]  Wind speed
Ls  = [3.5e4 5e4];  % [m]    Salt intrusion length 
Lat = [27.6 27.95]; % [°]    Latitude
Az  = [.001 .01];   % [m²/s] Eddy viscosity 

% Call function
[figHandle, outputStruct] = PlotPrism(Ut, T, Ss, Sb, H, Vw, Ls, Lat, Az, true); 

%%%%%%%%%% Save figures %%%%%%%%%%
% Get figures after running the script
figs_after = findall(0,'Type','figure');
new_figs = setdiff(figs_after, figs_before);

output_fig = fullfile(pwd, 'figures');
if ~exist(output_fig,'dir'); mkdir(output_fig); end
for i = 1:length(new_figs)
    filename = sprintf('Figure_Prism_%02d.tif', i);
    exportgraphics(new_figs(i), fullfile(output_fig, filename), 'Resolution',500);
end
