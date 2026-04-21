function [figHandle, outputStruct]  = PlotTetrahedron(Ut, dEta_R, T, Ss, Sb, H, Vw, Ls, Lr, Lat, Az, showNodes, cmap)

%% ========================================================================
%  INTEGRATING REMOTE FORCING IN SEMI-ENCLOSED BASINS
%             INTO A DYNAMICAL FRAMEWORK
%  ------------------------------------------------------------------------
%  DESCRIPTION:
% -------------------------------------------------------------------------
%  This script generates a 3D *tetrahedral dynamical diagram* that integrates
%  local and remote forcing mechanisms controlling circulation in 
%  semi-enclosed coastal basins. The four apexes of the tetrahedron
%  represent the principal energetic drivers:
%
%     (1) Wind forcing (τ/ρH)
%     (2) Remote shelf forcing (gΔη_R/L_R)
%     (3) Buoyancy or density forcing (g'H/L_ρ)
%     (4) Tidal forcing (U_T²/L_T)
%
%  The *interior of the tetrahedron* can be populated with points colored by 
%  the *Ekman number* (Ek), which is also referred to as the *dynamical depth* 
%  in the context of this framework:
%
%        Ek = A_z/(f*H²)
%
%  The edges connecting these vertices define six key *non-dimensional ratios* that
%  quantify the relative importance between pairs of forcings. An additional ratio 
%  characterizes the balance between rotarional and fictional effects (modifiers):
%
%     1. Wind/Buoyancy ....... Wedderburn Number ........... [We]
%     2. Wind/Tide ........... Stress Number ............... [Sr]
%     3. Wind/Shelf .......... Remote Stress Number ........ [Sr_RW]
%     4. Shelf/Buoyancy ...... Remote pressure Number ...... [Rp]
%     5. Shelf/Tide .......... Remote Tidal Stress Number .. [Sr_RT]
%     6. Tide/Buoyancy ....... Densimetric Froude Number ... [Fr₀²]
%    *7. Friction/Coriolis ... Ekman Number ................ [Ek]
%
%  Each edge of the tetrahedron represents a *dynamical ratio* comparing the 
%  energetic contribution of one forcing mechanism relative to another. 
%  These ratios reveal transitional regimes within the tetrahedral space and 
%  provide a compact visualization of how local forcings (tide, wind, buoyancy) 
%  and remote forcings (shelf processes) interact to shape the net circulation 
%  and stratification response in semi-enclosed basins.
%
%  The Ekman number quantifies the relative importance of vertical friction 
%  versus rotational effects. Coloring points by Ek highlights how turbulent 
%  viscosity modulates the overall dynamical balance, adding an extra dimension 
%  to the tetrahedral framework.
%
% Additionally, the diagram highlights three dominant forcing regimes:
%   - Yellow: Tidal-driven
%   - Blue:   Density-driven
%   - Red:    Wind-driven
%   - Green:  Remote-driven
%  ------------------------------------------------------------------------
% INPUTS:
%   Ut        : [m/s]  Tidal velocity amplitude ................ Required
%   dEta_R    : [m/s]  Remote sea-level variation .............. Required
%   T         : [hr]   Tidal period ............................ Required
%   Ss        : [g/kg] Surface salinity ........................ Required
%   Sb        : [g/kg] Bottom salinity ......................... Required
%   H         : [m]    Mean depth .............................. Required
%   Vw        : [m/s]  Wind speed .............................. Required
%   Ls        : [m]    Salt intrusion length ................... Required
%   Lr        : [m]    Remote shelf length scale ............... Required
%   Lat       : [°]    Latitude ................................ Required
%   Az        : [m²/s] Eddy viscosity .......................... Required
%   showNodes : Logical flag to display node labels ............ Optional
%               true  → show node labels
%               false → hide node labels
%               (default = true)
%   cmap      : Colormap for visualizing the dynamical depth (Ekman number) ...... [Optional]
%               (default = jet)
%
%  ------------------------------------------------------------------------
% MODE DETECTION:
%   The function automatically determines the simulation mode:
%       • Deterministic mode (state = 0) - All physical parameters are scalars.
%       • Range mode (state = 1) - All physical parameters are two-element vectors [min max].
%
%   Mixed scalar and range inputs are not allowed.
%
%  ------------------------------------------------------------------------
% OUTPUT:
%   figHandle     : Handle to the generated figure.
%   outputStruct  : Structure containing:
%                   • **Forcings**: Calculated values for wind, density, tide, and remote forcings.
%                   • **Non-dimensionalNumbers**: Non-dimensional ratios quantifying the relative influence between forcing agents.
%                   • **LogValues**: Logarithmic values of the non-dimensional numbers for scaling.
%                   • **MeanContributionPercent**: Mean forcing contributions (normalized percect).
%
%  ------------------------------------------------------------------------
%  REFERENCE CONCEPTS:
%     - Wedderburn Number [We] .................. τ*L_ρ/(ρ*g'H²)
%     - Stress Number [Sr] ...................... τ*L_T/(ρ*U_T²*H)
%     - Remote Wind Stress Number [Sr_RW] ....... τ*L_R/(g*ρ*H*dEta_R)
%     - Remote pressure Number [Rp] ............. (g*dEta_R/L_R)/(g'*H/L_ρ) → γ_R*(g*dEta_R/g'*H)
%     - Remote Tidal Stress Number [Sr_RT] ...... (g*dEta_R/L_R)/(U_T²/L_T) → γ_RT*(g*dEta_R/U_T²)
%     - Densimetric Tidal Froude Number [Fr₀²] .. (L_ρ*U_T²)/(L_T*g'*H) → γ*(U_T²/g'*H) 
%
%  ------------------------------------------------------------------------
%  REFERENCES:
%   Arnoldo Valle-Levinson,
%   Dynamics-based classification of semienclosed basins,
%   Regional Studies in Marine Science,
%   Volume 46, 2021, 101866, ISSN 2352-4855,
%   https://doi.org/10.1016/j.rsma.2021.101866.
% 
%   Shimura, T., & Kemp, A. I. 
%   Tetrahedral plot diagram: A geometrical solution for quaternary systems. 
%   American Mineralogist
%   Volume 100, 2015, pp. 2545‑2547, ISSN 2545-2547, 
%   https://doi.org/10.2138/am-2015-5371
% 
%  ------------------------------------------------------------------------
%  Developed for research and teaching purposes
%  Authors: Juan Torres-Córdoba; Oscar Alvarez-Silva; Arnoldo Valle-Levinson
%  Last Updated: 20 April 2026
%
% ========================================================================

% ---- Detect mode automatically (internal variable 'state') ----
% state: 0 = deterministic mode (all scalars)
%        1 = range mode (all 2-element vectors)

inputs = {Ut,dEta_R,Ss,Sb,H,Vw,Ls,Lr,Lat,Az};   % <-- T excluded
inputNames = {'Ut','dEta_R','Ss','Sb','H','Vw','Ls','Lr','Lat','Az'};

isScalar = cellfun(@isscalar, inputs);
isRange  = cellfun(@(x) numel(x)==2, inputs);

if all(isScalar)
    state = 0;
    fprintf('PlotPrism: deterministic mode detected (state = 0).\n');

elseif all(isRange)
    state = 1;
    fprintf('PlotPrism: parameter ranges detected (state = 1).\n');

elseif any(isScalar) && any(isRange)

    scalarVars = inputNames(isScalar);
    rangeVars  = inputNames(isRange);

    error(['Mixed scalar and range inputs detected.\n\n' ...
           'Scalar inputs : %s\n' ...
           'Range inputs  : %s\n\n' ...
           'All inputs must be either:\n' ...
           '  • scalars  → deterministic mode (state=0)\n' ...
           '  • ranges   → stochastic mode (state=1)\n'], ...
           strjoin(scalarVars, ', '), ...
           strjoin(rangeVars, ', '));

else
    badVars = inputNames(~(isScalar | isRange));

    error(['Invalid input format.\n' ...
           'Inputs must be scalars or two-element ranges.\n' ...
           'Invalid inputs: %s'], ...
           strjoin(badVars, ', '));
end

if nargin < 12 || isempty(showNodes)
    showNodes = true;
end

if nargin < 13 || isempty(cmap)
    cmap = jet(256);
end

%% 0. Compute random values within specified ranges -----------------------
if state == 1
    np = 1e3;   % Number of points
    rng(0);     % Set the seed (0 can be replaced by any integer)
    randRange = @(r) [r(1), r(1)+(r(2)-r(1))*rand(1, np-2), r(2)]; % guaranteed min and max
        
    Ut  = randRange(Ut);
    Ss  = randRange(Ss);
    Sb  = randRange(Sb);
    H   = randRange(H);
    Vw  = randRange(Vw);
    Ls  = randRange(Ls);
    Lr  = randRange(Lr);
    Lat = randRange(Lat);
    Az  = randRange(Az);
    dEta_R = randRange(dEta_R);
end

%% 1. Physical constants --------------------------------------------------
g = 9.81;               % [m/s^2]     Gravitational acceleration 
Rho_0 = 1000;           % [kg/m^3]    Reference water density
Rho_w = 1.22;           % [kg/m^3]    Air density
W = 2*pi()/(24*3600);   % [Hz]        Earth's angular frequency
B = .77;                % [kg/(g/kg)] Salinity contraction coefficient
f = abs(2*W*sind(Lat)); % [1/s]       Coriolis frequency - abs to avoid negative Ek values in the Southern Hemisphere

%% 2. Initial calculations ------------------------------------------------
D_Rho = abs(Sb-Ss).*B;     % [kg/m^3]    Density difference 

Cd = zeros(size(Vw)); % Wind drag coefficient - Large & Pond (1981)

mask1 = (Vw <= 11);
mask2 = (Vw > 11 & Vw <= 25);
mask3 = (Vw > 25);

Cd(mask1) = 1.2e-3;
Cd(mask2) = (.49 + .065*Vw(mask2))*1e-3;
Cd(mask3) = 2.0e-3;

g_red = g.*D_Rho / Rho_0;  % [m/s^2] Reduced Gravity
Tw = Cd*Rho_w.*Vw.^2;      % [N/m^2] Wind stress
Lt = Ut*T*3600/pi();       % [m]     Tidal excursion

%% 3. Forcings ------------------------------------------------------------
F_wind = Tw./(Rho_0.*H);  % Wind-driven
F_dens = (g_red.*H)./Ls;  % Density-driven
F_tide = Ut.^2./Lt;       % Tidally-driven
F_remo = g.*dEta_R./Lr;   % Remote/Shelf-driven

%% 4. Non-dimensional paramenters and log10 transformation ----------------
We    = F_wind./F_dens;  % [We]     Wedderburn Number  
Sr    = F_wind./F_tide;  % [Sr]    Stress Number 
Sr_RW = F_wind./F_remo;  % [Sr_RW] Remote Wind Stress Number 
Rp    = F_remo./F_dens;  % [Rp]    Remote pressure Number 
Sr_RT = F_remo./F_tide;  % [Sr_RW] Remote Tidal Stress Number 
Fr    = F_tide./F_dens;  % [Fr₀²]  Densimetric Tidal Froude Number 
Ek = Az./(f.*H.^2);      % [Ek] Ekman Number

% List of variables and corresponding log variable names
variables = {We, Sr, Sr_RW, Rp, Sr_RT, Fr, Ek};
log_variables = {'We_Log', 'Sr_Log', 'Sr_RW_Log', 'Rp_Log', 'Sr_RT_Log', 'Fr_Log', 'Ek_Log'};

badVarNames = {};  % Initialize list of problematic variables

for i = 1:length(variables)
    current_var = variables{i};
    % Check if any value <= 0 or not finite
    if any(current_var <= 0) || any(~isfinite(current_var))
        badVarNames{end+1} = log_variables{i}(1:end-4); %#ok<AGROW>
    end
end

if ~isempty(badVarNames)
    error('PlotPrism: invalid values detected.\nVariables (%s) contain values 0 or Inf.\nCheck the inputs.', ...
          strjoin(badVarNames, ', '));
end

% Apply log10 transformation
We_Log    = log10(We);
Sr_Log    = log10(Sr);
Sr_RW_Log = log10(Sr_RW);
Rp_Log    = log10(Rp);
Sr_RT_Log = log10(Sr_RT);
Fr_Log    = log10(Fr);
Ek_Log    = log10(Ek);

%% 5. Define tetrahedron nodes --------------------------------------------
Tvert = [.5, sqrt(3)/2, 0];         % Wind - Top
Lvert = [0,   0,         0];        % Density - Left
Rvert = [1,   0,         0];        % Tide - Right
Fvert = [.5, sqrt(3)/6, sqrt(6)/3]; % Remote - Front
v = [Tvert; Lvert; Rvert; Fvert];

labels = {'\tau/\rho H',...  % Wind 
          'g''H/L_\rho', ... % Density 
          'U_T^2/L_T', ...   % Tide
          'g\eta_R/L_R'};    % Remote 
          
node_colors = [.85, .33, .10;  % reddish (wind)
               .00, .45, .74;  % blueish (density)
               .93, .69, .13;  % yellow-orange (tide)
               .47, .67, .19]; % greenish (remote)

%% 6. Create figure -------------------------------------------------------
figHandle = figure('color','w');  
set(figHandle, 'Units', 'Inches','Position',[1 1 9 8]);
subplot('Position',[-.4 .036 1.51 1.29]);
hold on; axis off; view(3); axis equal

%% 7. Plot nodes ----------------------------------------------------------
n = length(labels);

% Define y-offsets for nodes
yOffset = [ .03, -.035, -0.04,  .03];  % nodes 1-4 up, nodes 2-3 down
xOffset = [-.04, -.03,    .042, .02]; 

for i = 1:n
    scatter3(v(i,1), v(i,2), v(i,3), 12, 'filled', 'MarkerFaceColor', node_colors(i,:), 'MarkerEdgeColor','k')
    if showNodes
        text(v(i,1)+xOffset(i), v(i,2)+yOffset(i), v(i,3), ['\boldmath $' labels{i} '$'], ...
            'Interpreter','latex', 'FontSize',14, 'FontName','Times New Roman', ...
            'FontWeight','bold', 'HorizontalAlignment','center', 'Color', node_colors(i,:));
    end
end

%% 8. Define and plot edges -----------------------------------------------
% Define edges (all 6 connections)
edges = nchoosek(1:n,2);  % all combinations of 2 nodes
edge_labels = {'We',...     % Edge 1: Wedderburn Number (Wind - Density)
               'Sr',...     % Edge 2: Stress Number (Wind - Tide)
               'Sr_{RW}',...% Edge 3: Remote Wind Stress Number (Wind - Shelf)
               'Fr_0^2',... % Edge 4: Densimetric Tidal Froude Number (Tide - Density)
               'Rp',...     % Edge 5: Remote Pressure Number (Shelf - Density)
               'Sr_{RT}'};  % Edge 6: Remote  Tidal Stress Number (Shelf - Tide)

% Per-edge offsets: [dx dy dz]
offsets = [-0.043  0.43   0;     % edge 1
            0.51  -0.32   0;     % edge 2
            0.18  -0.195 -0.07;  % edge 3
            0.2   -0.82  -0.5;   % edge 4
           -0.017 -0.685 -0.07;  % edge 5
            0.49  -0.685 -0.07]; % edge 6

mid = zeros(size(edges,1),3); % Store all midpoints

for e = 1:size(edges,1)
    p1 = v(edges(e,1),:);   p2 = v(edges(e,2),:);
    
    % Plot the edge
    plot3([p1(1) p2(1)], [p1(2) p2(2)], [p1(3) p2(3)],'-k','LineWidth',1.5)

    % Midpoint for edge label
    mid(e,:) = (p1+p2)/2;
    scatter3(mid(e,1), mid(e,2), mid(e,3), 20, 'k', 'filled');

    % Apply offsets 
    xm = mid(1) + offsets(e,1);
    ym = mid(2) + offsets(e,2);
    zm = mid(3) + offsets(e,3);    

    text(xm, ym, zm, ['\boldmath $' edge_labels{e} '$'], ...
        'Interpreter','latex', 'FontSize',14, 'FontName','Times New Roman', ...
        'HorizontalAlignment','center', 'VerticalAlignment','bottom');
end

% Connect midpoints sharing a vertex
for i = 1:size(edges,1)
    for j = i+1:size(edges,1)
        % Check if edges i and j share a vertex
        if ~isempty(intersect(edges(i,:), edges(j,:))) 
            plot3([mid(i,1) mid(j,1)],...
                  [mid(i,2) mid(j,2)],...
                  [mid(i,3) mid(j,3)],...
                  ':','Color',[.5 .5 .5],'LineWidth',1)
        end
    end
end

% Tetrahedron tick marks (0–1 scale)
tickVals = .1 : .1 : .9;

% Define each edge as [start; end]
edges_per = {Tvert, Lvert;
             Lvert, Rvert;
             Rvert, Tvert;
             Tvert, Fvert;
             Lvert, Fvert;
             Rvert, Fvert};

for i = 1:size(edges_per,1)
    V1 = edges_per{i,1};
    V2 = edges_per{i,2};

    for t = tickVals
        P = (1 - t)*V1 + t*V2; % Linear interpolation
        plot3(P(1), P(2), P(3), 'ok', 'MarkerSize', 3, 'MarkerFaceColor', 'k');
    end
end

%% 9. Draw triangle fans at each node (80%) -------------------------------
frac = .2;
for i = 1:n
    current_node = v(i,:);
    connected_nodes = setdiff(1:n,i);
    edge_points = zeros(3,3); % Get points 1/3 along each edge toward neighbors

    for j = 1:3
        neighbor_node = v(connected_nodes(j),:);
        edge_points(j,:) = current_node+(neighbor_node-current_node)*frac;
    end

    % Draw 3 triangles forming a fan from the corner to inner triangle
    for k = 1:3
        p1 = edge_points(k,:);
        p2 = edge_points(mod(k,3)+1, :);  % wrap around
        fill3([current_node(1), p1(1), p2(1)],...
              [current_node(2), p1(2), p2(2)],...
              [current_node(3), p1(3), p2(3)],...
              node_colors(i,:), 'FaceAlpha', .4, 'EdgeColor', [.5 .5 .5], 'LineWidth', .8);
    end
end

%% 10. Add the system as an interior point colored by computed Ekman number
t0 = F_wind;
r0 = F_tide;
l0 = F_dens;
f0 = F_remo;
e0 = Ek_Log;

% Normalize and map to triangle coordinates
Ssum = t0 + r0 + l0 + f0;
tnorm = t0./Ssum;
lnorm = l0./Ssum;
rnorm = r0./Ssum;
fnorm = f0./Ssum; % 1 - tnorm - lnorm - rnorm;

x = (rnorm+1-lnorm)./2;           
y = (sqrt(3)/2)*tnorm+(sqrt(3)/6).*fnorm; 
z = (sqrt(6)/3).*fnorm;

% Plot the interior point/points
if state == 0 
    scatter3(x, y, z, 80, e0,'filled', 'MarkerEdgeColor','k', 'LineWidth',1.2)

    M_Ek = abs(e0);
    cbmax = ceil(M_Ek*2)/2; cbmin = -cbmax;
else
    xm = (mean(rnorm)+1-mean(lnorm))./2;           
    ym = (sqrt(3)/2)*mean(tnorm)+(sqrt(3)/6)*mean(fnorm);  
    zm = (sqrt(6)/3)*mean(fnorm);

    scatter3(x, y, z, 6, e0,'filled')

    K = convhull(x, y, z);
    trisurf(K, x, y, z, Ek_Log, 'FaceColor','interp', 'FaceAlpha',0.6, 'EdgeColor',[.75 .75 .75]);
    scatter3(xm, ym, zm, 60, 'MarkerFaceColor', 'r','MarkerEdgeColor','k');
    cbmin = min(e0);   cbmax = max(e0); 
end

% Colorbar
colormap(cmap);
cb = colorbar;
cb.Orientation = 'horizontal';
cb.Position = [.62 .11 .29 .03];  
cb.FontSize = 14;
cb.FontName = 'Times New Roman';
cb.RulerLocation = 'bottom';
xlabel(cb, '\boldmath$\log_{10}(\mathrm{Ek})$', 'Interpreter','latex', ...
       'FontSize',18, 'FontName','Times New Roman');
clim([cbmin cbmax])

% Set colorbar ticks
ticks_val = linspace(cbmin, cbmax, 5);
ticks_val = unique(ticks_val, 'stable'); % Ensure uniqueness (just in case)
cb.Ticks = ticks_val;
cb.TickLabels = compose('%.2f', ticks_val);

%% 11. Text with non-dimensional numbers values ---------------------------

numbers = [edge_labels 'Ek'];

% Build LaTeX string
strLines = strings(length(numbers),1);
if state == 0 
    values  = [We_Log, Sr_Log, Sr_RW_Log, Fr_Log, Rp_Log, Sr_RT_Log, Ek_Log];
    for i = 1:length(numbers)
        strLines(i) = sprintf('$\\log_{10}(\\mathrm{%s}) = %.2f\\\\[1mm]$', ...
                      numbers{i}, values(i));
        pos = [.7 .7 .209 .254];    

    end
else % state == 1
    % Min/Max values (log10)
    Log_vec = [We_Log; Sr_Log; Sr_RW_Log; Fr_Log; Rp_Log; Sr_RT_Log; Ek_Log];
    minVals = min(Log_vec, [], 2);
    maxVals = max(Log_vec, [], 2);
    for i = 1:length(numbers)
        strLines(i) = sprintf( ...
            '$\\log_{10}(\\mathrm{%s}) \\in [%.2f,\\,%.2f]\\\\[1mm]$', ...
            numbers{i}, minVals(i), maxVals(i));
        pos = [.66 .724 .284 .254];    

    end
end
% Join lines
fullStr = strjoin(strLines, newline);

% Place LaTeX textbox on figure
annotation('textbox',pos , 'String', fullStr, 'Interpreter','latex',...
    'FontSize', 14, 'FontName','Times New Roman', 'EdgeColor','black', 'BackgroundColor','white');

%% 12. Density plot (range condition) -------------------------------------

if state == 1

    colors = [ .1216, .4667, .7059;  % Blue   - We
              1.0000, .4980, .0549;  % Orange - Sr
               .1725, .6275, .1725;  % Green  - Sr_RW
               .8392, .1529, .1569;  % Red    - Fr₀²
               .5804, .4039, .7412;  % Purple - Rp²
               .5490, .3373, .2941;  % Brown  - Sr_RT
               .8900, .4660, .7600]; % pink-ish - Ek

    figure('color','w','Units', 'Inches','Position',[10 1 9 4]);
    hold on; box on

    for s = 1:length(numbers)
        [f, xi] = ksdensity(Log_vec(s,:),'Function','pdf'); % Compute KDE
        f = f/max(f); % Normalize to 1
     
        % Plot KDE curve
        plot(xi, f, 'LineWidth', 1, 'Color', colors(s,:)); 

        % Fill under the curve
        fill([xi, fliplr(xi)], [f, zeros(size(f))], colors(s,:), ...
            'FaceAlpha', 0.3, 'EdgeColor', 'none'); 
    end
    
    xline(0, '--k', 'LineWidth', 1.5)

    % Axis limits and formatting
    M_Ek = max(abs(Log_vec),[],'all');
    lmax = ceil(M_Ek*2)/2; lmin = -lmax;

    axis([lmin lmax 0 1.5])    
    xlabel('log_{10}(non-dimensional number)','Interpreter','tex',...
        'FontSize',20, 'FontName','Times New Roman', 'FontWeight','bold');   
    ylabel('Density','FontSize',20,'FontWeight','bold','FontName','Times New Roman')
    grid on
    set(gca, 'Layer','top','XMinorTick','on','YMinorTick','on', ...
        'FontSize',20,'FontName','Times New Roman','LineWidth',1.2, ...
        'GridLineStyle',':','GridColor','k');
    ytickformat('%.1f');

    % Create invisible dummy patches for the legend
    h = gobjects(length(numbers),1);  % Preallocate handles
    for l = 1:length(numbers)
        h(l) = patch(NaN, NaN, colors(l,:), 'FaceAlpha', .5);  % dummy patch
    end

    % Create LaTeX legend labels
    legendLabels = cell(1, n+1);
    for k = 1:length(numbers)
        legendLabels{k} = ['$' numbers{k} '$'];
    end

    legend(h, legendLabels, 'Interpreter','latex', 'Location','north', ...
        'Orientation','horizontal', 'FontSize',15, 'Box','off');
end

%% 13. Mean normalized contributions (%) ----------------------------------
% Compute mean normalized contributions 
meanWind    = mean(tnorm)*100; 
meanDensity = mean(lnorm)*100; 
meanTide    = mean(rnorm)*100; 
meanRemote  = mean(fnorm)*100;

% Store names and values together
names = {'Wind', 'Density', 'Tide', 'Remote'};
vals  = [meanWind, meanDensity, meanTide, meanRemote];

% Sort in descending order
[vals_sorted, idx] = sort(vals, 'descend');
names_sorted = names(idx);

% Print
fprintf('\n--------------------------------------------------\n');
fprintf('Mean Forcing Contributions (Normalized Percent)\n');
fprintf('--------------------------------------------------\n');
for i = 1:length(vals_sorted)
    fprintf('%-8s: %6.3f %%\n', names_sorted{i}, vals_sorted(i));
end
fprintf('--------------------------------------------------\n\n');

%% 14. Create output structure --------------------------------------------
outputStruct.Forcing = struct('Wind', F_wind, 'Density', F_dens, 'Tide', F_tide, 'Remote', F_remo);
outputStruct.DimensionlessNumbers = struct('We', We, 'Sr', Sr, 'Sr_RW', Sr_RW, 'Rp', Rp, 'Sr_RT', Sr_RT, 'Fr', Fr, 'Ek', Ek);
outputStruct.LogValues = struct('We_Log', We_Log, 'Sr_Log', Sr_Log, 'Sr_RW_Log', Sr_RW_Log, 'Rp_Log', Rp_Log, 'Sr_RT_Log', Sr_RT_Log, 'Fr_Log', Fr_Log, 'Ek_Log', Ek_Log);
outputStruct.MeanContributionPercent = struct( 'Wind', meanWind, 'Density', meanDensity, 'Tide', meanTide, 'Remote', meanRemote);