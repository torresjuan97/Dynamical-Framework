function [figHandle, outputStruct]  = PlotPrism(Ut, T, Ss, Sb, H, Vw, Ls, Lat, Az, showNodes)

%% ========================================================================
%  INTEGRATING REMOTE FORCING IN SEMI-ENCLOSED BASINS
%             INTO A DYNAMICAL FRAMEWORK (PRISM)
%  ------------------------------------------------------------------------
%  DESCRIPTION:
% -------------------------------------------------------------------------
% This function generates a 3D logarithmic *ternary prism diagram* for classifying
% the hydrodynamics of semi-enclosed coastal systems. The visualization is based 
% on the PRISM framework, which integrates the relative contributions of wind, 
% tidal, and buoyancy forcing in determining circulation regimes.
%
% The diagram consists of three horizontal triangular planes (upper, mid, lower),
% each corresponding to a constant **Ekman number (Ek)**. The vertices of each 
% triangle represent the primary energetic drivers:
%
%     (1) Wind forcing (τ/ρH)
%     (2) Buoyancy or density forcing (g'H/L_ρ)
%     (3) Tidal forcing (U_T²/L_T)
%
% The vertical axis represents the Ekman number, which quantifies the balance 
% between vertical friction and the Coriolis effect, effectively acting as the
% *dynamical depth* of the system:
%
%        Ek = A_z/(f*H²)
% 
% The edges connecting these vertices define four key *non-dimensional ratios* 
% that quantify the relative importance between pairs of forcings o modifiers:
%
%     1. Wind/Buoyancy ....... Wedderburn Number ........... [We]
%     2. Wind/Tide ........... Stress Number ............... [Sr]
%     3. Tide/Buoyancy ....... Densimetric Froude Number ... [Fr₀²]
%    *4. Friction/Coriolis ... Ekman Number ................ [Ek]
%
% These ratios highlight transitional regimes within the triangular plane and 
% provide a compact visualization of how local forcings interact to shape 
% circulation, stratification, and energy distribution in semi-enclosed basins.
%
% Color shading along the prism's vertical axis (Ekman number) emphasizes the 
% relative effect of turbulent viscosity on the system's dynamics.
%
% Additionally, the diagram highlights three dominant forcing regimes:
%   - Yellow: Tidal-driven
%   - Blue  : Density-driven
%   - Red   : Wind-driven
%  ------------------------------------------------------------------------
% INPUTS:
%   Ut        : [m/s]  Tidal velocity amplitude ................ Required
%   T         : [hr]   Tidal period ............................ Required
%   Ss        : [g/kg] Surface salinity ........................ Required
%   Sb        : [g/kg] Bottom salinity ......................... Required
%   H         : [m]    Mean depth .............................. Required
%   Vw        : [m/s]  Wind speed .............................. Required
%   Ls        : [m]    Salt intrusion length ................... Required
%   Lat       : [°]    Latitude ................................ Required
%   Az        : [m²/s] Eddy viscosity .......................... Required
%   showNodes : Logical flag to display node labels ............ Optional
%               true  → show node labels
%               false → hide node labels
%               (default = true)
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
%                   • **MeanContributionPercent**: Mean forcing contributions (normalized percentage).
%
%  ------------------------------------------------------------------------
%  REFERENCE CONCEPTS:
%     - Wedderburn Number [We] .................. τ*L_ρ/(ρ*g'H²)
%     - Stress Number [Sr] ...................... τ*L_T/(ρ*U_T²*H)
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
% =========================================================================

% ---- Detect mode automatically (internal variable 'state') ----
% state: 0 = deterministic mode (all scalars)
%        1 = range mode (all 2-element vectors)

inputs = {Ut,Ss,Sb,H,Vw,Ls,Lat,Az};   % <-- T excluded
inputNames = {'Ut','Ss','Sb','H','Vw','Ls','Lat','Az'};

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

if nargin < 10 || isempty(showNodes)
    showNodes = true;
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
    Lat = randRange(Lat);
    Az  = randRange(Az);
end

%% 1. Physical constants --------------------------------------------------
g = 9.81;               % [m/s^2]     Gravitational acceleration 
Rho_0 = 1000;           % [kg/m^3]    Reference water density
Rho_w = 1.22;           % [kg/m^3]    Air density
W = 2*pi()/(24*3600);   % [Hz]        Earth's angular frequency
B = .77;                % [kg/(g/kg)] Salinity contraction coefficient
f = abs(2*W*sind(Lat)); % [1/s]       Coriolis frequency - abs to avoid negative Ek values in the Southern Hemisphere

%% 2. Initial calculations ------------------------------------------------
D_Rho = abs(Sb-Ss).*B;   % [kg/m^3]  Density difference 

Cd = zeros(size(Vw)); % Wind drag coefficient - Large & Pond (1981)

mask1 = (Vw <= 11);
mask2 = (Vw > 11 & Vw <= 25);
mask3 = (Vw > 25);

Cd(mask1) = 1.2e-3;
Cd(mask2) = (.49 + .065*Vw(mask2))*1e-3;
Cd(mask3) = 2.0e-3;

g_red = g.*D_Rho / Rho_0; % [m/s^2] Reduced Gravity
Tw = Cd*Rho_w.*Vw.^2;     % [N/m^2] Wind stress
Lt = Ut*T*3600/pi();      % [m]     Tidal excursion

%% 3. Forcings ------------------------------------------------------------
F_wind = Tw./(Rho_0.*H);  % Wind-driven
F_dens = (g_red.*H)./Ls;  % Density-driven
F_tide = Ut.^2./Lt;       % Tidally-driven

%% 4. Non-dimensional paramenters and log10 transformation ----------------
We = F_wind./F_dens;     % [We]   Wedderburn Number  
Sr = F_wind./F_tide;     % [Sr]   Stress Number 
Fr = F_tide./F_dens;     % [Fr₀²] Densimetric Tidal Froude Number 
Ek = Az./(f.*H.^2);      % Ekman Number

% List of variables and corresponding log variable names
variables = {We, Sr, Fr, Ek};
log_variables = {'We_Log', 'Sr_Log', 'Fr_Log', 'Ek_Log'};

badVarNames = {};  % Initialize list of problematic variables

for i = 1:length(variables)
    current_var = variables{i};
    % Check if any value <= 0 or not finite
    if any(current_var <= 0) || any(~isfinite(current_var))
        badVarNames{end+1} = log_variables{i}(1:end-4);  %#ok<*AGROW>
    end
end

if ~isempty(badVarNames)
    error('PlotPrism: invalid values detected.\nVariables (%s) contain values 0 or Inf.\nCheck the inputs.', ...
          strjoin(badVarNames, ', '));
end

% Apply log10 transformation
We_Log = log10(We);
Sr_Log = log10(Sr);
Fr_Log = log10(Fr);
Ek_Log = log10(Ek);

%% 5. Define prism nodes --------------------------------------------------
Tvert = [.5  sqrt(3)/2];  % Wind - Top
Lvert = [0   0];          % Density - Left
Rvert = [1   0];          % Tide - Right
v = [Tvert; Lvert; Rvert];

% Z-levels
z_main = [-4 0 4];
z_extra = -4:1:4;

labels = {'\tau/\rho H',...  % Wind 
          'g''H/L_\rho', ... % Density 
          'U_T^2/L_T'};      % Tide
          
node_colors = [.85, .33, .10;  % reddish (wind)
               .00, .45, .74;  % blueish (density)
               .93, .69, .13]; % yellow-orange (tide)

%% 6. Create figure -------------------------------------------------------
figHandle = figure('color','w');  
set(figHandle, 'Units', 'Inches','Position',[1 1 9 8]);
if state == 0
    subplot('Position',[0 .08 .9 .96])
else
    subplot('Position',[.05 .08 .9 .96]);
end
hold on; axis off; view(3)  % 3D view

%% 7. Plot nodes ----------------------------------------------------------
n = length(labels);

% Default label height (top)
labelZ = max(z_main)*1.1*ones(1,n);

% Special case: density node goes to bottom
labelZ(2) = min(z_main)*1.1;

for i = 1:n
    
    % Node marker
    scatter3(v(i,1), v(i,2), max(z_main), 12, 'filled',...
        'MarkerFaceColor', node_colors(i,:), 'MarkerEdgeColor','k');
    
    if showNodes % Node label
        text(v(i,1), v(i,2), labelZ(i), ['\boldmath $' labels{i} '$'],...
            'Interpreter','latex', 'FontSize', 14, 'FontName','Times New Roman',...
            'FontWeight','bold', 'HorizontalAlignment','center', 'Color',node_colors(i,:));
    end
end

%% 8. Plot main shape and grid --------------------------------------------
nGrid = 10; % Grid resolution (%)
tickVals = .1 : .1 : .9; % Triangle tick marks (0–1 scale)

% Define each edge as [start; end]
edges_per = {Tvert, Lvert;
             Lvert, Rvert;
             Rvert, Tvert};

% Draw triangles and grid at each z-level
for f = 1:length(z_main)
    z = z_main(f);

    % Draw triangle frame and vertical lines
    if f ~= 2
        plot3([v(:,1); v(1,1)], [v(:,2); v(1,2)], z*ones(4,1), 'k', 'LineWidth', 1.5)
    end

    for s = 1:size(edges_per,1)
        V1 = edges_per{s,1};
        V2 = edges_per{s,2};
        for t = tickVals
            P = (1-t)*V1+t*V2; % Linear interpolation
            if t == .5
                plot3(P(1), P(2), z, 'ok', 'MarkerSize', 4, 'MarkerFaceColor', 'k');
            else
                 plot3(P(1), P(2), z, 'ok', 'MarkerSize', 3, 'MarkerFaceColor', 'k');
            end
   
            if f == 1
                if s == 1
                    text(P(1)-.03, P(2), z, sprintf('%.0f', t*100), 'FontSize', 12,...
                        'HorizontalAlignment', 'center','VerticalAlignment','middle',...
                        'Color',node_colors(2,:)); % Density - Blueish
                elseif s == 2
                    text(P(1)-.02, P(2)-.04, z, sprintf('%.0f', t*100), 'FontSize', 12,...
                        'HorizontalAlignment', 'center','VerticalAlignment','middle',...
                        'Color',node_colors(3,:)); % Tide - yellow-orange 
                end
            elseif f == 3 && s == 3
                text(P(1)+.05, P(2)+.04, z, sprintf('%.0f', t*100), 'FontSize', 12,...
                        'HorizontalAlignment', 'center','VerticalAlignment','middle',...
                        'Color',node_colors(1,:)); % Wind - redish          
            end
        end
    end

    plot3(repmat(v(f,1), 1, length(z_main)), ...  % x-coordinates
          repmat(v(f,2), 1, length(z_main)), ...  % y-coordinates
          z_main, 'k', 'LineWidth', 1.5)          % z-coordinates

    % Draw triangular grid
    for gi = 1:nGrid-1
        g = gi/nGrid;

        P1t = g*Tvert + (1-g)*Lvert;   P2t = g*Tvert + (1-g)*Rvert;
        P1l = g*Lvert + (1-g)*Tvert;   P2l = g*Lvert + (1-g)*Rvert;
        P1r = g*Rvert + (1-g)*Tvert;   P2r = g*Rvert + (1-g)*Lvert;

        lw = 0.5 + (gi == nGrid/2);  % thicker mid-line
        plot3([P1t(1) P2t(1)],[P1t(2) P2t(2)], z*ones(2,1),':','Color',[.8 .8 .8],'LineWidth',lw)
        plot3([P1l(1) P2l(1)],[P1l(2) P2l(2)], z*ones(2,1), ':','Color',[.8 .8 .8],'LineWidth',lw)
        plot3([P1r(1) P2r(1)],[P1r(2) P2r(2)], z*ones(2,1), ':','Color',[.8 .8 .8],'LineWidth',lw)
    end
end

% Extra triangles (gray, dotted) 
for j = 1:length(z_extra)
    z = z_extra(j);
    plot3([v(:,1); v(1,1)], [v(:,2); v(1,2)], z*ones(4,1), ':', 'Color', [.5 .5 .5])
end

%%  9. Draw triangle fans at each node (80%) extended in the vertical -----
n = size(v,1); 
frac = .20;

for i = 1:n
    current_node = v(i,:);
    connected_nodes = setdiff(1:n,i); % two neighbors
    edge_points = zeros(2,2); % Points along edges toward neighbors

    for j = 1:2
        neighbor_node = v(connected_nodes(j),:);
        edge_points(j,:) = current_node+(neighbor_node-current_node)*frac;
    end

    % Base triangle (corner dominance region)
    base2D = [current_node; edge_points];

    % Bottom and top faces
    Xb = base2D(:,1)';
    Yb = base2D(:,2)';
    Zb = min(z_main)*ones(1,3);

    Xt = Xb;
    Yt = Yb;
    Zt = max(z_main)*ones(1,3);

    % Draw bottom and top
    patch(Xb, Yb, Zb, node_colors(i,:), 'FaceAlpha', .25, 'EdgeColor', 'none');
    patch(Xt, Yt, Zt, node_colors(i,:), 'FaceAlpha', .25, 'EdgeColor', 'none');

    % Draw vertical faces (fan-style)
    for k = 1:3
        k2 = mod(k,3) + 1;

        X = [Xb(k) Xb(k2) Xt(k2) Xt(k)];
        Y = [Yb(k) Yb(k2) Yt(k2) Yt(k)];
        Z = [Zb(k) Zb(k2) Zt(k2) Zt(k)];

        patch(X, Y, Z, node_colors(i,:), 'FaceAlpha', .3, 'EdgeColor', [.5 .5 .5], 'Linewidth', .2);
    end
end

%% 10. Define and plot edges labels ---------------------------------------
% Edges: pairs of vertices
edge_labels = {'We', 'Sr', 'Fr_0^2'}; % Edge labels (non-dimensional numbers)
edges = [1 2; 1 3; 2 3];  % edge 1 = v1-v2, edge 2 = v1-v3, edge3=v2-v3

% Per-edge offsets: [dx dy dz]
offsets = [ 0.02 -0.04 0;      % edge 1
            0     0    -0.6;   % edge 2
            0.02  0.04 -0.04]; % edge 3
zTop = max(z_main);            % reference z level
labelOffset = 0.04;            % base offset

nEdges = size(edges,1);
for e = 1:nEdges
    idx = edges(e,:);

    % Midpoint in XY plane
    mid = mean(v(idx,:),1); % [xm ym zm]

    % Apply offsets 
    xm = mid(1) + offsets(e,1);
    ym = mid(2) + offsets(e,2);
    zm = zTop   + offsets(e,3);

    text(xm, ym, zm, ['\boldmath $' edge_labels{e} '$'], ...
        'Interpreter','latex', 'FontSize',14, ...
        'HorizontalAlignment','center', 'VerticalAlignment','bottom');
end

Ek_ticks = -4:1:4;
for i = 1:n
    x0 = v(i,1);
    y0 = v(i,2);

    % Label (offset outward from triangle center)
    dir = v(i,:)-mean(v,1);  % outward direction
    dir = dir/norm(dir);     % normalize

    if i == 1
        text(x0+labelOffset*2.3*dir(1), y0+labelOffset*2.3*dir(2), 0, ...
            '\boldmath $\log_{10}(\mathrm{Ek})$', 'Interpreter','latex', ...
            'Rotation', 90, 'FontSize', 16, 'FontName','Times New Roman', ...
            'HorizontalAlignment','center', 'VerticalAlignment','middle');
    end

    for j = 1:length(Ek_ticks) % Labels z-axis
        z = Ek_ticks(j);
        
        scatter3(x0, y0, z, 10, 'k', 'filled') 
        if i == 1        
            text(x0+labelOffset*dir(1), y0+labelOffset*dir(2), z, sprintf('%d', z),...
            'FontSize', 12, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
        end
    end
end

%% 11. Add the system as an interior point --------------------------------
t0 = F_wind;
r0 = F_tide;
l0 = F_dens;
e0 = Ek_Log;

% Normalize and map to triangle coordinates
Ssum = t0 + r0 + l0;
tnorm = t0./Ssum;
lnorm = l0./Ssum;
rnorm = r0./Ssum; % 1 - tnorm - lnorm;

x = (rnorm+1-lnorm)./2;           
y = (sqrt(3)/2)*tnorm;     
    
if state == 0 
    scatter3(x, y, e0, 80, 'MarkerFaceColor', 'r', 'MarkerEdgeColor','k', 'LineWidth',1.2)
else
    xm = (mean(rnorm)+1-mean(lnorm))./2;           
    ym = (sqrt(3)/2)*mean(tnorm);  
    
    scatter3(x, y, e0, 1.5, 'MarkerFaceColor', 'r', 'MarkerEdgeColor','none')
    K = convhull(x, y, e0);
    trisurf(K, x, y, e0, 'FaceColor', 'r', 'FaceAlpha', .2,...
        'EdgeColor', 'r', 'Linewidth', .5)
    plot3(xm, ym, mean(e0),'*k','MarkerSize',12,'LineWidth',2);
end

%% 12. Text with non-dimensional numbers values ---------------------------
numbers = {'We', 'Sr', 'Fr_0^2', 'Ek'};

% Build LaTeX string
strLines = strings(length(numbers),1);

if state == 0 
    values  = [We_Log, Sr_Log, Fr_Log, Ek_Log];
    for i = 1:length(numbers)
        strLines(i) = sprintf('$\\log_{10}(\\mathrm{%s}) = %.2f\\\\[1mm]$', ...
                      numbers{i}, values(i));
        pos = [.025 .82 .2 .15];
    end
else % state == 1
    % Min/Max values (log10)
	Log_vec = [We_Log; Sr_Log; Fr_Log; Ek_Log];
    minVals = min(Log_vec, [], 2);
    maxVals = max(Log_vec, [], 2);
    for i = 1:length(numbers)
        strLines(i) = sprintf( ...
            '$\\log_{10}(\\mathrm{%s}) \\in [%.2f,\\,%.2f]\\\\[1mm]$', ...
            numbers{i}, minVals(i), maxVals(i));
        pos = [.014 .82 .26 .15];
    end
end
% Join lines
fullStr = strjoin(strLines, newline);

% Place LaTeX textbox on figure
annotation('textbox',pos , 'String', fullStr, 'Interpreter','latex',...
    'FontSize', 14, 'FontName','Times New Roman', 'EdgeColor','black', 'BackgroundColor','white');

%% 13. Density plot (range condition) -------------------------------------

if state == 1

    colors = [ .1216, .4667, .7059;  % Blue   - We
              1.0000, .4980, .0549;  % Orange - Sr
               .1725, .6275, .1725;  % Green  - Fr₀²
               .8392, .1529, .1569]; % Red    - Ek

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

%% 14. Mean normalized contributions (%) ----------------------------------
% Compute mean normalized contributions
meanWind    = mean(tnorm)*100;
meanDensity = mean(lnorm)*100;
meanTide    = mean(rnorm)*100;

% Store names and values together
names = {'Wind', 'Density', 'Tide'};
vals  = [meanWind, meanDensity, meanTide];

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

%% 15. Create output structure --------------------------------------------
outputStruct.Forcing = struct('Wind', F_wind, 'Density', F_dens, 'Tide', F_tide);
outputStruct.DimensionlessNumbers = struct('We', We, 'Sr', Sr, 'Fr', Fr, 'Ek', Ek);
outputStruct.LogValues = struct('We_Log', We_Log, 'Sr_Log', Sr_Log, 'Fr_Log', Fr_Log, 'Ek_Log', Ek_Log);
outputStruct.MeanContributionPercent = struct( 'Wind', meanWind, 'Density', meanDensity, 'Tide', meanTide);