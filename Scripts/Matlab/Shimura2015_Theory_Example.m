%% ========================================================================
%     TRIANGULAR & TETRAHEDRAL DIAGRAMS
%     (Based on Shimura & Kemp, 2015, American Mineralogist)
% -------------------------------------------------------------------------
%  DESCRIPTION:
%  This script reproduces the **triangular (ternary)** and **tetrahedral
%  (quaternary)** projection diagrams described by Shimura & Kemp (2015),
%  using the geometric coordinate-transformation method provided in their
%  paper rather than linear-algebraic barycentric transforms.
%
%  The diagrams map:
%     • Ternary compositions (t + l + r = 1) → (x, y)
%     • Quaternary compositions (t + l + r + f = 1) → (x, y, z)
%
%  The coordinate transformations follow exactly the equations derived from
%  the geometry of the regular triangle and regular tetrahedron:
%
%     TRIANGULAR SYSTEM (Eq. 1a–1b):
%         x = (r + 1 – l)/2
%         y = (√3/2) * t
%
%     TETRAHEDRAL SYSTEM (Eq. 2a–2c):
%         x = (r + 1 – l)/2
%         y = (√3/2)*t + (√3/6)*f
%         z = (√6/3)*f
%
%  These relations place each point at the correct position within a
%  2D equilateral triangle or 3D regular tetrahedron whose geometry is:
%
%        TRIANGLE VERTICES:     T(0.5, √3/2), L(0,0), R(1,0)
%        TETRAHEDRON VERTICES:  T(0.5, √3/2, 0)
%                               L(0,0,0)
%                               R(1,0,0)
%                               F(0.5, √3/6, √6/3)
%
%  ------------------------------------------------------------------------
%  REFERENCE (used for coordinate transforms):
%   Shimura, T., & Kemp, A. I. 
%   Tetrahedral plot diagram: A geometrical solution for quaternary systems. 
%   American Mineralogist
%   Volume 100, 2015, pp. 2545‑2547, ISSN 2545-2547, 
%   https://doi.org/10.2138/am-2015-5371
%
%  The coordinate equations implemented below come directly from the
%  Appendix and main text of the article. 
%
%  -----------------------------------------------------------------------
%  Developed for research and teaching purposes
%  Author: Juan Torres-Córdoba
%  Last Updated: 13 April 2026
% ========================================================================

%% TRIANGULAR DIAGRAM  (Ternary System) - Following Eqs. (1a)–(1b)

clear; clc; close all;

% Example ternary compositions (must satisfy t + l + r = 1)
t = [.7 .2 .1];
l = [.2 .5 .3];
r = 1-t-l;

% Coordinate transform (Shimura & Kemp 2015)
x = (r+1-l)./2;                   % Eq. (1a)
y = (sqrt(3)/2)*t;                % Eq. (1b)

% Triangle vertices
T = [.5   sqrt(3)/2];
L = [0    0];
R = [1    0];
v = [T; L; R];

% Create figure 
figure('color','w', 'Units', 'Inches','Position',[1 .2 12 6]);
subplot(121)  % Subplot for triangular diagram
hold on; axis equal; axis off

% Draw triangle frame
plot([v(:,1); v(1,1)], [v(:,2); v(1,2)], 'k', 'LineWidth', 1.5)

% Grid lines (constant T, L, R) inside the triangle
nGrid = 10;
for i = 1:nGrid-1
    g = i/nGrid;

    % Constant T
    P1 = g*T+(1-g)*L;   P2 = g*T+(1-g)*R;
    plot([P1(1) P2(1)], [P1(2) P2(2)], ':', 'Color', [.5 .5 .5])
    
    % Constant L
    P1 = g*L+(1-g)*T;   P2 = g*L+(1-g)*R;
    plot([P1(1) P2(1)], [P1(2) P2(2)], ':', 'Color', [.5 .5 .5])
    
    % Constant R
    P1 = g*R+(1-g)*T;   P2 = g*R+(1-g)*L;
    plot([P1(1) P2(1)], [P1(2) P2(2)], ':', 'Color', [.5 .5 .5])
end

% Add vertex labels 
text(T(1), T(2)+0.05, 'T', 'FontWeight', 'bold', 'FontSize', 12, 'HorizontalAlignment','center')
text(L(1)-0.05, L(2), 'L', 'FontWeight', 'bold', 'FontSize', 12, 'HorizontalAlignment','center')
text(R(1)+0.05, R(2), 'R', 'FontWeight', 'bold', 'FontSize', 12, 'HorizontalAlignment', 'center')

% Side scales and ticks (0-1)
tickVals = .1:.1:.9;
edges = {T, L, [-.05  0   ];   % Edge TL  (shift left)
         L, R, [ 0    -.05];   % Edge LR  (shift down)
         R, T, [ .05  0   ]};  % Edge RT  (shift right)

% Side ticks with labels
for i = 1:size(edges,1)
    V1 = edges{i,1};
    V2 = edges{i,2};
    offset = edges{i,3};

    for t = tickVals
        % Linear interpolation along edge
        P = (1-t)*V1+t*V2;

        % Plot tick markers
        plot(P(1), P(2), 'ok', 'MarkerSize', 4, 'MarkerFaceColor', 'k');

        % Label with custom offset
        text(P(1)+offset(1), P(2)+offset(2), sprintf('%.1f', t), ...
             'FontSize', 10, 'HorizontalAlignment', 'center','VerticalAlignment', 'middle');
    end
end

% Plot data points
scatter(x, y, 80, 'filled', 'r')
xlabel('x'); ylabel('y');
title('Triangular Diagram (Shimura & Kemp 2015)');
axis([0 1 -.1 .95])

%% TETRAHEDRAL DIAGRAM (Quaternary System) - Following Eqs. (2a)–(2c)

% Example quaternary compositions (must satisfy t + l + r + f = 1)
t = [.1 .4 .2];
l = [.2 .1 .5];
r = [.5 .3 .1];
f = 1-t-l-r;

% Coordinate transform (Shimura & Kemp 2015)
x = (r+1-l)./2;                    % Eq. (2a)
y = (sqrt(3)/2).*t+(sqrt(3)/6).*f; % Eq. (2b)
z = (sqrt(6)/3).*f;                % Eq. (2c)

% Tetrahedron vertices
T = [.5  sqrt(3)/2   0];
L = [0    0          0];
R = [1    0          0];
F = [.5  sqrt(3)/6   sqrt(6)/3];

% Create subplot for tetrahedral diagram
subplot('Position',[.465 .18 .5 .9655]);


hold on; axis equal; axis off, view(3)

% Draw tetrahedron edges
edges = [T; L; R; T; F; L; F; R];
plot3(edges(:,1), edges(:,2), edges(:,3), 'k', 'LineWidth', 1.5)

% Plot 3D points
scatter3(x, y, z, 80, 'g', 'filled')

xlabel('x'); ylabel('y'); zlabel('z');
% title('Tetrahedral Diagram (Shimura & Kemp 2015)');
text(F(1), F(2), F(3)+0.1,'Tetrahedral Diagram (Shimura & Kemp 2015)',...
    'HorizontalAlignment','center','FontWeight','bold','FontSize',11);
axis([0 1 -.1 .95])


% Labels for tetrahedron vertices
text(T(1), T(2)+.05, 'T', 'FontWeight', 'bold', 'FontSize', 12, 'HorizontalAlignment','center')
text(L(1)-.05, L(2), 'L', 'FontWeight', 'bold', 'FontSize', 12, 'HorizontalAlignment','center')
text(R(1)+.05, R(2), 'R', 'FontWeight', 'bold', 'FontSize', 12, 'HorizontalAlignment', 'center')
text(F(1), F(2), F(3)+0.05, 'F', 'FontWeight', 'bold', 'FontSize', 12, 'HorizontalAlignment', 'center')

% Side scales and ticks for tetrahedron edges
edges = {T, L, [-.05  0];
         L, R, [ 0 -.05];
         R, T, [.05   0];
         T, F, [0 0]
         L, F, [0 0];
         R, F, [0 0]};

for i = 1:size(edges,1)
    V1 = edges{i,1};
    V2 = edges{i,2};

    for f = tickVals
        % Linear interpolation
        P = (1-f)*V1+f*V2;

        % Plot the tick marker
        plot3(P(1), P(2), P(3), 'ok', 'MarkerSize', 4, 'MarkerFaceColor', 'k');

        if i <= 3 % Custom offset for tick labels on edges
            offset = edges{i,3};
            text(P(1)+offset(1), P(2)+offset(2), sprintf('%.1f', f), ...
                'FontSize', 10, 'HorizontalAlignment', 'center','VerticalAlignment', 'middle');
        end
    end
end