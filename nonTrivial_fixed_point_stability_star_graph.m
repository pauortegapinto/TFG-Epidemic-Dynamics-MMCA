%{
This script numerically investigates the local stability of the
non-trivial fixed point (x*, y*) in the two-dimensional star graph model.

For a discretized parameter space (beta, mu) ∈ [0,1] × [0,1], the
algorithm first locates the strictly positive root of the auxiliary
function phi(x) using numerical root-finding techniques.

After validating the existence of the endemic equilibrium within the
physical domain (0,1], the Jacobian matrix of the system is evaluated at
this fixed point and its eigenvalues are computed.

Based on the eigenvalue spectrum, the equilibrium is dynamically
classified as a stable attractor, an unstable repeller, or a saddle
point.
%}

format long;
close all;
clear;

% 1. Parameters and resolution settings
n = 10; % Number of leaves in the star graph
grid_points = 500; % Grid Points
mu_vals = linspace(0, 1, grid_points); % Recovery Rate (\mu)
beta_vals = linspace(0, 1, grid_points); % Infection Rate(\beta)
map = zeros(grid_points, grid_points); % Map to store the stability of the nontrivial fixed point
x_vals = linspace(0, 1, 1000); % Vector for root search

% Progress Bar
h = waitbar(0, 'Calculating plane of parameters...');

% 2. Main loop
for i = 1:grid_points
    mu = mu_vals(i);
    for j = 1:grid_points
        beta = beta_vals(j);
        
        g = @(x) (1 - (1 - beta^2.*x ./ (beta.*x+mu)).^n) .* (1 - x) - mu.*x;
        
        y_evals = g(x_vals);
        indices = find(y_evals(1:end-1).*y_evals(2:end) <= 0);
        
        valid_root_found = false;
        x_star = 0;
        
        if ~isempty(indices)
            for k = 1:length(indices)
                try
                    r = fzero(g, x_vals(indices(k)));
                    % We validate that the root is positive and is at (0, 1]
                    if r > 1e-5 && r <= 1
                        x_star = r;
                        valid_root_found = true;
                        break; 
                    end
                catch
                    % Error handling
                end
            end
        end
        
        % 3. If we find the positive root, we analyze the Jacobian
        if valid_root_found
            y_star = (beta * x_star) / (beta * x_star + mu);
            
            J11 = -(1 - (1 - beta*y_star)^n) + (1 - mu);
            J12 = n * beta * (1 - beta*y_star)^(n-1) * (1 - x_star);
            J21 = beta * (1 - y_star);
            J22 = -beta * x_star + (1 - mu);
            
            J = [J11, J12; J21, J22];
            
            eigenvalues = abs(eig(J));
            
            if eigenvalues(1) < 1 && eigenvalues(2) < 1
                map(i, j) = 1; % Stable
            elseif eigenvalues(1) > 1 && eigenvalues(2) > 1
                map(i, j) = 2; % Unstable
            else
                map(i, j) = 3; % Saddle Point
            end
        end
    end
    waitbar(i/grid_points, h);
end
close(h);

% 4. Plotting the results
figure('Name', 'Stability Diagram', 'Color', 'w');
imagesc(beta_vals, mu_vals, map);
set(gca, 'YDir', 'normal'); 
color_map = [1 1 1; 0 0.4470 0.7410; 0.8500 0.3250 0.0980; 0.9290 0.6940 0.1250];
colormap(color_map);
clim([0 3]); 
xlabel('\beta');
ylabel('\mu');
cb = colorbar;
cb.Ticks = [0.375, 1.125, 1.875, 2.625];
cb.TickLabels = {'No root > 0', 'Stable', 'Unstable', 'Saddle Point'};