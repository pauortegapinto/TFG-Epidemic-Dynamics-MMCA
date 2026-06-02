%{
This script simulates the spread of an infectious disease on a star graph
topology using a simplified Microscopic Markov Chain Approach (MMCA).
It iterates the discrete-time dynamical system for a grid of parameter 
values: Infection Rate (\beta) and Recovery Rate (\mu).

The script plots a 3D surface representing the asymptotic infection 
probability of the central node (x) at equilibrium. It visually captures 
the transcritical bifurcation (transition to the endemic state) and the 
onset of period-doubling bifurcations.
%}

clear;
close all;

% 1. Parameters and resolution settings
n = 10; % Number of leaves in the star graph
beta_values = linspace(0, 1, 100); % Infection Rate(\beta), X-axis
mu_values = linspace(0, 1, 100); % Recovery Rate (\mu), Y-axis
[B, A] = meshgrid(beta_values, mu_values);
x_equilibrium = zeros(size(B)); 
transient_iter = 600; % Stabilization iterations

figure('Name', 'Epidemic Equilibrium Surface', 'Color', 'w', 'Position', [100, 100, 800, 600]);

% 2. Double Loop: We visit each point on the grid
for i = 1:length(mu_values)
    for j = 1:length(beta_values)
        
        mu = A(i,j);
        beta = B(i,j);
        
        x = rand();
        y = rand();
        
        % Transitional phase to reach equilibrium
        for t = 1:transient_iter
            x_next = (1 - (1 - beta*y)^n)*(1 - x) + (1 - mu)*x;
            y_next = beta*x*(1 - y) + (1 - mu)*y;
            x = x_next;
            y = y_next;
        end
        
        % We store the final value of 'x' in our height matrix
        % (REMARK: In case of oscillation, only one of the values ​​in the loop will be stored)
        x_equilibrium(i,j) = x;
        
    end
end

% 3. Plotting the 3D Surface
surf(B, A, x_equilibrium, 'EdgeColor', 'none'); 
colormap(jet);
colorbar; 
xlabel('\beta');
ylabel('\mu');
zlabel('x (Central Node)');
xlim([0 1]); ylim([0 1]); zlim([0 1]);
view(-45, 30); 
grid on;