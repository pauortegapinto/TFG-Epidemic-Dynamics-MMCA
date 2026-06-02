%{
This script numerically computes the maximum Lyapunov exponent for the
two-dimensional discrete dynamical system associated with the star graph 
model.

Over a discretized parameter space (\beta, \mu) in [0,1] x [0,1], the 
algorithm iterates the system to calculate the Jacobian matrix and evaluates 
the stretching of orthogonal vectors. Gram-Schmidt orthogonalization is 
applied continuously to prevent numerical overflow and accurately compute 
the Lyapunov exponents. The maximum of these exponents is stored to determine 
the presence or absence of chaotic behavior.
%}

clear
clc
close all

% --- 1. DEFINE PARAMETER GRID ---
% We define the ranges for a (\mu) and b (\beta).
grid_points = 100; 
mu_vals = linspace(0, 1, grid_points); % Infection Rate(\beta), X-axis
beta_vals = linspace(0, 1, grid_points); % Recovery Rate (\mu), Y-axis
n = 10; % Number of leaves in the star graph

% Matrix to store the maximum exponent for each combination
max_lyap = zeros(grid_points, grid_points);

% Iteration settings
max_iter = 5000;  
transient_iter = 500;

% Progress Bar
wb = waitbar(0, 'Calculating Lyapunov map...');

% --- 2. DOUBLE LOOP: SWEEP \mu AND \beta ---
for i = 1:grid_points
    mu = mu_vals(i);
    
    for j = 1:grid_points
        beta = beta_vals(j);
        
        % Reset initial condition for each parameter pair
        % random conditions would also be applicable
        x = 0.3; 
        y = 0.4;
        
        % Transient phase (discard initial iterations)
        for k = 1:transient_iter
            x1 = (1-(1-beta*y)^n)*(1-x) + (1-mu)*x;
            y1 = beta*x*(1-y) + (1-mu)*y;
            x = x1; 
            y = y1;
        end
        
        % Vectors and accumulators for Gram-Schmidt
        vec1 = [1; 0];
        vec2 = [0; 1];
        sum_h1 = 0;
        sum_h2 = 0;
        
        % Calculation of Lyapunov exponents
        for k = 1:max_iter 
            % Jacobian
            J11 = -(1-(1-beta*y)^n) + (1-mu);
            J12 = n*beta*(1-beta*y)^(n-1)*(1-x);
            J21 = beta*(1-y);
            J22 = -beta*x + (1-mu);
            J = [J11, J12; J21, J22];
            
            % Iterate the map
            x1 = (1-(1-beta*y)^n)*(1-x) + (1-mu)*x;
            y1 = beta*x*(1-y) + (1-mu)*y;
            x = x1; 
            y = y1;
            
            % Evolution and orthogonalization (Gram-Schmidt process)
            vec1 = J * vec1;
            vec2 = J * vec2;
            
            dotprod1 = dot(vec1, vec1);
            dotprod2 = dot(vec1, vec2);
            vec2 = vec2 - (dotprod2 / dotprod1) * vec1;
            
            % Normalization
            lengthv1 = norm(vec1);
            lengthv2 = norm(vec2);
            
            sum_h1 = sum_h1 + log(lengthv1);
            sum_h2 = sum_h2 + log(lengthv2);
            
            vec1 = vec1 / lengthv1;
            vec2 = vec2 / lengthv2;
        end
        
        % Average over the iterations
        h1 = sum_h1 / max_iter;
        h2 = sum_h2 / max_iter;
        
        % Store the MAXIMUM of the two exponents in our matrix
        max_lyap(i, j) = max(h1, h2); 
    end
    waitbar(i/grid_points, wb);
end
close(wb);

% --- 3. 3D VISUALIZATION ---
figure;
[B, A] = meshgrid(beta_vals, mu_vals);
surf(B, A, max_lyap);
shading interp; 
colormap(jet);
colorbar;
xlabel('\beta');
ylabel('\mu');
zlabel('Maximum Lyapunov Exponent');
view(-45, 30);