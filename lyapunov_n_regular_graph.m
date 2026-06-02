%{
This script numerically computes the Lyapunov exponent for the discrete
dynamical system associated with the n-regular graph model.

Starting from a random initial condition, the orbit is iterated for
N = 200 steps over a discretized parameter space
(beta, mu) ∈ [0,1] × [0,1].

For each parameter pair, the algorithm evaluates the local stability
and convergence rate of the system through the computation of the
Lyapunov exponent.

The resulting values are used to generate the 3D surface representing
the Lyapunov exponent as a function of beta and mu.
%}

format long;
close all;
clear;

% -- Data, vectors and functions --
n=15; % n-regular graph
N=200; % number of iterations
grid_points = 100;
f = @(x,mu,beta) (1 - (1 - beta.*x).^n).*(1 - x) + (1 - mu).*x; %f(x)
f_d = @(x,mu,beta) (1-x).*n.*beta.*(1-beta.*x).^(n-1)+(1-beta.*x).^n - mu; %f'(x)
mu_vec = linspace(0,1,grid_points); % Recovery Rate (\mu)
beta_vec = linspace(0,1,grid_points); % Infection Rate(\beta)
[A,B] = meshgrid(mu_vec,beta_vec);
initial_condition = rand();

% -- We generate and save the orbit -- --
X_trajectory = zeros(grid_points, grid_points, N);

% We store the value of the initial condition in the first layer
X_trajectory(:, :, 1) = initial_condition;

% Loop to calculate the following 199 iterations
for k=1:(N-1)
    % Extraction of the actual layer (matrix 100x100)
    x_actual = X_trajectory(:, :, k);

    % Calculation of the following iteration by applying f to the whole matrix
    x_next = f(x_actual, A, B);

    % We store the result in the next layer
    X_trajectory(:, :, k+1) = x_next;
end

% -- Initializing a 2D mesh to store the resultsalts --
Sum_Lyapunov = zeros(grid_points, grid_points);

% Loop to store values from 1 to 200
for i=1:N
    x_k = X_trajectory(:, :, i);

    % We evaluate the derivative f' using the matrices A and B
    derivative = f_d(x_k, A, B);
    

    % We calculate the logarithm of the absolute value
    % and add it to the stored value
    Sum_Lyapunov = Sum_Lyapunov + log(abs(derivative));
end

Lyapunov = Sum_Lyapunov/N;

figure;

% -- Plotting the results --
surf(B, A, Lyapunov);
shading interp; 
colormap jet;
colorbar;
xlabel('\beta');
ylabel('\mu');
zlabel('Lyapunov Exponent (\lambda)');
view(-45, 45);
