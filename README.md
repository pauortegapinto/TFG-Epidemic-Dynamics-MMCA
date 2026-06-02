# Study of the spread of epidemics in networks using dynamic systems
MATLAB source code for the Bachelor Thesis: Study of the spread of epidemics in networks using dynamic systems

This repository contains the numerical simulation and stability analysis code developed for my Bachelor's Thesis: Study of Epidemic Spread in Networks Using Dynamical Systems. 

The project investigates the dynamics of a discrete-time epidemic model using a modified Microscopic Markov Chain Approach (MMCA). It explores the mathematical skeleton governing the spread of infectious diseases across different network topologies (n-regular and star graphs).

## Repository Structure

The repository consists of four main MATLAB scripts used to generate the bifurcation diagrams, stability maps, and Lyapunov exponent surfaces presented in the thesis:

* **`plot3D_central_node_star_graph.m`**
  Simulates the MMCA model on a star graph topology. It plots a 3D surface of the asymptotic infection probability of the central node at equilibrium, visually capturing the transcritical bifurcation (transition to the endemic state) and the onset of period-two oscillations.

* **`stability_nontrivial_fixed_point_star_graph.m`**
  Numerically investigates the local stability of the non-trivial (endemic) fixed point in the two-dimensional star graph model. It computes the Jacobian matrix and its eigenvalues to classify the stability of the new endemic state across the parameter space as stable, unstable, or a saddle point.

* **`lyapunov_exponent_n_regular_graph.m`**
  Computes the Lyapunov exponent for the discrete dynamical system associated with an n-regular graph over the parameter space (beta, mu). It verifies the global predictability and the complete absence of chaotic regimes in homogeneous populations.

* **`max_lyapunov_exponent_star_graph.m`**
  Computes the maximum Lyapunov exponent for the 2D star graph system using continuous Gram-Schmidt orthogonalization. It provides rigorous numerical evidence that the system does not degrade into deterministic chaos, despite exhibiting period-doubling bifurcations in highly heterogeneous structures.

## Requirements

* MATLAB (The scripts use standard core functions and do not require additional toolboxes).

## Usage

Each script is entirely self-contained. Simply open the desired `.m` file in MATLAB and click **Run**. The scripts will automatically calculate the data and generate the corresponding 3D surfaces or 2D heatmaps. 

## References

This computational work builds upon the mathematical foundations established in:
* Arenas, A., Garijo, A., Gómez, S., & Villadelprat, J. (2023). *Bifurcation analysis of the Microscopic Markov Chain Approach to contact-based epidemic spreading in networks*. Chaos, Solitons & Fractals.
