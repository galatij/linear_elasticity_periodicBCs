# A FE code for 2D linear elasticity 
### Stefano Galati
### November 2025

The code contains a simple Finite Element implementation for two-dimensional problems of standard linear elasticity with periodic boundary conditions.
The aim is to use this code to solve cell problems in the framework of mathematical homogenization, in order to derive the effective parameters of the upscaled problem.

The equations are implemented in primal form, with the displacement as the only unknown. P1 elements are used over a structured triangular mesh. In `periodicBCs.m` the matrix is transformed into a reduced matrix for the imposition of boundary conditions.
Since the solution is unique up to an additive constant, a zero-average is imposed through Lagrange multipliers.
