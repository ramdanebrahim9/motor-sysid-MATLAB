function [A, B, C, D] = coastDownODE(p1, p2, Ts)
% p1 = B/J   [1/s]       viscous friction / inertia
% p2 = tau_c/J [rad/s²]  Coulomb friction / inertia

A = -p1;
B = -p2;
C = 1;
D = 0;