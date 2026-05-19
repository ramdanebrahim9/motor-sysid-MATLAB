%% ===============================
% motor_grey.m  — save as separate file
% ===============================

function [A, B, C, D, K, x0] = motor_grey(R, L, Ke, J, BJ, tcJ, Ts)
%  States:  x = [omega ; i]
%  Inputs:  u = [V ; 1]
%  Outputs: y = [omega ; i]

A = [ -BJ,      Ke/J  ;
      -Ke/L,   -R/L   ];

B = [  0,      -tcJ   ;
       1/L,     0     ];

C  = eye(2);
D  = zeros(2,2);
K  = zeros(2,2);
x0 = [0; 0];

end