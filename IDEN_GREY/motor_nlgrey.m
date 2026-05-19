function [dx, y] = motor_nlgrey(t, x, u, R, L, Ke, J, BJ, tcJ, tsJ, ws, varargin)

omega = x(1);
i     = x(2);
V     = u(1);

fric   = BJ*omega + tcJ + (tsJ - tcJ) * exp(-(omega/ws)^2);
domega = (Ke/J)*i - fric;
di     = (1/L)*(V - R*i - Ke*omega);

dx = [domega; di];   % column — was [omega, i] row, that was the crash
y  = [omega;  i];    % column — same fix

end