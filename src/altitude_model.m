function [Aa, Ba, Ea] = altitude_model(a)
%ALTITUDE_MODEL  Longitudinal model with altitude and its error integral added.
%
%   States x = [u w q theta h z]:  dh/dt = u0*theta - w,  dz/dt = h - h_ref.

[A, B, E] = longitudinal(a);
Aa = zeros(6);
Aa(1:4, 1:4) = A;
Aa(5, :) = [0, -1, 0, a.u0, 0, 0];
Aa(6, 5) = 1;
Ba = [B; 0; 0];
Ea = [E; 0; 0];
end
