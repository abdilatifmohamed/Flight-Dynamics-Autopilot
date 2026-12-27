function [A, B, E, d] = longitudinal(a)
%LONGITUDINAL  Linear longitudinal model, states x = [u w q theta], input elevator.
%
%   dx/dt = A x + B de + E w_gust      (Nelson 1998, ch. 4; Z_wdot and Z_q neglected)
%   u, w in m/s, q in rad/s, theta in rad. w_gust is the vertical air velocity
%   along body z (positive down, a downdraft); the aerodynamics see w - w_gust.

Q = 0.5*a.rho*a.u0^2;  S = a.S;  c = a.c;  u0 = a.u0;  m = a.m;

d.Xu  = -2*a.CD0*Q*S/(m*u0);
d.Zu  = -2*a.CL0*Q*S/(m*u0);
d.Xw  = -(a.CDa - a.CL0)*Q*S/(m*u0);
d.Zw  = -(a.CLa + a.CD0)*Q*S/(m*u0);
d.Mw  = a.Cma*Q*S*c/(a.Iy*u0);
d.Mwd = a.Cmad*c/(2*u0)*Q*S*c/(a.Iy*u0);
d.Mq  = a.Cmq*c/(2*u0)*Q*S*c/a.Iy;
d.Zde = -a.CLde*Q*S/m;
d.Mde = a.Cmde*Q*S*c/a.Iy;

A = [d.Xu,           d.Xw,                 0,                 -a.g;
     d.Zu,           d.Zw,                 u0,                 0;
     d.Mwd*d.Zu,     d.Mw + d.Mwd*d.Zw,    d.Mq + d.Mwd*u0,    0;
     0,              0,                    1,                  0];
B = [0; d.Zde; d.Mde + d.Mwd*d.Zde; 0];
E = -[d.Xw; d.Zw; d.Mw + d.Mwd*d.Zw; 0];
end
