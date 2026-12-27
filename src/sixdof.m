function [f, x0, c0] = sixdof(a)
%SIXDOF  Nonlinear six-degree-of-freedom model of the aircraft, trimmed in level flight.
%
%   [f, x0, c0] = sixdof(a) returns the right-hand side f(x, c), the trim state x0
%   and the trim controls c0.
%
%   States x = [u v w p q r phi theta psi x_north y_east h]  (body axes, SI units)
%   Controls c = [elevator aileron rudder thrust]            (rad, rad, rad, N)
%
%   The full rigid-body equations (Nelson 1998, ch. 3) with the same aerodynamic
%   data as the linear models. The body axes are the stability axes of the data
%   report and I_xz = 0, as in the report. The aerodynamic coefficients stay linear
%   in alpha, beta and the rates, so there is no stall: results with large angles
%   of attack are not physical. Thrust is a force along the x axis.

f  = @(x, c) rhs(a, x, c);
[x0, c0] = trim(a, f);
end

function dx = rhs(a, x, c)
u = x(1); v = x(2); w = x(3); p = x(4); q = x(5); r = x(6);
phi = x(7); theta = x(8);
de = c(1); da = c(2); dr = c(3); T = c(4);

V = sqrt(u^2 + v^2 + w^2);
alpha = atan2(w, u);
beta  = asin(v/V);
qS = 0.5*a.rho*V^2*a.S;
g = a.g; m = a.m;

% forces: lift and drag rotated from wind to body axes
CL = a.CL0 + a.CLa*alpha + a.CLde*de;
CD = a.CD0 + a.CDa*alpha;
CY = a.Cyb*beta + a.Cyda*da + a.Cydr*dr;
X = qS*(-CD*cos(alpha) + CL*sin(alpha)) + T;
Y = qS*CY;
Z = qS*(-CD*sin(alpha) - CL*cos(alpha));

sp = sin(phi); cp = cos(phi); st = sin(theta); ct = cos(theta);
du = r*v - q*w - g*st      + X/m;
dv = p*w - r*u + g*ct*sp   + Y/m;
dw = q*u - p*v + g*ct*cp   + Z/m;

% moments; alpha_dot from the force equations (forces do not depend on it)
alpha_dot = (u*dw - w*du)/(u^2 + w^2);
kc = a.c/(2*V);  kb = a.b/(2*V);
Cm = a.Cma*alpha + a.Cmad*alpha_dot*kc + a.Cmq*q*kc + a.Cmde*de;
Cl = a.Clb*beta + a.Clp*p*kb + a.Clr*r*kb + a.Clda*da + a.Cldr*dr;
Cn = a.Cnb*beta + a.Cnp*p*kb + a.Cnr*r*kb + a.Cnda*da + a.Cndr*dr;
dp = (qS*a.b*Cl + (a.Iy - a.Iz)*q*r)/a.Ix;
dq = (qS*a.c*Cm + (a.Iz - a.Ix)*p*r)/a.Iy;
dr_ = (qS*a.b*Cn + (a.Ix - a.Iy)*p*q)/a.Iz;

% attitude (Euler angles) and position
dphi   = p + (q*sp + r*cp)*st/ct;
dtheta = q*cp - r*sp;
dpsi   = (q*sp + r*cp)/ct;
psi = x(9); s_ = sin(psi); c_ = cos(psi);
R = [ct*c_, sp*st*c_ - cp*s_, cp*st*c_ + sp*s_;      % body to north-east-down
     ct*s_, sp*st*s_ + cp*c_, cp*st*s_ - sp*c_;
     -st,   sp*ct,            cp*ct];
vel = R*[u; v; w];

dx = [du; dv; dw; dp; dq; dr_; dphi; dtheta; dpsi; vel(1); vel(2); -vel(3)];
end

function [x0, c0] = trim(a, f)
% level flight at the reference speed: solve for alpha, elevator and thrust
% (theta = alpha) with Newton's method and a finite-difference Jacobian
y = [0; 0; a.CD0*0.5*a.rho*a.u0^2*a.S];
state = @(y) [a.u0*cos(y(1)); 0; a.u0*sin(y(1)); 0; 0; 0; 0; y(1); 0; 0; 0; 0];
ctrl  = @(y) [y(2); 0; 0; y(3)];
res   = @(y) f(state(y), ctrl(y));
pick  = [1, 3, 5];                                    % du, dw, dq
for it = 1:20
    F = res(y);  F = F(pick);
    J = zeros(3);
    for k = 1:3
        e = zeros(3, 1);  e(k) = 1e-6*max(1, abs(y(k)));
        Fk = res(y + e);
        J(:, k) = (Fk(pick) - F)/e(k);
    end
    step = J\F;
    y = y - step;
    if norm(step) < 1e-12*max(1, norm(y)), break; end
end
x0 = state(y);
c0 = ctrl(y);
end
