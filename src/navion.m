function a = navion()
%NAVION  Navion light aircraft at sea level, 176 ft/s (Mach 0.158), stability axes.
%
%   Data: G. L. Teper, "Aircraft Stability and Control Data", NASA CR-96008
%   (1969), Section X. The same airplane and data are used in R. C. Nelson,
%   "Flight Stability and Automatic Control", 2nd ed. (1998).
%
%   The report gives US units; they are converted to SI here. All
%   derivatives are per radian.

ft = 0.3048; lbf = 4.4482216; slug = 14.5939029; slugft2 = 1.35581795;

a.name = 'Navion';
a.g    = 9.80665;
a.W    = 2750*lbf;            % weight [N]
a.m    = a.W/a.g;             % mass [kg]
a.u0   = 176*ft;              % trim speed [m/s]
a.rho  = 0.002378*slug/ft^3;  % air density [kg/m^3]
a.S    = 184*ft^2;            % wing area [m^2]
a.b    = 33.4*ft;             % span [m]
a.c    = 5.7*ft;              % mean chord [m]
a.Ix   = 1048*slugft2;        % [kg m^2]
a.Iy   = 3000*slugft2;
a.Iz   = 3530*slugft2;
a.h_cg = 0.295;               % CG position, fraction of the mean chord (Fig. X-1)
a.St   = 43*ft^2;             % horizontal tail area [m^2]   (Nelson 1998, Navion
a.lt   = 16*ft;               % tail arm from the CG [m]      example in ch. 2)

% longitudinal (Table X-B)
a.CL0  = 0.41;   a.CD0  = 0.05;
a.CLa  = 4.44;   a.CDa  = 0.330;  a.CLde = 0.355;
a.Cma  = -0.683; a.Cmad = -4.36;  a.Cmq  = -9.96;
a.Cmde = -0.870;   % from the report's dimensional M_de = -11.19 1/s^2 (Table X-D)

% lateral-directional (Table X-C)
a.Cyb  = -0.564; a.Cyda = 0;       a.Cydr = 0.157;
a.Clb  = -0.074; a.Clp  = -0.410;  a.Clr  = 0.107;
a.Clda = 0.1342; a.Cldr = 0.0118;
a.Cnb  = 0.0701; a.Cnp  = -0.0575; a.Cnr  = -0.125;
a.Cnda = -0.00346; a.Cndr = -0.0717;
end
