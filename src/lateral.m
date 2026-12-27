function [A, B, d] = lateral(a)
%LATERAL  Linear lateral-directional model, states x = [beta p r phi], inputs [da dr].
%
%   dx/dt = A x + B [da; dr]          (Nelson 1998, ch. 5; Y_p, Y_r and I_xz neglected)
%   beta and phi in rad, p and r in rad/s.

Q = 0.5*a.rho*a.u0^2;  qs = Q*a.S;  qsb = qs*a.b;  u0 = a.u0;  k = a.b/(2*u0);

d.Yb  = qs*a.Cyb/a.m;
d.Lb  = qsb*a.Clb/a.Ix;    d.Nb  = qsb*a.Cnb/a.Iz;
d.Lp  = qsb*a.Clp/a.Ix*k;  d.Np  = qsb*a.Cnp/a.Iz*k;
d.Lr  = qsb*a.Clr/a.Ix*k;  d.Nr  = qsb*a.Cnr/a.Iz*k;
d.Lda = qsb*a.Clda/a.Ix;   d.Ldr = qsb*a.Cldr/a.Ix;
d.Nda = qsb*a.Cnda/a.Iz;   d.Ndr = qsb*a.Cndr/a.Iz;

A = [d.Yb/u0,  0,     -1,    a.g/u0;
     d.Lb,     d.Lp,  d.Lr,  0;
     d.Nb,     d.Np,  d.Nr,  0;
     0,        1,     0,     0];
B = [qs*a.Cyda/(a.m*u0),  qs*a.Cydr/(a.m*u0);
     d.Lda,               d.Ldr;
     d.Nda,               d.Ndr;
     0,                   0];
end
