function b = at_cg(a, h)
%AT_CG  Aircraft data with the centre of gravity moved to h (fraction of the mean chord).
%
%   Moving the CG aft by (h - h0) chords makes the airplane less stable in pitch:
%       Cm_alpha(h) = Cm_alpha(h0) + CL_alpha*(h - h0)          (Nelson 1998, ch. 2)
%   and shortens the tail arm by (h - h0)*c. The pitch damping derivatives come
%   mostly from the tail and scale with the tail arm squared, the elevator power
%   with the tail arm:
%       Cm_q, Cm_alphadot ~ lt^2,     Cm_de ~ lt                (Nelson 1998, ch. 3)
%   Lift derivatives, mass and inertia are kept.

s = (a.lt - (h - a.h_cg)*a.c)/a.lt;
b = a;
b.h_cg = h;
b.lt   = a.lt*s;
b.Cma  = a.Cma + a.CLa*(h - a.h_cg);
b.Cmq  = a.Cmq*s^2;
b.Cmad = a.Cmad*s^2;
b.Cmde = a.Cmde*s;
end
