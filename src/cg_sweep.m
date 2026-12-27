function s = cg_sweep(a, h, K)
%CG_SWEEP  Longitudinal dynamics and autopilot stability as the CG moves.
%
%   h is a vector of CG positions (fraction of the mean chord). K is the
%   altitude-hold gain designed at the nominal CG; it is kept fixed, as it
%   would be in a real autopilot that does not know the loading.
%
%   Returns the static margin, short-period frequency, damping and CAP,
%   phugoid damping, and the largest real part of the open-loop and the
%   closed-loop (with K) eigenvalues at each CG.

n_alpha = 0.5*a.rho*a.u0^2*a.S*a.CLa/a.W;     % load factor per radian of alpha
s.h  = h(:).';
s.hn = a.h_cg - a.Cma/a.CLa;                  % stick-fixed neutral point
s.n_alpha = n_alpha;
nh = numel(s.h);
[s.margin, s.sp_wn, s.sp_zeta, s.cap, s.ph_zeta, s.open, s.closed] = deal(nan(1, nh));

for i = 1:nh
    b = at_cg(a, s.h(i));
    s.margin(i) = -b.Cma/b.CLa;
    Alon = longitudinal(b);
    m = modes(Alon, lateral(b));
    s.sp_wn(i)   = m.short_period.wn;
    s.sp_zeta(i) = m.short_period.zeta;
    s.cap(i)     = m.short_period.wn^2/n_alpha;
    s.ph_zeta(i) = m.phugoid.zeta;
    s.open(i)    = max(real(eig(Alon)));
    [Aa, Ba] = altitude_model(b);
    s.closed(i)  = max(real(eig(Aa - Ba*K)));
end
end
