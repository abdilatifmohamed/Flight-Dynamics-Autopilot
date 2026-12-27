function ap = approximations(a, dlon, dlat)
%APPROXIMATIONS  Classic hand formulas for the five modes, to compare with the exact roots.
%
%   Short period, phugoid (Lanchester), roll and Dutch roll: Nelson (1998), ch. 4-5.
%   Spiral: low-frequency approximation (McRuer, Ashkenas and Graham, 1973).

u0 = a.u0;  g = a.g;

% short period: constant speed, two degrees of freedom (alpha, q)
Za = u0*dlon.Zw;  Ma = u0*dlon.Mw;  Mad = u0*dlon.Mwd;
ap.short_period.wn   = sqrt(Za*dlon.Mq/u0 - Ma);
ap.short_period.zeta = -(dlon.Mq + Mad + Za/u0)/(2*ap.short_period.wn);

% phugoid: constant angle of attack, energy exchange (Lanchester)
ap.phugoid.wn   = sqrt(2)*g/u0;
ap.phugoid.zeta = (a.CD0/a.CL0)/sqrt(2);

% roll: pure rolling, one degree of freedom
ap.roll.lambda = dlat.Lp;

% spiral
ap.spiral.lambda = g/u0*(dlat.Lb*dlat.Nr - dlat.Nb*dlat.Lr)/(dlat.Lp*dlat.Nb - dlat.Lb*dlat.Np);

% Dutch roll: sideslip and yaw only
ap.dutch_roll.wn   = sqrt((dlat.Yb*dlat.Nr + u0*dlat.Nb)/u0);
ap.dutch_roll.zeta = -(dlat.Yb + u0*dlat.Nr)/(2*u0*ap.dutch_roll.wn);
end
