function m = modes(Alon, Alat)
%MODES  Eigenvalues of the linear models, sorted into the five classic modes.
%
%   Longitudinal: the two fastest roots form the short period, the two slowest the
%   phugoid. Each pair is described by its quadratic s^2 + 2 zeta wn s + wn^2, which
%   also works when the roots are real (zeta > 1). A pair with one unstable real
%   root (divergence) gets wn = zeta = NaN.
%   Lateral: the fastest real root is the roll mode, the slowest the spiral, and the
%   complex pair the Dutch roll.

lon = eig(Alon);
[~, i] = sort(abs(lon), 'descend');
lon = lon(i);
m.short_period = pair_info(lon(1), lon(2));
m.phugoid      = pair_info(lon(3), lon(4));

lat  = eig(Alat);
re   = real(lat(abs(imag(lat)) < 1e-9));
[~, i] = sort(abs(re), 'descend');
m.roll       = root_info(re(i(1)));
m.spiral     = root_info(re(i(end)));
m.dutch_roll = pair_info(lat(imag(lat) > 1e-9), lat(imag(lat) < -1e-9));
end

function s = pair_info(l1, l2)
s = root_info(l1);
if imag(l2) > imag(l1), s = root_info(l2); end   % keep the root with positive imaginary part
p = real(l1*l2);
if p > 0
    s.wn   = sqrt(p);                          % natural frequency [rad/s]
    s.zeta = -real(l1 + l2)/(2*s.wn);          % damping ratio
else
    s.wn = NaN;  s.zeta = NaN;
end
end

function s = root_info(lambda)
s.lambda = lambda;
s.wn     = abs(lambda);
s.zeta   = -real(lambda)/abs(lambda);
s.t_half = log(2)/abs(real(lambda));        % time to half (or double) amplitude [s]
s.tau    = -1/real(lambda);                 % time constant [s] (real roots)
if imag(lambda) ~= 0
    s.period = 2*pi/abs(imag(lambda));      % [s]
else
    s.period = Inf;
end
end
