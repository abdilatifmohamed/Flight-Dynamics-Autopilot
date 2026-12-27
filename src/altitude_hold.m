function r = altitude_hold(a, h_cmd, t_end, K)
%ALTITUDE_HOLD  LQR altitude-hold autopilot on the elevator, with integral action.
%
%   States x = [u w q theta h z] (see altitude_model). The command is passed
%   through a first-order filter (5 s) so the climb is smooth, and the elevator
%   is limited to +-20 deg. Throttle is fixed, so the airspeed is not held.
%   Pass K to fly a gain designed elsewhere (for example at another CG);
%   otherwise the LQR gain is designed for this aircraft.
%
%   Two runs: a step in commanded altitude, and a 1-cos downdraft of 5 m/s
%   (3 s long) with and without the autopilot.

if nargin < 2, h_cmd = 30; end
if nargin < 3, t_end = 60; end
[Aa, Ba, Ea] = altitude_model(a);

r.Q = diag([0.01, 0.01, 1, 10, 0.1, 0.01]);   % weights on u, w, q, theta, h, z
r.R = 50;                                     % weight on elevator
if nargin < 4 || isempty(K)
    [r.K, r.P] = lqr_gain(Aa, Ba, r.Q, r.R);
else
    r.K = K;
end
r.closed_loop = eig(Aa - Ba*r.K);
r.de_max = 20*pi/180;
r.t = (0:0.01:t_end).';
tf = 5;                                       % command filter time constant [s]

% step in altitude command; extra state 7 is the filtered reference h_ref
X = rk4(@step_rhs, r.t, zeros(7, 1));
r.step.x     = X(:, 1:6);
r.step.h_ref = X(:, 7);
r.step.de    = zeros(numel(r.t), 1);
for i = 1:numel(r.t)
    r.step.de(i) = elevator(error_state(X(i, :).'));
end
r.step.h_cmd = h_cmd;

% downdraft, autopilot off and on
r.gust.wg = arrayfun(@gust, r.t);
for on = [0, 1]
    f = @(t, x) Aa*x + Ba*(on*elevator(x)) + Ea*gust(t);
    Xg = rk4(f, r.t, zeros(6, 1));
    if on, r.gust.on = Xg; else, r.gust.off = Xg; end
end

    function de = elevator(x)
        de = min(max(-r.K*x, -r.de_max), r.de_max);
    end

    function e = error_state(x)
        % [u w q theta h-h_ref z] from the 7-state vector
        e = [x(1:4); x(5) - x(7); x(6)];
    end

    function dx = step_rhs(~, x)
        dx = zeros(7, 1);
        dx(1:6) = Aa*x(1:6) + Ba*elevator(error_state(x));
        dx(6) = x(5) - x(7);              % integral of the altitude error
        dx(7) = (h_cmd - x(7))/tf;        % command filter
    end
end

function wg = gust(t)
% 1-cos downdraft: 5 m/s peak, from t = 5 s to 8 s
if t >= 5 && t <= 8
    wg = 2.5*(1 - cos(2*pi*(t - 5)/3));
else
    wg = 0;
end
end
