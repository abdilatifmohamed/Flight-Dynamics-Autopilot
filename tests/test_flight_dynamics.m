function tests = test_flight_dynamics
%TEST_FLIGHT_DYNAMICS  Run with:  runtests('tests')
tests = functiontests(localfunctions);
end

function setupOnce(tc)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))), 'src'));
tc.TestData.a = navion();
end

function test_modes_match_nasa_report(tc)
% NASA CR-96008, Navion, Tables X-F to X-H
a = tc.TestData.a;
m = modes(longitudinal(a), lateral(a));
verifyEqual(tc, m.short_period.wn, 3.6083, 'RelTol', 0.005);
verifyEqual(tc, m.phugoid.wn, 0.2137, 'RelTol', 0.005);
verifyEqual(tc, m.phugoid.zeta, 0.0801, 'RelTol', 0.01);
verifyEqual(tc, -real(m.roll.lambda), 8.435, 'RelTol', 0.005);
verifyEqual(tc, -real(m.spiral.lambda), 0.00876, 'RelTol', 0.01);
verifyEqual(tc, m.dutch_roll.wn, 2.385, 'RelTol', 0.005);
verifyEqual(tc, m.dutch_roll.zeta, 0.204, 'RelTol', 0.01);
end

function test_control_derivatives_match_report(tc)
% dimensional values in the report (US units, 1/s^2 or ft/s^2 per rad)
a = tc.TestData.a;
[~, ~, ~, dlon] = longitudinal(a);
[~, ~, dlat] = lateral(a);
verifyEqual(tc, dlon.Zde/0.3048, -28.17, 'RelTol', 0.005);
verifyEqual(tc, dlon.Mde, -11.19, 'RelTol', 0.005);
verifyEqual(tc, dlat.Lda, 28.98, 'RelTol', 0.005);
verifyEqual(tc, dlat.Ndr, -4.597, 'RelTol', 0.005);
end

function test_lqr_solves_riccati(tc)
A = [0 1; -2 -0.5];  B = [0; 1];  Q = eye(2);  R = 0.1;
[K, P] = lqr_gain(A, B, Q, R);
residual = A.'*P + P*A - P*B*(R\B.')*P + Q;
verifyLessThan(tc, max(abs(residual(:))), 1e-10);
verifyTrue(tc, all(real(eig(A - B*K)) < 0));
end

function test_rk4_is_fourth_order(tc)
f = @(t, x) -x;
err = zeros(1, 2);
for k = 1:2
    t = linspace(0, 1, 10*2^(k-1) + 1);
    X = rk4(f, t, 1);
    err(k) = abs(X(end) - exp(-1));
end
verifyEqual(tc, err(1)/err(2), 16, 'RelTol', 0.1);
end

function test_altitude_hold_reaches_command(tc)
r = altitude_hold(tc.TestData.a, 30, 60);
verifyTrue(tc, all(real(r.closed_loop) < 0));
verifyEqual(tc, r.step.x(end, 5), 30, 'AbsTol', 0.6);
verifyLessThan(tc, max(abs(r.step.de)), r.de_max + eps);
verifyLessThan(tc, max(abs(r.gust.on(:, 5))), max(abs(r.gust.off(:, 5))));
end

function test_yaw_damper_adds_damping(tc)
a = tc.TestData.a;
m = modes(longitudinal(a), lateral(a));
r = yaw_damper(a, 0.5);
verifyGreaterThan(tc, r.zeta, 0.4);
verifyGreaterThan(tc, r.zeta, 2*m.dutch_roll.zeta);
end

function test_at_cg_keeps_nominal_aircraft(tc)
a = tc.TestData.a;
b = at_cg(a, a.h_cg);
verifyEqual(tc, [b.Cma b.Cmq b.Cmad b.Cmde b.lt], [a.Cma a.Cmq a.Cmad a.Cmde a.lt], 'RelTol', 1e-12);
end

function test_neutral_point(tc)
% stick-fixed neutral point: Cm_alpha = 0 there, and the short period diverges just aft of it
a = tc.TestData.a;
s = cg_sweep(a, [0.44 0.46], zeros(1, 6));
verifyEqual(tc, s.hn, 0.4488, 'AbsTol', 1e-3);
verifyEqual(tc, at_cg(a, s.hn).Cma, 0, 'AbsTol', 1e-12);
verifyLessThan(tc, s.open(1), 0);
verifyGreaterThan(tc, s.open(2), 0);
end

function test_autopilot_works_across_cg_range(tc)
a = tc.TestData.a;
r = altitude_hold(a, 30, 60);
s = cg_sweep(a, 0.15:0.01:0.45, r.K);
verifyTrue(tc, all(s.closed < 0));
end

function test_sixdof_matches_linear_models(tc)
% the nonlinear model, linearised at its trim, must give the same modes
a = tc.TestData.a;
[f, x0, c0] = sixdof(a);
dx = f(x0, c0);
verifyLessThan(tc, norm(dx(1:9)), 1e-9);              % trimmed (position still moves)
J = linearize(f, x0, c0);
l6 = eig(J(1:8, 1:8));
l6 = sort(l6(abs(l6) > 1e-6), 'ComparisonMethod', 'real');
ll = sort([eig(longitudinal(a)); eig(lateral(a))], 'ComparisonMethod', 'real');
verifyEqual(tc, l6, ll, 'RelTol', 0.01, 'AbsTol', 1e-3);   % abs for the slow spiral root
end

function test_small_climb_same_on_sixdof(tc)
a = tc.TestData.a;
lin = altitude_hold(a, 30, 60);
six = sixdof_climb(a, lin.K, 30, lin.t);
verifyLessThan(tc, max(abs(six.h - lin.step.x(:, 5))), 0.5);
end
