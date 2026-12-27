function main()
%MAIN  Flight dynamics and autopilot design for the Navion light aircraft.
%
%   Builds the linear longitudinal and lateral models from the published
%   stability derivatives, finds the five dynamic modes, compares them with
%   the values in the NASA data report and with hand approximations, checks
%   the handling qualities, and designs two autopilots: an LQR altitude hold
%   and a yaw damper. Then it moves the CG along the chord to find the safe
%   CG range and to check that the same autopilot still works across it.
%   Last, it flies the autopilot on a nonlinear 6-DOF model to see how large
%   a climb the linear design can handle. Figures are written to images/.
%
%   Uses core MATLAB only (no toolboxes).

root = fileparts(mfilename('fullpath'));
addpath(fullfile(root, 'src'));
out = fullfile(root, 'images');
if ~exist(out, 'dir'), mkdir(out); end

a = navion();
[Alon, Blon, ~, dlon] = longitudinal(a);
[Alat, ~, dlat] = lateral(a);
m  = modes(Alon, Alat);
ap = approximations(a, dlon, dlat);

fprintf('\n%s at %.1f m/s, sea level, %.0f kg\n', a.name, a.u0, a.m);

% ---------------------------------------------------------------- modes
% Published mode values for this flight condition, NASA CR-96008 Tables X-F to X-H
nasa.sp_wn = 3.6083;  nasa.ph_wn = 0.2137;  nasa.ph_zeta = 0.0801;
nasa.roll = 8.435;    nasa.spiral = 0.00876;
nasa.dr_wn = 2.385;   nasa.dr_zeta = 0.204;

fprintf('\n%-26s %12s %12s %12s\n', 'Mode', 'this code', 'NASA report', 'hand formula');
row('short period wn [rad/s]', m.short_period.wn, nasa.sp_wn, ap.short_period.wn);
row('short period zeta',       m.short_period.zeta, NaN, ap.short_period.zeta);
row('phugoid wn [rad/s]',      m.phugoid.wn, nasa.ph_wn, ap.phugoid.wn);
row('phugoid zeta',            m.phugoid.zeta, nasa.ph_zeta, ap.phugoid.zeta);
row('roll 1/tau [1/s]',        -real(m.roll.lambda), nasa.roll, -ap.roll.lambda);
row('spiral 1/tau [1/s]',      -real(m.spiral.lambda), nasa.spiral, -ap.spiral.lambda);
row('Dutch roll wn [rad/s]',   m.dutch_roll.wn, nasa.dr_wn, ap.dutch_roll.wn);
row('Dutch roll zeta',         m.dutch_roll.zeta, nasa.dr_zeta, ap.dutch_roll.zeta);
fprintf('Periods: short period %.2f s, phugoid %.1f s, Dutch roll %.2f s\n', ...
        m.short_period.period, m.phugoid.period, m.dutch_roll.period);

% ---------------------------------------------------------------- handling qualities
n_alpha = 0.5*a.rho*a.u0^2*a.S*a.CLa/a.W;
hq = handling_qualities(m, n_alpha);
fprintf('\nHandling qualities, MIL-F-8785C Class I, Category B, Level 1\n');
for i = 1:numel(hq)
    fprintf('  %-30s %9.3f   %-28s %s\n', hq(i).name, hq(i).value, hq(i).rule, pass_text(hq(i).pass));
end

% ---------------------------------------------------------------- autopilots
ah = altitude_hold(a, 30, 60);
h  = ah.step.x(:, 5);
i10 = find(h > 0.1*ah.step.h_cmd, 1);  i90 = find(h > 0.9*ah.step.h_cmd, 1);
settle = ah.t(find(abs(h - ah.step.h_cmd) > 0.02*ah.step.h_cmd, 1, 'last'));
fprintf('\nAltitude hold (LQR), 30 m climb command\n');
fprintf('  gains K = [%s]\n', sprintf(' %.4f', ah.K));
fprintf('  slowest closed-loop pole %.4f 1/s (all stable: %s)\n', max(real(ah.closed_loop)), ...
        pass_text(all(real(ah.closed_loop) < 0)));
fprintf('  rise time %.1f s, overshoot %.1f %%, 2%% settling %.1f s\n', ...
        ah.t(i90) - ah.t(i10), 100*max(0, max(h) - ah.step.h_cmd)/ah.step.h_cmd, settle);
fprintf('  peak elevator %.1f deg, peak pitch %.1f deg, speed change %.1f m/s\n', ...
        max(abs(ah.step.de))*180/pi, max(abs(ah.step.x(:, 4)))*180/pi, max(abs(ah.step.x(:, 1))));
fprintf('  5 m/s downdraft: altitude loss %.1f m without, %.1f m with the autopilot\n', ...
        max(abs(ah.gust.off(:, 5))), max(abs(ah.gust.on(:, 5))));

yd = yaw_damper(a, 0.5);
fprintf('\nYaw damper, gain %.1f s, washout %.0f s\n', yd.k, yd.tau);
fprintf('  Dutch roll damping %.3f -> %.3f, frequency %.2f -> %.2f rad/s\n', ...
        m.dutch_roll.zeta, yd.zeta, m.dutch_roll.wn, yd.wn);

% ---------------------------------------------------------------- CG range
cg = cg_sweep(a, 0.05:0.005:0.50, ah.K);
lvl1 = cg.sp_zeta >= 0.30 & cg.sp_zeta <= 2.0 & cg.cap >= 0.085 & cg.cap <= 3.6 & cg.open < 0;
i_real = find(isnan(cg.sp_wn) | cg.sp_zeta >= 1, 1);
fprintf('\nCG range (nominal CG %.3f of the mean chord)\n', a.h_cg);
fprintf('  neutral point %.3f, static margin at nominal CG %.3f\n', cg.hn, cg.hn - a.h_cg);
fprintf('  short period becomes two real roots at h = %.3f\n', cg.h(i_real));
fprintf('  Level 1 short period (damping and CAP) from %.3f to %.3f\n', ...
        cg.h(find(lvl1, 1)), cg.h(find(lvl1, 1, 'last')));
fprintf('  5 %% static margin rule: aft limit %.3f\n', cg.hn - 0.05);
fprintf('  nominal autopilot stable from %.3f to %.3f\n', ...
        cg.h(find(cg.closed < 0, 1)), cg.h(find(cg.closed < 0, 1, 'last')));
h_test = [0.15, a.h_cg, 0.40, 0.45];
fly = cell(size(h_test));
for i = 1:numel(h_test)
    fly{i} = altitude_hold(at_cg(a, h_test(i)), 30, 60, ah.K);
    hh = fly{i}.step.x(:, 5);
    st = fly{i}.t(find(abs(hh - 30) > 0.6, 1, 'last'));
    fprintf('  h = %.3f: climb overshoot %.1f %%, settling %.1f s, peak pitch %.1f deg\n', ...
            h_test(i), 100*max(0, max(hh) - 30)/30, st, max(abs(fly{i}.step.x(:, 4)))*180/pi);
end

% ---------------------------------------------------------------- nonlinear 6-DOF
[f6, x0, c0] = sixdof(a);
J6 = linearize(f6, x0, c0);
l6 = eig(J6(1:8, 1:8));
l6 = l6(abs(l6) > 1e-6);                     % drop the zero root of heading
ll = [eig(Alon); eig(Alat)];
rel = abs(sort_roots(l6) - sort_roots(ll))./abs(sort_roots(ll));
slow = abs(sort_roots(ll)) < 0.05;              % spiral root, sensitive to the small trim angle
fprintf('\nNonlinear 6-DOF model\n');
fprintf('  trim: alpha %.3f deg, elevator %.3f deg, thrust %.0f N\n', ...
        atan2(x0(3), x0(1))*180/pi, c0(1)*180/pi, c0(4));
fprintf('  linearised at trim, its modes match the linear models within %.2f %% (spiral %.1f %%)\n', ...
        100*max(rel(~slow)), 100*max(rel(slow)));
climbs = [30, 100, 150, 200];
six = cell(size(climbs));  lin = cell(size(climbs));
for i = 1:numel(climbs)
    six{i} = sixdof_climb(a, ah.K, climbs(i), ah.t);
    lin{i} = altitude_hold(a, climbs(i), 60);
    fprintf('  %3d m climb: reaches %6.1f m (linear model %5.1f m), lowest speed %4.1f m/s, alpha up to %+5.1f deg\n', ...
            climbs(i), six{i}.h(end), lin{i}.step.x(end, 5), min(six{i}.speed), ...
            max(six{i}.alpha - six{i}.trim.alpha)*180/pi);
end

% ---------------------------------------------------------------- figures
plot_modes(a, Alon, Blon, Alat, m, out);
plot_altitude(ah, out);
plot_yaw_damper(yd, m, out);
plot_cg(cg, h_test, fly, a, out);
plot_sixdof(climbs, six, lin, a, out);
fprintf('\nFigures written to %s\n', out);
end

% =====================================================================
function row(name, value, nasa, approx)
if isnan(nasa)
    fprintf('%-26s %12.5g %12s %12.5g\n', name, value, '-', approx);
else
    fprintf('%-26s %12.5g %12.5g %12.5g   (%+.2f %%)\n', name, value, nasa, approx, 100*(value/nasa - 1));
end
end

function r = sort_roots(r)
r = sortrows([real(r(:)), imag(r(:))]);
r = r(:, 1) + 1i*r(:, 2);
end

function s = pass_text(ok)
if ok, s = 'PASS'; else, s = 'FAIL'; end
end

function fig = new_figure(position)
% shown on screen in the desktop, hidden when run with matlab -batch
if batchStartupOptionUsed, vis = 'off'; else, vis = 'on'; end
fig = figure('Color', 'w', 'Position', position, 'Visible', vis);
if isprop(fig, 'Theme'), fig.Theme = 'light'; end   % R2025a+ follows the desktop theme
end

function save_figure(fig, file)
set(fig, 'PaperPositionMode', 'auto');
print(fig, file, '-dpng', '-r130');
if batchStartupOptionUsed, close(fig); end
end

function plot_modes(a, Alon, Blon, Alat, m, out)
% s-plane and free responses that show each mode
fig = new_figure([100 100 1150 720]);

subplot(2, 3, 1); hold on; grid on; box on;
roots_lon = eig(Alon); roots_lat = eig(Alat);
plot(real(roots_lon), imag(roots_lon), 'bx', 'MarkerSize', 10, 'LineWidth', 2);
plot(real(roots_lat), imag(roots_lat), 'rs', 'MarkerSize', 8, 'LineWidth', 1.5);
xline(0, 'k-');
text(real(m.short_period.lambda), -imag(m.short_period.lambda), '  short period');
text(real(m.phugoid.lambda), imag(m.phugoid.lambda) + 0.3, '  phugoid');
text(real(m.dutch_roll.lambda), imag(m.dutch_roll.lambda), 'Dutch roll  ', 'HorizontalAlignment', 'right');
text(real(m.roll.lambda), 0.4, 'roll');
text(real(m.spiral.lambda), -0.4, '  spiral');
xlabel('real [1/s]'); ylabel('imaginary [rad/s]'); title('Eigenvalues');
legend('longitudinal', 'lateral', 'Location', 'southwest');

% short period: 1 deg elevator step, first 6 s
t = (0:0.01:6).';
X = rk4(@(tt, x) Alon*x + Blon*(-pi/180), t, zeros(4, 1));
subplot(2, 3, 2); plot(t, X(:, 2)/a.u0*180/pi, t, X(:, 3)*180/pi, 'LineWidth', 1.5); grid on;
xlabel('time [s]'); legend('\alpha [deg]', 'q [deg/s]'); title('Short period: 1 deg elevator step');

% phugoid: start with a 5 m/s speed disturbance
t = (0:0.1:200).';
X = rk4(@(tt, x) Alon*x, t, [5; 0; 0; 0]);
subplot(2, 3, 3); plot(t, X(:, 1), t, X(:, 4)*180/pi, 'LineWidth', 1.5); grid on;
xlabel('time [s]'); legend('u [m/s]', '\theta [deg]'); title('Phugoid: 5 m/s speed disturbance');

% Dutch roll: 2 deg sideslip
t = (0:0.01:15).';
X = rk4(@(tt, x) Alat*x, t, [2*pi/180; 0; 0; 0]);
subplot(2, 3, 4); plot(t, X(:, 1)*180/pi, t, X(:, 3)*180/pi, 'LineWidth', 1.5); grid on;
xlabel('time [s]'); legend('\beta [deg]', 'r [deg/s]'); title('Dutch roll: 2 deg sideslip');

% roll mode: 10 deg/s roll rate
t = (0:0.005:1.5).';
X = rk4(@(tt, x) Alat*x, t, [0; 10*pi/180; 0; 0]);
subplot(2, 3, 5); plot(t, X(:, 2)*180/pi, 'LineWidth', 1.5); grid on;
xlabel('time [s]'); ylabel('p [deg/s]'); title(sprintf('Roll mode: tau = %.2f s', m.roll.tau));

% spiral: 5 deg bank, long time
t = (0:0.1:300).';
X = rk4(@(tt, x) Alat*x, t, [0; 0; 0; 5*pi/180]);
subplot(2, 3, 6); plot(t, X(:, 4)*180/pi, 'LineWidth', 1.5); grid on;
xlabel('time [s]'); ylabel('\phi [deg]'); title(sprintf('Spiral: half bank in %.0f s', m.spiral.t_half));

sgtitle('Navion dynamic modes (open loop)');
save_figure(fig, fullfile(out, 'modes.png'));
end

function plot_altitude(ah, out)
fig = new_figure([100 100 1100 650]);
t = ah.t;
subplot(2, 2, 1); plot(t, ah.step.x(:, 5), t, ah.step.h_ref, '--', 'LineWidth', 1.5); grid on;
ylabel('altitude change [m]'); legend('aircraft', 'filtered command', 'Location', 'southeast');
title('Climb of 30 m with the LQR autopilot');
subplot(2, 2, 3); plot(t, ah.step.de*180/pi, t, ah.step.x(:, 4)*180/pi, t, ah.step.x(:, 1), 'LineWidth', 1.5);
grid on; xlabel('time [s]'); legend('elevator [deg]', 'pitch [deg]', 'speed change [m/s]');
subplot(2, 2, 2); plot(t, ah.gust.off(:, 5), t, ah.gust.on(:, 5), 'LineWidth', 1.5); grid on;
ylabel('altitude change [m]'); legend('no autopilot', 'altitude hold', 'Location', 'southwest');
title('5 m/s downdraft at t = 5 s');
subplot(2, 2, 4); plot(t, ah.gust.wg, 'k', 'LineWidth', 1.5); grid on;
xlabel('time [s]'); ylabel('downdraft [m/s]');
save_figure(fig, fullfile(out, 'altitude_hold.png'));
end

function plot_yaw_damper(yd, m, out)
fig = new_figure([100 100 1100 450]);
subplot(1, 2, 1); hold on; grid on; box on;
L = yd.locus;
G = repmat(yd.gains, size(L, 1), 1);
scatter(real(L(:)), imag(L(:)), 6, G(:), 'filled');
plot(real(m.dutch_roll.lambda)*[1 1], imag(m.dutch_roll.lambda)*[1 -1], 'kx', 'MarkerSize', 10, 'LineWidth', 2);
plot(real(yd.dutch_roll)*[1 1], imag(yd.dutch_roll)*[1 -1], 'ro', 'MarkerSize', 9, 'LineWidth', 2);
zeta = 0.4; r = linspace(0, 4, 2);
plot(-zeta*r, sqrt(1 - zeta^2)*r, 'k:', -zeta*r, -sqrt(1 - zeta^2)*r, 'k:');
xlim([-4 0.5]); ylim([-3 3]);
cb = colorbar; ylabel(cb, 'gain k [s]');
xlabel('real [1/s]'); ylabel('imaginary [rad/s]');
title(sprintf('Root locus: Dutch roll zeta %.2f -> %.2f at k = %.1f', m.dutch_roll.zeta, yd.zeta, yd.k));
subplot(1, 2, 2);
plot(yd.t, yd.off(:, 1)*180/pi, yd.t, yd.on(:, 1)*180/pi, 'LineWidth', 1.5); grid on;
xlabel('time [s]'); ylabel('\beta [deg]'); legend('no yaw damper', 'yaw damper');
title('Sideslip after a 5 deg, 1 s rudder pulse');
save_figure(fig, fullfile(out, 'yaw_damper.png'));
end

function plot_cg(cg, h_test, fly, a, out)
fig = new_figure([100 100 1150 720]);
band = @(lo, hi) patch([cg.h(1) cg.h(end) cg.h(end) cg.h(1)], [lo lo hi hi], ...
                       [0.85 0.95 0.85], 'EdgeColor', 'none');
marks = @() xline([a.h_cg, cg.hn], 'k--', {'nominal', 'neutral point'}, ...
                  'LabelVerticalAlignment', 'bottom');

subplot(2, 2, 1); hold on; grid on; box on;
plot(cg.h, cg.open, 'b', cg.h, cg.closed, 'r', 'LineWidth', 1.5); yline(0, 'k-'); marks();
ylim([-0.05 0.1]);
xlabel('CG position h [fraction of chord]'); ylabel('largest real part [1/s]');
legend('no autopilot', 'with altitude hold', 'Location', 'northwest');
title('Stability');

subplot(2, 2, 2); hold on; grid on; box on;
band(0.30, 2.0);
plot(cg.h, cg.sp_zeta, 'b', cg.h, cg.sp_wn, 'r', 'LineWidth', 1.5); marks();
ylim([0 6]); xlabel('CG position h [fraction of chord]');
legend('Level 1 damping', '\zeta_{sp}', '\omega_{sp} [rad/s]', 'Location', 'northeast');
title('Short period');

subplot(2, 2, 3); hold on; grid on; box on;
band(0.085, 3.6);
plot(cg.h, cg.cap, 'b', 'LineWidth', 1.5); marks();
ylim([0 4]); xlabel('CG position h [fraction of chord]'); ylabel('CAP [1/(g s^2)]');
legend('Level 1', 'CAP', 'Location', 'northeast');
title('Control Anticipation Parameter');

subplot(2, 2, 4); hold on; grid on; box on;
styles = {'-', '--', ':', '-.'};
for i = 1:numel(h_test)
    plot(fly{i}.t, fly{i}.step.x(:, 5), styles{mod(i-1, 4)+1}, 'LineWidth', 1.5);
end
xlabel('time [s]'); ylabel('altitude change [m]');
legend(compose('h = %.3f', h_test), 'Location', 'southeast');
title('30 m climb, same autopilot gains');

sgtitle('Effect of the CG position');
save_figure(fig, fullfile(out, 'cg_study.png'));
end

function plot_sixdof(climbs, six, lin, a, out)
fig = new_figure([100 100 1150 420]);
col = lines(numel(climbs));
subplot(1, 3, 1); hold on; grid on; box on;
for i = 1:numel(climbs)
    plot(six{i}.t, six{i}.h, '-', 'Color', col(i, :), 'LineWidth', 1.5);
    plot(lin{i}.t, lin{i}.step.x(:, 5), '--', 'Color', col(i, :), 'LineWidth', 1);
end
xlabel('time [s]'); ylabel('altitude change [m]'); ylim([-10 210]);
title('Climb: 6-DOF (solid), linear (dashed)');
subplot(1, 3, 2); hold on; grid on; box on;
for i = 1:numel(climbs)
    plot(six{i}.t, six{i}.speed, 'Color', col(i, :), 'LineWidth', 1.5);
end
yline(a.u0, 'k:');
xlabel('time [s]'); ylabel('airspeed [m/s]'); title('Speed (thrust fixed)');
legend(compose('%d m', climbs), 'Location', 'southeast');
subplot(1, 3, 3); hold on; grid on; box on;
for i = 1:numel(climbs)
    plot(six{i}.t, (six{i}.alpha - six{i}.trim.alpha)*180/pi, 'Color', col(i, :), 'LineWidth', 1.5);
end
xlabel('time [s]'); ylabel('change in angle of attack [deg]'); title('Angle of attack');
sgtitle('Same autopilot on the nonlinear 6-DOF model');
save_figure(fig, fullfile(out, 'sixdof.png'));
end
