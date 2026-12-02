function fig_e8(outdir)
%FIG_E8  Figure of battery E8: (a-c) the orbit of the three-phase vector of per-phase instantaneous powers
%  p = (u_R i_R, u_S i_S, u_T i_T) in R^3 for a sustained weak-grid oscillation, an LCL resonance and a pole slipping
%  record (the axis n = s1 + s2 + s3 carries the total power p(t) = u.i; the plane part turns at 2 f1); (d) the type read
%  on the current orbit, on the p-vector, on the current in the voltage frame and on its two |u|-scaled variants against
%  the grid reactance for pure AM and PM currents at 21 Hz; (e) the invariant orbit under a grid-imposed amplitude
%  modulation for three idealized converter behaviours; (f) the (ln length ratio, angle advance) clouds of the current
%  spinor and of the plane part of the p-vector on the weak-grid record.
if nargin < 1, outdir = pwd; end
here = fileparts(mfilename('fullpath')); addpath(here); opt = e2_opts(); fs = 1e4;
wd = fullfile(getenv('HOME'), 'Documents', 'MATLAB', 'vsc_lib_work'); Cab = sqrt(2/3)*[1 -1/2 -1/2; 0 sqrt(3)/2 -sqrt(3)/2];
N = 2*round(6/(opt.f_band/fs)); b = fir1(N, opt.f_band*2/fs); gd = N/2;
band = @(x) subsref(filter(b, 1, x), struct('type', '()', 'subs', {{N+1:numel(x)}}));
pv = @(zz, ww) (Cab.'*[real(zz) imag(zz)].').' .* (Cab.'*[real(ww) imag(ww)].').';   % per-phase powers from plane coordinates
cols = [0 0 0; 0.55 0.1 0.6; 0 0.35 0.75; 0.1 0.6 0.3; 0.85 0.2 0.1];           % current, p-vector, voltage frame, product, quotient
fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [0 0 24 14], 'Color', 'w');
tl = tiledlayout(fig, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
  function panel3d(ax, P3, ttl, txt)
    plot3(ax, P3(:, 1), P3(:, 2), P3(:, 3), '-', 'Color', cols(2, :), 'LineWidth', 0.4); hold(ax, 'on');
    L = 1.1*max(abs(P3(:))); plot3(ax, [-L L]/sqrt(3)*0 + [0 L]/sqrt(3), [0 L]/sqrt(3), [0 L]/sqrt(3), '-', 'Color', [0.5 0.5 0.5], 'LineWidth', 0.8);
    plot3(ax, 0, 0, 0, 'k+', 'MarkerSize', 9, 'LineWidth', 1.2); mp = mean(P3); plot3(ax, mp(1), mp(2), mp(3), 'o', 'MarkerFaceColor', cols(5, :), 'MarkerEdgeColor', 'none', 'MarkerSize', 6);
    axis(ax, 'equal'); grid(ax, 'on'); view(ax, 125, 22); xlabel(ax, 'p_R (pu)'); ylabel(ax, 'p_S (pu)'); zlabel(ax, 'p_T (pu)'); title(ax, ttl, 'FontWeight', 'normal');
    text(ax, 0.02, 0.97, txt, 'Units', 'normalized', 'FontSize', 8, 'VerticalAlignment', 'top');
  end
% ---- (a) weak-grid sustained oscillation (GFL, 10 s record, 50 kS/s resampled to 10 kS/s) ----
G2 = load(fullfile(wd, 'gfl_sustained_v2.mat')); tI = G2.t_IG(:); tu = (tI(1):1/fs:tI(end)).';
IG = interp1(tI, G2.IG, tu); VM = interp1(G2.t_VM(:), G2.VM, tu); ab = (Cab*IG.').'; z = ab(:, 1) + 1i*ab(:, 2); abv = (Cab*VM.').'; w = abv(:, 1) + 1i*abv(:, 2);
m = tu >= 5 & tu < 5.5; P3 = pv(band(z(m)), band(w(m)));
c = geo_pvec(z(tu >= 5 & tu < 6.5), w(tu >= 5 & tu < 6.5), tu(tu >= 5 & tu < 6.5), opt);
panel3d(nexttile(tl), P3, '(a) sustained oscillation, weak grid (MOD), 0.5 s', sprintf('\\psi_p = %.0f°, \\epsilon = %.2f, share along n = %.2f, \\rho_p = %.2f', c.psi, c.eps, c.share_n, c.rho_p));
zc = z(tu >= 5 & tu < 6.5); wc = w(tu >= 5 & tu < 6.5); tc = tu(tu >= 5 & tu < 6.5);   % kept for panel (f)
% ---- (b) LCL resonance (GFM_CC averaged, N5k) ----
E = load(fullfile(wd, 'e1b_cases.mat')); R = E.R(strcmp({E.R.name}, 'N5k')); tI = R.tI(:); tu = (tI(1):1/fs:tI(end)).';
IG = interp1(tI, R.IG, tu); VG = interp1(R.tV(:), R.VG, tu); ab = (Cab*IG.').'; z = ab(:, 1) + 1i*ab(:, 2); abv = (Cab*VG.').'; w = abv(:, 1) + 1i*abv(:, 2);
ws = tu(1) + 1 + 0.5*(tu(end) - tu(1) - 2.5); m = tu >= ws & tu < ws + 1.5; P3 = pv(band(z(m)), band(w(m))); P3 = P3(1:round(0.2*fs), :);
c = geo_pvec(z(m), w(m), tu(m), opt);
panel3d(nexttile(tl), P3, '(b) LCL resonance (RESONANCE), 0.2 s', sprintf('f_D = %.0f Hz, \\delta = %.2f, \\rho_p = %.2f', c.fD, c.defect, c.rho_p));
% ---- (c) pole slipping (GFM_L, held-out event record, step at 2.5 s) ----
S = load(fullfile(wd, 'e6c_gfml_E_A_SCR0.55.mat')); tu = S.t(:); IG = S.IG; VM = S.VM; if size(IG, 2) ~= 3, IG = IG.'; end; if size(VM, 2) ~= 3, VM = VM.'; end
ab = (Cab*IG.').'; z = ab(:, 1) + 1i*ab(:, 2); abv = (Cab*VM.').'; w = abv(:, 1) + 1i*abv(:, 2);
m = tu >= 3.0 & tu < 5.0; P3 = pv(band(z(m)), band(w(m))); P3 = P3(1:round(0.6*fs), :);
c = geo_pvec(z(m), w(m), tu(m), opt);
panel3d(nexttile(tl), P3, '(c) pole slipping (LOSS-OF-SYNC), 0.6 s', sprintf('mean total power swings %.2f pu through zero, \\rho_p = %.2f', c.Pbar_swing, c.rho_p));
% ---- (d) type vs grid strength ----
scrs = [20 10 6 4 3 2 1.5 1.2]; psi = nan(numel(scrs), 5, 2);
for k = 1:numel(scrs), for j = 1:2
  kind = 'AM'; if j == 2, kind = 'PM'; end
  Gw = struct('type', 'weak', 'scr', scrs(k), 'pf', 0, 'conv', '', 'vdist', true);
  [z, w, t] = e8_synth(fs, 3, 50, 0, kind, 0.1, 21, true, 50, 31, Gw);
  ci = geo_v5(z, w, t, opt); cp = geo_pvec(z, w, t, opt); cv = geo_power(z, w, t, opt, 'V'); cm = geo_power(z, w, t, opt, 'M'); cy = geo_power(z, w, t, opt, 'Y');
  psi(k, :, j) = [ci.psi cp.psi cv.psi cm.psi cy.psi];
end, end
ax = nexttile(tl); X = 1./scrs; lw = [1.1 1.6 1.3 0.7 0.7]; mk = {'o', 's', 'o', 'none', 'none'};
for j = 1:2
  ls = '-'; if j == 2, ls = '--'; end
  for q = 1:5, plot(ax, X, psi(:, q, j), ls, 'Color', cols(q, :), 'LineWidth', lw(q), 'Marker', mk{q}, 'MarkerSize', 3, 'MarkerFaceColor', cols(q, :)); hold(ax, 'on'); end
end
yline(ax, 30, ':', 'Color', [0.6 0.6 0.6]); yline(ax, 60, ':', 'Color', [0.6 0.6 0.6]);
xlabel(ax, 'grid reactance X_g = 1/SCR (pu)'); ylabel(ax, '\psi (deg)'); ylim(ax, [0 90]); grid(ax, 'on');
title(ax, '(d) type vs grid strength (AM solid, PM dashed)', 'FontWeight', 'normal');
legend(ax, {'current', 'p-vector', 'voltage frame', 'product u i', 'quotient u^{-1} i'}, 'Location', 'east', 'FontSize', 7, 'Box', 'off');
% ---- (e) invariant orbit under a grid-imposed modulation ----
convs = {'current', 'admittance', 'power'}; def = nan(3, 5);
for k = 1:3
  Gi = struct('type', 'imposed', 'scr', Inf, 'pf', 30, 'conv', convs{k}, 'vdist', true);
  [z, w, t] = e8_synth(fs, 3, 50, 0, 'AM', 0.1, 21, true, 50, 41, Gi);
  ci = geo_v5(z, w, t, opt); cp = geo_pvec(z, w, t, opt); cv = geo_power(z, w, t, opt, 'V'); cm = geo_power(z, w, t, opt, 'M'); cy = geo_power(z, w, t, opt, 'Y');
  def(k, :) = [ci.defect cp.defect cv.defect cm.defect cy.defect];
end
ax = nexttile(tl); bh = bar(ax, def, 'grouped'); for q = 1:5, bh(q).FaceColor = cols(q, :); bh(q).EdgeColor = 'none'; end
set(ax, 'YScale', 'log', 'XTickLabel', {'holds i', 'holds u^{-1} i', 'holds u i'}); ylabel(ax, 'one-period chord defect \delta'); grid(ax, 'on');
yline(ax, opt.abs_floor, '--', 'Color', [0.4 0.4 0.4]); title(ax, '(e) grid-imposed AM: the invariant orbit', 'FontWeight', 'normal');
legend(ax, {'current', 'p-vector', 'voltage frame', 'product', 'quotient'}, 'Location', 'northoutside', 'Orientation', 'horizontal', 'FontSize', 7, 'Box', 'off');
% ---- (f) spinor clouds on the weak-grid record: current vs plane part of the p-vector ----
ci = geo_v5(zc, wc, tc, opt); cp = geo_pvec(zc, wc, tc, opt);
zz = band(zc); ww = band(wc); tt = tc(gd+1:end-gd); P3 = pv(zz, ww); zK = (Cab*P3.').'; zK = zK(:, 1) + 1i*zK(:, 2);
[T2, ~, ~] = e2_localperiod(zK, tt, opt.blk, 2*opt.f_range, opt.clock_tol); Tl = 2*T2;
zp = interp1(tt, zz, tt - Tl, 'spline', NaN); Si = zz./zp; zKp = interp1(tt, zK, tt - Tl, 'spline', NaN); Sp = zK./zKp;
ok = ~isnan(Si) & ~isnan(Sp) & abs(zp) > opt.amp_mask*rms(abs(zz)) & abs(zKp) > opt.amp_mask*rms(abs(zK));
ax = nexttile(tl); plot(ax, detrend(log(abs(Si(ok)))), detrend(angle(Si(ok))), '.', 'Color', cols(1, :), 'MarkerSize', 2); hold(ax, 'on');
plot(ax, detrend(log(abs(Sp(ok)))), detrend(angle(Sp(ok))), '.', 'Color', cols(2, :), 'MarkerSize', 2);
axis(ax, 'equal'); grid(ax, 'on'); xlabel(ax, 'ln length ratio'); ylabel(ax, 'angle advance (rad)');
title(ax, sprintf('(f) weak-grid record: \\psi_i = %.0f°, \\psi_p = %.0f°', ci.psi, cp.psi), 'FontWeight', 'normal');
legend(ax, {'current spinor', 'p-vector spinor (plane part)'}, 'Location', 'southoutside', 'Orientation', 'horizontal', 'FontSize', 7, 'Box', 'off');
exportgraphics(fig, fullfile(outdir, 'fig_e8.pdf'), 'ContentType', 'vector'); exportgraphics(fig, fullfile(outdir, 'fig_e8.png'), 'Resolution', 160);
fprintf('fig_e8 written to %s\n', outdir);
fprintf('(d) psi table: X_g | AM: psi_i psi_p psi_V psi_M psi_Y | PM: psi_i psi_p psi_V psi_M psi_Y\n'); for k = 1:numel(scrs), fprintf('%5.3f | %5.1f %5.1f %5.1f %5.1f %5.1f | %5.1f %5.1f %5.1f %5.1f %5.1f\n', 1/scrs(k), psi(k, :, 1), psi(k, :, 2)); end
fprintf('(e) defects: behaviour | current | p-vector | voltage frame | product | quotient\n'); for k = 1:3, fprintf('%-20s %.4f %.4f %.4f %.4f %.4f\n', convs{k}, def(k, :)); end
end
