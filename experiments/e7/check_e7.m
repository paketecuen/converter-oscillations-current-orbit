function check_e7(outdir)
%CHECK_E7  Analytic check of the Frenet (hodograph) mixing law and Fig. 6 of the manuscript.
%  Prediction: for a pure amplitude or phase modulation of depth d at f_m, the one-turn reading of the HODOGRAPH
%  (speed and tangent angle) has ellipticity f_m/f_1 (the tangent of a breathing orbit swings), whereas the one-turn
%  reading of the POSITION vector has ellipticity 0. Clean synthetics (no distortion, 120 dB), depth 0.1.
if nargin < 1, outdir = pwd; end
here = fileparts(mfilename('fullpath')); addpath(fullfile(here, '..', 'e2')); opt = e2_opts(); fs = 1e4; f1 = 50;
set(groot, 'defaultAxesFontSize', 8, 'defaultTextFontSize', 8, 'defaultAxesFontName', 'Times', 'defaultTextFontName', 'Times', 'defaultLineLineWidth', 0.9);
col = [0 0.35 0.75; 0.85 0.33 0.1; 0.2 0.6 0.2; 0.5 0.2 0.6; 0.1 0.1 0.1];
fms = [5 10 15 21 25 30 35 40 45]; epsF = nan(2, numel(fms)); epsG = epsF; psiF = epsF; psiG = epsF;
kinds = {'AM', 'PM'};
for k = 1:2, for j = 1:numel(fms)
  [z, t] = synth(fs, 3, f1, 0, kinds{k}, 0.1, fms(j), false, 120, 1);
  c = geo_v5(z, [], t, opt); f = cmp_frenet(z, t, c.T, opt);
  epsG(k, j) = c.eps; epsF(k, j) = f.eps_int; psiG(k, j) = c.psi; psiF(k, j) = f.psi_int;
  fprintf('%s f_m=%2d Hz: position spinor eps=%.3f psi=%5.1f | hodograph spinor eps=%.3f psi=%5.1f | f_m/f_1=%.3f\n', kinds{k}, fms(j), c.eps, c.psi, f.eps_int, f.psi_int, fms(j)/f1);
end, end
% ---- Fig 6 ----
W1 = 3.5; H1 = 2.4;
fig = figure('Units', 'inches', 'Position', [1 1 2*W1 H1], 'Color', 'w', 'Visible', 'off');
subplot(1, 2, 1); hold on; grid on; axis equal;
[z, t] = synth(fs, 3, f1, 0, 'AM', 0.1, 21, false, 120, 1);
L = loopxy_pos(z, t, opt); plot(L(1:4:end, 1), L(1:4:end, 2), '.', 'MarkerSize', 2, 'Color', col(1, :));
L = loopxy_hod(z, t, opt); plot(L(1:4:end, 1), L(1:4:end, 2), '.', 'MarkerSize', 2, 'Color', col(2, :));
xlabel('growth per turn (log ratio)', 'Interpreter', 'latex'); ylabel('advance per turn (rad)', 'Interpreter', 'latex');
legend({'position vector', 'tangent (hodograph)'}, 'Location', 'southeast', 'FontSize', 7, 'Box', 'off');
title('(a) pure AM, depth 0.1, 21 Hz: the two loops', 'FontWeight', 'normal');
subplot(1, 2, 2); hold on; grid on;
plot(fms, fms/f1, 'k-', 'DisplayName', '$f_m/f_1$');
plot(fms, epsF(1, :), 'o', 'Color', col(2, :), 'MarkerFaceColor', col(2, :), 'MarkerSize', 4, 'DisplayName', 'hodograph, AM');
plot(fms, epsF(2, :), 's', 'Color', col(2, :), 'MarkerSize', 4, 'DisplayName', 'hodograph, PM');
plot(fms, epsG(1, :), 'o', 'Color', col(1, :), 'MarkerFaceColor', col(1, :), 'MarkerSize', 4, 'DisplayName', 'position vector, AM');
plot(fms, epsG(2, :), 's', 'Color', col(1, :), 'MarkerSize', 4, 'DisplayName', 'position vector, PM');
plot([0 50], [0.7 0.7], ':', 'Color', [0.4 0.4 0.4], 'DisplayName', 'abstention threshold');
xlabel('$f_m$ (Hz)', 'Interpreter', 'latex'); ylabel('ellipticity $\varepsilon$ of the loop', 'Interpreter', 'latex'); xlim([0 50]); ylim([0 1]);
legend('Location', 'northwest', 'FontSize', 7, 'Box', 'off', 'Interpreter', 'latex');
title('(b) ellipticity of pure modulations', 'FontWeight', 'normal');
exportgraphics(fig, fullfile(outdir, 'fig6_frenet.pdf'), 'ContentType', 'vector'); close(fig); fprintf('fig6 done\n');
end

function L = loopxy_pos(z, t, opt)
dt = median(diff(t)); N = 2*round(6/(opt.f_band*dt)); b = fir1(N, opt.f_band*2*dt); gd = N/2; zf = filter(b, 1, z); z = zf(N+1:end); t = t(gd+1:end-gd);
Tl = e2_localperiod(z, t, opt.blk, opt.f_range, opt.clock_tol); zp = interp1(t, z, t - Tl, 'spline', NaN);
ok = ~isnan(zp) & abs(z) > opt.amp_mask*rms(abs(z)) & abs(zp) > opt.amp_mask*rms(abs(z));
S = z(ok)./zp(ok); L = [detrend(log(abs(S))) detrend(angle(S))];
end

function L = loopxy_hod(z, t, opt)
dt = median(diff(t)); N = 2*round(6/(opt.f_band*dt)); b = fir1(N, opt.f_band*2*dt); gd = N/2; zf = filter(b, 1, z); z = zf(N+1:end); t = t(gd+1:end-gd);
Tl = e2_localperiod(z, t, opt.blk, opt.f_range, opt.clock_tol);
v = (circshift(z, -1) - circshift(z, 1))/(2*dt); v([1 end]) = NaN; al = unwrap(angle(v));
vp = interp1(t, v, t - Tl, 'spline', NaN); ap = interp1(t, al, t - Tl, 'spline', NaN);
ok = ~isnan(vp) & ~isnan(v) & abs(v) > opt.amp_mask*rms(abs(v(~isnan(v))));
L = [detrend(log(abs(v(ok))./abs(vp(ok)))) detrend(angle(exp(1i*(al(ok) - ap(ok)))))];
end

function [z, t] = synth(fs, dur, f1, ramp, kind, depth, fm, dist, snr_db, seed)
t = (0:1/fs:dur).'; th = 2*pi*(f1*t + 0.5*ramp*t.^2); A = ones(size(t)); ph = zeros(size(t));
switch kind, case 'AM', A = 1 + depth*cos(2*pi*fm*t); case 'PM', ph = depth*cos(2*pi*fm*t); end
z = A.*exp(1i*(th + ph)); if dist, z = z + 0.05*exp(-1i*5*th) + 0.03*exp(1i*7*th) + 0.02*exp(-1i*th); end
rng(seed); z = z + 10^(-snr_db/20)*(randn(size(t)) + 1i*randn(size(t)))/sqrt(2);
end
