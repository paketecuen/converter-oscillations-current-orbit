function export_fig_data(outdir)
%EXPORT_FIG_DATA  Writes the data files of every figure of the manuscript and of the supplement, so that the figures are
%  drawn with pgfplots (figs/src/*.tex). Same records, same frozen helpers and same conventions as the earlier MATLAB
%  figures. Files are whitespace-separated with a header line.
%    fig1_orbit.dat, fig1_points.dat, fig1_am.dat, fig1_pm.dat, fig1_real.dat, fig1_ellipse.dat   (main Fig. 1)
%    fig2_returns.dat                                                                              (main Fig. 2)
%    fig3_areas.dat                                                                                (main Fig. 3)
%    figS2_pos.dat, figS2_hod.dat, figS2_ratio.dat                                                 (supplement, tangent)
%    figS3_fm.dat, figS3_ramp.dat                                                                  (supplement, sweeps)
%    figS4_cont.dat, figS4_hyst.dat, figS4_P.dat                                                   (supplement, continuation)
if nargin < 1, outdir = fullfile(fileparts(mfilename('fullpath')), '..', 'figs', 'data'); end
if ~exist(outdir, 'dir'), mkdir(outdir); end
here = fileparts(mfilename('fullpath')); e2 = fullfile(here, '..', 'experiments', 'e2'); addpath(e2); addpath(fullfile(here, '..', 'experiments', 'e7', 'v2')); opt = e2_opts(); fs = 1e4; f1 = 50;
wd = fullfile(here, '..', 'records'); Cab = sqrt(2/3)*[1 -1/2 -1/2; 0 sqrt(3)/2 -sqrt(3)/2];
N = 2*round(6/(opt.f_band/fs)); b = fir1(N, opt.f_band*2/fs); gd = N/2;
wr = @(name, hdr, M) writedat(fullfile(outdir, name), hdr, M);
% ---------------- weak-grid record, 10-11.5 s ----------------
S = load(fullfile(wd, 'e3c_showcase30.mat')); t = S.t(:); IG = S.IG; V = S.VM; ab = (Cab*IG.').'; zt = ab(:, 1) + 1i*ab(:, 2); abv = (Cab*V.').'; wt = abv(:, 1) + 1i*abv(:, 2);
m = t >= 10 & t < 11.5; zt = zt(m); wt = wt(m); tt = t(m);
% ================= Fig. 1 =================
n0 = find(tt >= tt(1) + 0.5, 1); seg = n0:n0 + round(0.06*fs); k = n0 + round(0.045*fs); kp = k - round(0.02*fs);
wr('fig1_orbit.dat', 'x y', [real(zt(seg)) imag(zt(seg))]);
wr('fig1_points.dat', 'x y', [real(zt(k)) imag(zt(k)); real(zt(kp)) imag(zt(kp))]);
[zam, ts] = synth(fs, 1.5, f1, 0, 'AM', 0.28, 21, true, 50, 1); [zpm, ~] = synth(fs, 1.5, f1, 0, 'PM', 0.28, 21, true, 50, 1);
L = loopxy(zam, ts, opt, b, gd); wr('fig1_am.dat', 'x y', L(1:4:end, :)); ca = geo_v5(zam, [], ts, opt);
L = loopxy(zpm, ts, opt, b, gd); wr('fig1_pm.dat', 'x y', L(1:4:end, :)); cp = geo_v5(zpm, [], ts, opt);
L = loopxy(zt, tt, opt, b, gd); wr('fig1_real.dat', 'x y', L(1:3:end, :));
C = cov(L); [Vv, Dg] = eig(C); th = linspace(0, 2*pi, 181); E = 2*Vv*sqrt(Dg)*[cos(th); sin(th)]; wr('fig1_ellipse.dat', 'x y', E.');
c = geo_v5(zt, wt, tt, opt);
fprintf('fig1: AM psi %.1f eps %.2f | PM psi %.1f eps %.2f | record psi %.1f eps %.3f\n', ca.psi, ca.eps, cp.psi, cp.eps, c.psi, c.eps);
% ================= Fig. 2: returns with a fixed 20 ms delay (chord) =================
rr0 = e2_retspec(zt, tt, [40 55]);
th0 = unwrap(angle(wt)); pf = polyfit(tt - tt(1), th0, 1); thm = pf(1)*(tt - tt(1)) + pf(2);
zd = zt + rms(abs(zt))*(0.05*exp(-1i*5*thm) + 0.03*exp(1i*7*thm));
rr1 = e2_retspec(zd, tt, [40 55]);
zp = interp1(tt, zd, tt - 0.02, 'spline', NaN); okd = ~isnan(zp); D = zd(okd) - zp(okd); rr2 = e2_retspec(D, tt(okd), [40 55]);
wr('fig2_returns.dat', 'tau_ms r_raw r_dist r_chord theta_raw', [1e3*rr0.taus(:) rr0.r(:) rr1.r(:) rr2.r(:) rr0.th(:)]);
[m0, i0] = min(rr0.r); [m1, i1] = min(rr1.r); [m2, i2] = min(rr2.r);
fprintf('fig2: raw min %.4f at %.1f ms (theta %.1f deg) | distorted min %.4f at %.1f ms | chord min %.4f at %.1f ms; carrier prediction %.1f deg\n', m0, 1e3*rr0.taus(i0), rr0.th(i0), m1, 1e3*rr1.taus(i1), m2, 1e3*rr2.taus(i2), 360*mod(f1*rr0.taus(i0), 1));
% ================= Fig. 3: areas on the growing record (fixed 20 ms period) =================
G = load(fullfile(wd, 'e3c_e4x_wV_0250.mat')); tg = G.t(:); IG = G.IG; if size(IG, 2) ~= 3, IG = IG.'; end
ab = (Cab*IG.').'; zg = ab(:, 1) + 1i*ab(:, 2); zf = filter(b, 1, zg); zf = zf(N+1:end); tf = tg(gd+1:end-gd);
T = 0.02; zp = interp1(tf, zf, tf - T, 'spline', NaN); Dg = zf - zp; D1 = interp1(tf, Dg, tf + T, 'spline', NaN);
barea = imag(conj(Dg).*D1);
edges = 1.5:0.02:2.5; tc = edges(1:end-1) + 0.01; Rn = nan(size(tc)); Nn = Rn;
for k2 = 1:numel(tc), mm = tf >= edges(k2) & tf < edges(k2+1) & ~isnan(barea) & ~isnan(Dg); Rn(k2) = mean(barea(mm).^2)^(1/4); Nn(k2) = rms(abs(Dg(mm))); end
pa = polyfit(tc, log(Rn), 1); pn = polyfit(tc, log(Nn), 1); resR = log(Rn) - polyval(pa, tc); resN = log(Nn) - polyval(pn, tc);
wr('fig3_areas.dat', 't R_norm N_norm res_R res_N', [tc(:) Rn(:)/Rn(1) Nn(:)/Nn(1) resR(:) resN(:)]);
fprintf('fig3: sigma area %.4f (res %.6f) | sigma norm %.4f (res %.5f)\n', pa(1), rms(resR), pn(1), rms(resN));
% ================= Fig. S2: position vs tangent =================
[z, t2] = synth(fs, 3, f1, 0, 'AM', 0.1, 21, false, 120, 1);
L = loopxy(z, t2, opt, b, gd); wr('figS2_pos.dat', 'x y', L(1:6:end, :));
L = loophod(z, t2, opt, b, gd); wr('figS2_hod.dat', 'x y', L(1:6:end, :));
fms = [5 10 15 21 25 30 35 40 45]; epsF = nan(2, numel(fms)); epsG = epsF; kinds = {'AM', 'PM'};
for k2 = 1:2, for j = 1:numel(fms)
  [z, t2] = synth(fs, 3, f1, 0, kinds{k2}, 0.1, fms(j), false, 120, 1);
  c = geo_v5(z, [], t2, opt); f = cmp_frenet(z, t2, c.T, opt); epsG(k2, j) = c.eps; epsF(k2, j) = f.eps_int;
end, end
wr('figS2_ratio.dat', 'fm law hod_AM hod_PM pos_AM pos_PM', [fms(:) fms(:)/f1 epsF(1, :).' epsF(2, :).' epsG(1, :).' epsG(2, :).']);
fprintf('figS2: hodograph eps AM %s\n', mat2str(epsF(1, :), 3));
% ================= Fig. S3: development sweeps =================
Sf = readtable(fullfile(e2, 'E2_sweep_fm.csv')); Sr = readtable(fullfile(e2, 'E2_sweep_ramp.csv'));
meths = {'geo_v5', 'm_pencil', 'tf_ls', 'gdsc', 'pmu_P'}; M = Sf.fm(:); hdr = 'fm';
for j = 1:numel(meths), M = [M Sf.(['det_AM_' meths{j}])(:) Sf.(['det_PM_' meths{j}])(:)]; hdr = [hdr sprintf(' am_%s pm_%s', meths{j}, meths{j})]; end %#ok<AGROW>
wr('figS3_fm.dat', hdr, M);
M = Sr.ramp_Hz_s(:); hdr = 'ramp';
for j = 1:numel(meths), M = [M cumsum(Sr.(['fa_' meths{j}])(:))]; hdr = [hdr ' cum_' meths{j}]; end %#ok<AGROW>
wr('figS3_ramp.dat', hdr, M);
% ================= Fig. S4: continuation and intervention =================
wn = [220 240 260 280 300 320 340 360]; A = zeros(size(wn));
for k2 = 1:numel(wn)
  if wn(k2) == 240, fn = fullfile(wd, 'e3c_showcase30.mat'); else, fn = fullfile(wd, sprintf('e3c_cont_wn%03d.mat', wn(k2))); end
  Q = load(fn, 't', 'PP'); mq = Q.t > 4 & Q.t < min(Q.t(end), 10) - 0.2; A(k2) = std(Q.PP(mq));
end
wnh = [320 330 340 350 360]; Ah = zeros(size(wnh));
for k2 = 1:numel(wnh)
  if wnh(k2) == 320, fn = fullfile(wd, 'e3c_hyst_src320.mat'); else, fn = fullfile(wd, sprintf('e3c_hyst_at%d.mat', wnh(k2))); end
  Q = load(fn, 't', 'PP'); mq = Q.t > Q.t(end) - 4 & Q.t < Q.t(end) - 0.2; Ah(k2) = std(Q.PP(mq));
end
wr('figS4_cont.dat', 'wn A', [wn(:) A(:)]); wr('figS4_hyst.dat', 'wn A', [wnh(:) Ah(:)]);
Q1 = load(fullfile(wd, 'e3c_showcase30.mat'), 't', 'PP'); Q2 = load(fullfile(wd, 'e3c_oracle_wn240.mat'), 't', 'PP');
m1 = Q1.t <= 4; m2 = Q2.t <= 4; P1 = Q1.PP(m1); t1 = Q1.t(m1); P2 = interp1(Q2.t(m2), Q2.PP(m2), t1, 'linear', NaN);
wr('figS4_P.dat', 't P_pll P_ideal', [t1(1:10:end) P1(1:10:end) P2(1:10:end)]);
fprintf('figS4: continuation A %s; hysteresis %s\n', mat2str(A, 4), mat2str(Ah, 4));
fprintf('done: %s\n', outdir);
end

function writedat(fn, hdr, M)
fid = fopen(fn, 'w'); fprintf(fid, '%s\n', hdr); fmt = [repmat('%.6g ', 1, size(M, 2) - 1) '%.6g\n'];
M(isnan(M)) = NaN; fprintf(fid, fmt, M.'); fclose(fid);
end

function L = loopxy(z, t, opt, b, gd)
N = numel(b) - 1; zf = filter(b, 1, z); z = zf(N+1:end); t = t(gd+1:end-gd);
Tl = e2_localperiod(z, t, opt.blk, opt.f_range, opt.clock_tol); zp = interp1(t, z, t - Tl, 'spline', NaN);
ok = ~isnan(zp) & abs(z) > opt.amp_mask*rms(abs(z)) & abs(zp) > opt.amp_mask*rms(abs(z));
S = z(ok)./zp(ok); L = [detrend(log(abs(S))) detrend(angle(S))];
end

function L = loophod(z, t, opt, b, gd)
N = numel(b) - 1; dt = median(diff(t)); zf = filter(b, 1, z); z = zf(N+1:end); t = t(gd+1:end-gd);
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
