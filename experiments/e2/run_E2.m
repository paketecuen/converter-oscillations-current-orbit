function run_E2(outdir)
%RUN_E2  E1/E2 on the development set: frozen geometric pipeline geo_v5 against six comparators in independent code.
%  Synthetic suite = the v4 generator (distortion 5th 5 % neg + 7th 3 % + 2 % negative sequence, noise 40-60 dB, off-nominal
%  frequency and ramps, two-tone torus-like, large AM index, declared blind spot at 1000 Hz) + the real third-party EMT records
%  (GFM_CC stable / N5k / N8k, GFL weak-grid sustained oscillation, GFM_L loss of synchronism). Writes E2_results.csv.
if nargin < 1, outdir = pwd; end
here = fileparts(mfilename('fullpath')); addpath(here);
wd = fullfile(getenv('HOME'), 'Documents', 'MATLAB', 'vsc_lib_work');
fs = 1e4; Cab = sqrt(2/3)*[1 -1/2 -1/2; 0 sqrt(3)/2 -sqrt(3)/2];
opt = e2_opts();
methods = {'geo_v5', 'pmu_P', 'tf_ls', 'm_pencil', 'gdsc', 'eta_raw', 'eta_int', 'pq', 'lissajous'};
rows = {};
t0 = tic;
fprintf('\n==== E2: geo_v5 vs comparators (development set) — %s ====\n', datestr(now));
% ---------------- synthetic suite ----------------
cases = {};
for kind = {'none', 'AM', 'PM'}, for fm = [10 21 35], for depth = [0.05 0.1 0.28]
  if strcmp(kind{1}, 'none') && ~(fm == 10 && depth == 0.05), continue; end
  cases(end+1, :) = {sprintf('T1 %s fm=%g d=%.2f', kind{1}, fm, depth), truthof(kind{1}), {fs, 3, 50, 0, kind{1}, depth, fm, true, 50, 1}};
end, end, end
for kind = {'none', 'AM', 'PM'}, for ramp = [0 0.5 1.0]
  cases(end+1, :) = {sprintf('T2 %s 49.5Hz ramp=%.1f', kind{1}, ramp), truthof(kind{1}), {fs, 3, 49.5, ramp, kind{1}, 0.28, 21, true, 50, 2}};
end, end
for snr = [60 50 40], for kind = {'AM', 'PM'}
  cases(end+1, :) = {sprintf('T6 %s d=0.1 SNR=%d', kind{1}, snr), truthof(kind{1}), {fs, 3, 50, 0, kind{1}, 0.1, 21, true, snr, 4}};
end, end
for ic = 1:size(cases, 1)
  [z, t] = synth(cases{ic, 3}{:});
  rows = [rows; runall(cases{ic, 1}, cases{ic, 2}, z, [], t, opt)];
  fprintf('  [%5.0f s] %s\n', toc(t0), cases{ic, 1});
end
for s = [0.05 0.3 1.0]
  t = (0:1/fs:3).'; cp = s*1.44*exp(1i*65.5*pi/180); cm = s*0.75*exp(1i*(131 - 65.5)*pi/180);
  z = exp(1i*2*pi*50*t).*(1 + cp*exp(1i*2*pi*21*t) + cm*exp(-1i*2*pi*21*t)); rng(7); z = z + 1e-3*(randn(size(t)) + 1i*randn(size(t)))/sqrt(2);
  rows = [rows; runall(sprintf('T3 two-tone s=%.2f', s), 'MOD-T|MOD-MIXED', z, [], t, opt)];
end
[z, t] = synth(fs, 3, 50, 0, 'AM', 1.3, 21, false, 50, 3); rows = [rows; runall('T3 AM index 1.3', 'MOD-N|MOD-INDET', z, [], t, opt)];
t = (0:1/fs:3).'; rng(5); nz = 1e-3*(randn(size(t)) + 1i*randn(size(t)))/sqrt(2);
rows = [rows; runall('T7 1000Hz locked 3%', 'PERIODIC(declared blind spot)', exp(1i*2*pi*50*t) + 0.03*exp(1i*2*pi*1000*t) + nz, [], t, opt)];
rows = [rows; runall('T7 1000Hz growing 2/s', 'RESONANCE', exp(1i*2*pi*50*t) + 0.03*exp(2*(t - 1.5)).*exp(1i*2*pi*1000*t) + nz, [], t, opt)];
rows = [rows; runall('T7 1007Hz stationary 3%', 'RESONANCE', exp(1i*2*pi*50*t) + 0.03*exp(1i*2*pi*1007*t) + nz, [], t, opt)];
fprintf('  [%5.0f s] synthetic suite done\n', toc(t0));
% ---------------- real third-party EMT records ----------------
E = load(fullfile(wd, 'e1b_cases.mat')); R = E.R; C3 = load(fullfile(wd, 'capture03.mat')); Tr = [];
for k = 1:numel(C3.runs), if strcmp(C3.runs(k).R.tag, 'A_SCR0.60'), Tr = C3.runs(k).R; end, end
G2 = load(fullfile(wd, 'gfl_sustained_v2.mat'));
st = R(strcmp({R.name}, 'stable')); N5 = R(strcmp({R.name}, 'N5k')); N8 = R(strcmp({R.name}, 'N8k'));
recs = {'stable(GFM_CC)', 'STABLE', st.tI, st.IG, st.tV, st.VG; ...
        'N5k(GFM_CC)', 'RESONANCE', N5.tI, N5.IG, N5.tV, N5.VG; ...
        'N8k(GFM_CC)', 'RESONANCE', N8.tI, N8.IG, N8.tV, N8.VG; ...
        'torus_v2(GFL 10s)', 'MOD-T|MOD-MIXED', G2.t_IG(:), G2.IG, G2.t_VM(:), G2.VM; ...
        'collapse(GFM_L)', 'LOSS-OF-SYNC', Tr.t(:), Tr.Ig, Tr.t(:), Tr.Vg};
for r = 1:size(recs, 1)
  t = recs{r, 3}(:); IG = recs{r, 4}; if size(IG, 2) ~= 3 && size(IG, 1) == 3, IG = IG.'; end
  tu = (t(1):1/fs:t(end)).'; IGu = interp1(t, IG, tu, 'linear'); ab = (Cab*IGu.').'; z = ab(:, 1) + 1i*ab(:, 2);
  tv = recs{r, 5}(:); VG = recs{r, 6}; if size(VG, 2) ~= 3 && size(VG, 1) == 3, VG = VG.'; end
  VGu = interp1(tv, VG, tu, 'linear'); abv = (Cab*VGu.').'; w = abv(:, 1) + 1i*abv(:, 2);
  W = 1.5; starts = tu(1) + 1:1.0:tu(end) - W;
  if numel(starts) > 4, starts = starts(round(linspace(1, numel(starts), 4))); end
  for ws = starts
    m = tu >= ws & tu < ws + W;
    rows = [rows; runall(sprintf('%s t=%.1f', recs{r, 1}, ws), recs{r, 2}, z(m), w(m), tu(m), opt)];
  end
  fprintf('  [%5.0f s] %s\n', toc(t0), recs{r, 1});
end
% ---------------- table, CSV, scores ----------------
T = cell2table(rows, 'VariableNames', {'case', 'truth', 'method', 'class', 'P', 'psi', 'eps', 'defect', 'floor', 'fD', 'note'});
writetable(T, fullfile(outdir, 'E2_results.csv'));
fprintf('\n%-30s %-30s | %-9s %-13s %6s %5s %4s %7s %7s %6s | %s\n', 'case', 'truth', 'method', 'class', 'P', 'psi', 'eps', 'defect', 'floor', 'fD', 'note');
for i = 1:height(T)
  fprintf('%-30s %-30s | %-9s %-13s %+6.2f %5.1f %4.2f %7.4f %7.4f %6.1f | %s\n', T.case{i}, T.truth{i}, T.method{i}, T.class{i}, T.P(i), T.psi(i), T.eps(i), T.defect(i), T.floor(i), T.fD(i), T.note{i});
end
fprintf('\n==== scores: cases with a scorable truth (alternatives separated by |); current-only methods cannot see loss of synchronism ====\n');
fprintf('%-10s %22s %26s\n', 'method', 'all scorable (abstained)', 'excluding LOSS-OF-SYNC (abst.)');
for mth = methods
  sel = strcmp(T.method, mth{1}) & ~startsWith(T.truth, 'PERIODIC');
  [h1, n1, a1] = score(T, sel); [h2, n2, a2] = score(T, sel & ~strcmp(T.truth, 'LOSS-OF-SYNC'));
  fprintf('%-10s %9d/%-3d (%2d) %17d/%-3d (%2d)\n', mth{1}, h1, n1, a1, h2, n2, a2);
end
fprintf('\n==== per-class confusion (method x truth -> classes) ====\n');
truths = unique(T.truth);
for mth = methods
  fprintf('%s\n', mth{1});
  for tr = truths.'
    sel = strcmp(T.method, mth{1}) & strcmp(T.truth, tr{1}); cl = T.class(sel); [u, ~, j] = unique(cl); cnt = accumarray(j, 1);
    parts = arrayfun(@(k) sprintf('%s x%d', u{k}, cnt(k)), 1:numel(u), 'UniformOutput', false);
    fprintf('   %-30s -> %s\n', tr{1}, strjoin(parts, ', '));
  end
end
fprintf('\n==== end E2 (%.0f s) ====\n', toc(t0));
end

function [hit, n, abst] = score(T, sel)
% hit = class among the truth alternatives; abstention = INVALID-CLOCK / MOD-INDET / INVALID not listed as an alternative (declared abstentions are neither hits nor misses)
hit = 0; n = 0; abst = 0;
for i = find(sel).'
  if strcmp(T.class{i}, 'n/a'), continue; end
  alts = strsplit(T.truth{i}, '|'); ok = any(strcmp(T.class{i}, alts));
  if ~ok && any(strcmp(T.class{i}, {'INVALID-CLOCK', 'MOD-INDET', 'INVALID'})), abst = abst + 1; continue; end
  n = n + 1; hit = hit + ok;
end
end

function tr = truthof(kind)
switch kind, case 'none', tr = 'STABLE'; case 'AM', tr = 'MOD-N'; case 'PM', tr = 'MOD-T'; end
end

function rows = runall(name, truth, z, w, t, opt)
rows = {};
c = geo_v5(z, w, t, opt);
note = sprintf('clock=%s T=%.3fms ret(%.1fms,%+.0f,r=%.3f) chordP=%+.2f', c.clock_reason, 1e3*c.T, c.tau, c.th, c.r, c.P_chord);
if ~isempty(w), note = [note sprintf(' | vi:%s P=%+.2f slips=%d', c.classvi, c.Pvi, c.slips)]; end
if startsWith(c.class, 'MOD'), note = [note sprintf(' | 2stage(%.1fms,%+.0f,r=%.3f)', c.tau2, c.th2, c.r2)]; end
rows(end+1, :) = {name, truth, 'geo_v5', c.class, c.P, c.psi, c.eps, c.defect, c.floor, c.fD, note};
p = cmp_pmu(z, t, 50, opt);
rows(end+1, :) = {name, truth, 'pmu_P', p.class, p.P, p.psi, p.eps, p.defect, p.floor, p.fD, sprintf('f_est=%.3f', p.f_est)};
q = cmp_tfls(z, t, 50, opt);
rows(end+1, :) = {name, truth, 'tf_ls', q.class, q.P, q.psi, q.eps, q.defect, q.floor, q.fD, sprintf('f=%.3f res=%.4f', q.f, q.res_rel)};
m = cmp_mpencil(z, t, 50, opt);
rows(end+1, :) = {name, truth, 'm_pencil', m.class, m.P, m.psi, m.eps, m.defect, m.floor, m.fD, m.note};
g = cmp_gdsc(z, t, c.T, opt);
rows(end+1, :) = {name, truth, 'gdsc', g.class, g.P, g.psi, g.eps, g.defect, g.floor, g.fD, ''};
e = cmp_eta(z, t, c.T, opt);
rows(end+1, :) = {name, truth, 'eta_raw', e.class_raw, e.P_raw, e.psi_raw, e.eps_raw, e.defect_raw, e.floor_raw, NaN, ''};
rows(end+1, :) = {name, truth, 'eta_int', e.class_int, e.P_int, e.psi_int, e.eps_int, e.defect_int, e.floor_int, NaN, sprintf('Thm1 max|int eta - log S_T| = %.2e', e.thm1_err)};
if ~isempty(w)
  pq = cmp_pq(z, w, t, opt);
  rows(end+1, :) = {name, truth, 'pq', pq.class, NaN, NaN, NaN, pq.defect, pq.floor, pq.fD, sprintf('q/p=%.2f', pq.q_over_p)};
  li = cmp_lissajous(z, w, t, c.T, opt);
  rows(end+1, :) = {name, truth, 'lissajous', li.class, li.P, li.psi, li.eps, li.defect, li.floor, li.fD, '(adaptation)'};
else
  rows(end+1, :) = {name, truth, 'pq', 'n/a', NaN, NaN, NaN, NaN, NaN, NaN, '(no voltage)'};
  rows(end+1, :) = {name, truth, 'lissajous', 'n/a', NaN, NaN, NaN, NaN, NaN, NaN, '(no voltage)'};
end
end

function [z, t] = synth(fs, dur, f1, ramp, kind, depth, fm, dist, snr_db, seed)
t = (0:1/fs:dur).'; th = 2*pi*(f1*t + 0.5*ramp*t.^2); A = ones(size(t)); ph = zeros(size(t));
switch kind, case 'AM', A = 1 + depth*cos(2*pi*fm*t); case 'PM', ph = depth*cos(2*pi*fm*t); end
z = A.*exp(1i*(th + ph)); if dist, z = z + 0.05*exp(-1i*5*th) + 0.03*exp(1i*7*th) + 0.02*exp(-1i*th); end
rng(seed); z = z + 10^(-snr_db/20)*(randn(size(t)) + 1i*randn(size(t)))/sqrt(2);
end
