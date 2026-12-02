function run_E7(outdir)
%RUN_E7  Differential-geometric readings (Frenet / hodograph, raw and one-turn) against the frozen turn spinor on the
%  development set of E2 (same generator, same records, same windows). Writes E7_results.csv and prints scores and the
%  immunity numbers (1 - |P|) for the distorted AM/PM cases, which quantify how much louder the hodograph hears harmonics.
if nargin < 1, outdir = pwd; end
here = fileparts(mfilename('fullpath')); addpath(here);
wd = fullfile(getenv('HOME'), 'Documents', 'MATLAB', 'vsc_lib_work');
fs = 1e4; Cab = sqrt(2/3)*[1 -1/2 -1/2; 0 sqrt(3)/2 -sqrt(3)/2];
opt = e2_opts();
methods = {'geo_v5', 'frenet_raw', 'frenet_int'};
rows = {}; t0 = tic;
fprintf('\n==== E7: Frenet/hodograph readings vs turn spinor (development set) — %s ====\n', datestr(now));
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
% distortion-free controls at 80 dB to isolate the harmonic leakage (same AM/PM, no harmonics)
for kind = {'AM', 'PM'}
  cases(end+1, :) = {sprintf('T8 %s d=0.1 clean 80dB', kind{1}), truthof(kind{1}), {fs, 3, 50, 0, kind{1}, 0.1, 21, false, 80, 9}};
  cases(end+1, :) = {sprintf('T8 %s d=0.1 dist 80dB', kind{1}), truthof(kind{1}), {fs, 3, 50, 0, kind{1}, 0.1, 21, true, 80, 9}};
end
for ic = 1:size(cases, 1)
  [z, t] = synth(cases{ic, 3}{:});
  rows = [rows; runall(cases{ic, 1}, cases{ic, 2}, z, t, opt)];
  fprintf('  [%5.0f s] %s\n', toc(t0), cases{ic, 1});
end
for s = [0.05 0.3 1.0]
  t = (0:1/fs:3).'; cp = s*1.44*exp(1i*65.5*pi/180); cm = s*0.75*exp(1i*(131 - 65.5)*pi/180);
  z = exp(1i*2*pi*50*t).*(1 + cp*exp(1i*2*pi*21*t) + cm*exp(-1i*2*pi*21*t)); rng(7); z = z + 1e-3*(randn(size(t)) + 1i*randn(size(t)))/sqrt(2);
  rows = [rows; runall(sprintf('T3 two-tone s=%.2f', s), 'MOD-T|MOD-MIXED', z, t, opt)];
end
[z, t] = synth(fs, 3, 50, 0, 'AM', 1.3, 21, false, 50, 3); rows = [rows; runall('T3 AM index 1.3', 'MOD-N|MOD-INDET', z, t, opt)];
t = (0:1/fs:3).'; rng(5); nz = 1e-3*(randn(size(t)) + 1i*randn(size(t)))/sqrt(2);
rows = [rows; runall('T7 1000Hz locked 3%', 'PERIODIC(declared blind spot)', exp(1i*2*pi*50*t) + 0.03*exp(1i*2*pi*1000*t) + nz, t, opt)];
rows = [rows; runall('T7 1000Hz growing 2/s', 'RESONANCE', exp(1i*2*pi*50*t) + 0.03*exp(2*(t - 1.5)).*exp(1i*2*pi*1000*t) + nz, t, opt)];
rows = [rows; runall('T7 1007Hz stationary 3%', 'RESONANCE', exp(1i*2*pi*50*t) + 0.03*exp(1i*2*pi*1007*t) + nz, t, opt)];
% real records
E = load(fullfile(wd, 'e1b_cases.mat')); R = E.R; C3 = load(fullfile(wd, 'capture03.mat')); Tr = [];
for k = 1:numel(C3.runs), if strcmp(C3.runs(k).R.tag, 'A_SCR0.60'), Tr = C3.runs(k).R; end, end
G2 = load(fullfile(wd, 'gfl_sustained_v2.mat'));
st = R(strcmp({R.name}, 'stable')); N5 = R(strcmp({R.name}, 'N5k')); N8 = R(strcmp({R.name}, 'N8k'));
recs = {'stable(GFM_CC)', 'STABLE', st.tI, st.IG; 'N5k(GFM_CC)', 'RESONANCE', N5.tI, N5.IG; 'N8k(GFM_CC)', 'RESONANCE', N8.tI, N8.IG; ...
        'torus_v2(GFL 10s)', 'MOD-T|MOD-MIXED', G2.t_IG(:), G2.IG; 'collapse(GFM_L)', 'LOSS-OF-SYNC', Tr.t(:), Tr.Ig};
for r = 1:size(recs, 1)
  t = recs{r, 3}(:); IG = recs{r, 4}; if size(IG, 2) ~= 3 && size(IG, 1) == 3, IG = IG.'; end
  tu = (t(1):1/fs:t(end)).'; IGu = interp1(t, IG, tu, 'linear'); ab = (Cab*IGu.').'; z = ab(:, 1) + 1i*ab(:, 2);
  W = 1.5; starts = tu(1) + 1:1.0:tu(end) - W; if numel(starts) > 4, starts = starts(round(linspace(1, numel(starts), 4))); end
  for ws = starts, m = tu >= ws & tu < ws + W; rows = [rows; runall(sprintf('%s t=%.1f', recs{r, 1}, ws), recs{r, 2}, z(m), tu(m), opt)]; end
  fprintf('  [%5.0f s] %s\n', toc(t0), recs{r, 1});
end
T = cell2table(rows, 'VariableNames', {'case', 'truth', 'method', 'class', 'P', 'psi', 'eps', 'defect', 'floor', 'note'});
writetable(T, fullfile(outdir, 'E7_results.csv'));
fprintf('\n%-30s %-28s | %-10s %-13s %6s %5s %4s %8s %8s | %s\n', 'case', 'truth', 'method', 'class', 'P', 'psi', 'eps', 'defect', 'floor', 'note');
for i = 1:height(T)
  fprintf('%-30s %-28s | %-10s %-13s %+6.2f %5.1f %4.2f %8.4f %8.4f | %s\n', T.case{i}, T.truth{i}, T.method{i}, T.class{i}, T.P(i), T.psi(i), T.eps(i), T.defect(i), T.floor(i), T.note{i});
end
fprintf('\n==== scores: correct / non-abstained (abstentions), LOSS-OF-SYNC excluded (current-only readings) ====\n');
for mth = methods
  sel = strcmp(T.method, mth{1}) & ~startsWith(T.truth, 'PERIODIC') & ~strcmp(T.truth, 'LOSS-OF-SYNC');
  [h, n, a] = score(T, sel); fprintf('%-11s all classes: %3d/%-3d (abst %d)', mth{1}, h, n, a);
  sel2 = sel & ~strcmp(T.truth, 'RESONANCE');
  [h2, n2, a2] = score(T, sel2); fprintf(' | without resonance (no channel in the hodograph readings): %3d/%-3d (abst %d)\n', h2, n2, a2);
end
fprintf('\n==== floors on the stable distorted synthetic (T1 none): position %.4f / hodograph one-turn %.4f / instantaneous %.4f; defects %.4f / %.4f / %.4f ====\n', ...
  T.floor(find(strcmp(T.method,'geo_v5') & startsWith(T.case,'T1 none'),1)), T.floor(find(strcmp(T.method,'frenet_int') & startsWith(T.case,'T1 none'),1)), T.floor(find(strcmp(T.method,'frenet_raw') & startsWith(T.case,'T1 none'),1)), ...
  T.defect(find(strcmp(T.method,'geo_v5') & startsWith(T.case,'T1 none'),1)), T.defect(find(strcmp(T.method,'frenet_int') & startsWith(T.case,'T1 none'),1)), T.defect(find(strcmp(T.method,'frenet_raw') & startsWith(T.case,'T1 none'),1)));
fprintf('\n==== immunity: 1-|P| on the distorted AM/PM cases (T1, 50 dB) and on the 80 dB clean/distorted pair ====\n');
for mth = methods
  sel = strcmp(T.method, mth{1}) & (startsWith(T.case, 'T1 AM') | startsWith(T.case, 'T1 PM'));
  fprintf('%-11s median 1-|P| = %.4f, max = %.4f\n', mth{1}, median(1 - abs(T.P(sel))), max(1 - abs(T.P(sel))));
  for cs = {'T8 AM d=0.1 clean 80dB', 'T8 AM d=0.1 dist 80dB', 'T8 PM d=0.1 clean 80dB', 'T8 PM d=0.1 dist 80dB'}
    i = find(strcmp(T.method, mth{1}) & strcmp(T.case, cs{1}), 1); fprintf('     %-26s P=%+.4f psi=%5.1f class=%s\n', cs{1}, T.P(i), T.psi(i), T.class{i});
  end
end
fprintf('\n==== end E7 (%.0f s) ====\n', toc(t0));
end

function [hit, n, abst] = score(T, sel)
hit = 0; n = 0; abst = 0;
for i = find(sel).'
  if strcmp(T.class{i}, 'n/a'), continue; end
  alts = strsplit(T.truth{i}, '|'); ok = any(strcmp(T.class{i}, alts));
  if any(strcmp(T.class{i}, {'INVALID-CLOCK', 'MOD-INDET', 'INVALID'})), abst = abst + 1; continue; end
  n = n + 1; hit = hit + ok;
end
end

function tr = truthof(kind)
switch kind, case 'none', tr = 'STABLE'; case 'AM', tr = 'MOD-N'; case 'PM', tr = 'MOD-T'; end
end

function rows = runall(name, truth, z, t, opt)
rows = {};
c = geo_v5(z, [], t, opt);
rows(end+1, :) = {name, truth, 'geo_v5', c.class, c.P, c.psi, c.eps, c.defect, c.floor, sprintf('chordP=%+.3f', c.P_chord)};
f = cmp_frenet(z, t, c.T, opt);
rows(end+1, :) = {name, truth, 'frenet_raw', f.class_raw, f.P_raw, f.psi_raw, f.eps_raw, f.defect_raw, f.floor_raw, sprintf('derivative noise gain %.1f 1/s; position floor same propagation %.4f', f.noise_gain_v, f.floor_pos)};
rows(end+1, :) = {name, truth, 'frenet_int', f.class_int, f.P_int, f.psi_int, f.eps_int, f.defect_int, f.floor_int, ''};
end

function [z, t] = synth(fs, dur, f1, ramp, kind, depth, fm, dist, snr_db, seed)
t = (0:1/fs:dur).'; th = 2*pi*(f1*t + 0.5*ramp*t.^2); A = ones(size(t)); ph = zeros(size(t));
switch kind, case 'AM', A = 1 + depth*cos(2*pi*fm*t); case 'PM', ph = depth*cos(2*pi*fm*t); end
z = A.*exp(1i*(th + ph)); if dist, z = z + 0.05*exp(-1i*5*th) + 0.03*exp(1i*7*th) + 0.02*exp(-1i*th); end
rng(seed); z = z + 10^(-snr_db/20)*(randn(size(t)) + 1i*randn(size(t)))/sqrt(2);
end
