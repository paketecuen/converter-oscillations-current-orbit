function run_E2_sweeps(outdir)
%RUN_E2_SWEEPS  Two sweeps for the comparison figure: (1) modulation frequency 2-48 Hz at depth 0.05 (AM and PM) with the
%  standard distortion and 50 dB noise: polarization read by each method and detection; (2) frequency ramps 0-3 Hz/s at
%  49.5 Hz without modulation: false alarms. Methods: geo_v5, PMU P-class, Taylor-Fourier LS, matrix pencil, GDSC.
if nargin < 1, outdir = pwd; end
here = fileparts(mfilename('fullpath')); addpath(here); opt = e2_opts(); fs = 1e4;
meths = {'geo_v5', 'pmu_P', 'tf_ls', 'm_pencil', 'gdsc'}; fms = 2:2:48; kinds = {'AM', 'PM'}; depth = 0.05;
Pv = nan(numel(fms), numel(meths), 2); det = Pv; cls = cell(numel(fms), numel(meths), 2);
for ik = 1:2
  for i = 1:numel(fms)
    [z, t] = synth(fs, 3, 50, 0, kinds{ik}, depth, fms(i), true, 50, 11);
    cs = allmeth(z, t, opt);
    for j = 1:numel(meths), Pv(i, j, ik) = cs{j}.P; det(i, j, ik) = startsWith(cs{j}.class, 'MOD'); cls{i, j, ik} = cs{j}.class; end
  end
end
ramps = 0:0.25:3; fa = nan(numel(ramps), numel(meths)); clr = cell(numel(ramps), numel(meths));
for i = 1:numel(ramps)
  [z, t] = synth(fs, 3, 49.5, ramps(i), 'none', 0, 21, true, 50, 12);
  cs = allmeth(z, t, opt);
  for j = 1:numel(meths), fa(i, j) = ~strcmp(cs{j}.class, 'STABLE'); clr{i, j} = cs{j}.class; end
end
fprintf('\n==== sweep 1: depth-0.05 modulation at f_m (AM | PM), distortion + 50 dB. Entries: class(P) ====\n');
fprintf('%5s |', 'f_m'); for j = 1:numel(meths), fprintf(' %-24s|', meths{j}); end; fprintf('\n');
for i = 1:numel(fms)
  fprintf('%5.0f |', fms(i));
  for j = 1:numel(meths), fprintf(' %-9s%+5.2f %-9s%+5.2f|', abbr(cls{i, j, 1}), Pv(i, j, 1), abbr(cls{i, j, 2}), Pv(i, j, 2)); end
  fprintf('\n');
end
fprintf('detected (of %d x 2):', numel(fms)); for j = 1:numel(meths), fprintf('  %s %d', meths{j}, nansum(det(:, j, 1)) + nansum(det(:, j, 2))); end; fprintf('\n');
fprintf('\n==== sweep 2: frequency ramp at 49.5 Hz, no modulation, distortion + 50 dB. Entries: class ====\n');
fprintf('%6s |', 'Hz/s'); for j = 1:numel(meths), fprintf(' %-10s|', meths{j}); end; fprintf('\n');
for i = 1:numel(ramps), fprintf('%6.2f |', ramps(i)); for j = 1:numel(meths), fprintf(' %-10s|', abbr(clr{i, j})); end; fprintf('\n'); end
fprintf('false alarms (of %d):', numel(ramps)); for j = 1:numel(meths), fprintf('  %s %d', meths{j}, sum(fa(:, j))); end; fprintf('\n');
T1 = array2table([fms(:) squeeze(Pv(:, :, 1)) squeeze(Pv(:, :, 2)) squeeze(det(:, :, 1)) squeeze(det(:, :, 2))], ...
  'VariableNames', [{'fm'}, strcat('P_AM_', meths), strcat('P_PM_', meths), strcat('det_AM_', meths), strcat('det_PM_', meths)]);
writetable(T1, fullfile(outdir, 'E2_sweep_fm.csv'));
T2 = array2table([ramps(:) fa], 'VariableNames', [{'ramp_Hz_s'}, strcat('fa_', meths)]); writetable(T2, fullfile(outdir, 'E2_sweep_ramp.csv'));
try
  f = figure('Position', [50 50 1500 440], 'visible', 'off'); mk = {'-o', '-s', '-^', '-d', '-v'};
  subplot(1, 3, 1); hold on; grid on; for j = 1:numel(meths), plot(fms, Pv(:, j, 1), mk{j}, 'DisplayName', meths{j}); end
  ylim([-1.1 1.1]); xlabel('f_m (Hz)'); ylabel('P  (-1 = amplitude, +1 = phase)'); title('AM depth 0.05: polarization read vs f_m'); legend('Location', 'best');
  subplot(1, 3, 2); hold on; grid on; for j = 1:numel(meths), plot(fms, Pv(:, j, 2), mk{j}, 'DisplayName', meths{j}); end
  ylim([-1.1 1.1]); xlabel('f_m (Hz)'); ylabel('P'); title('PM depth 0.05: polarization read vs f_m');
  subplot(1, 3, 3); hold on; grid on; for j = 1:numel(meths), plot(ramps, cumsum(fa(:, j)), mk{j}, 'DisplayName', meths{j}); end
  xlabel('frequency ramp (Hz/s)'); ylabel('cumulative false alarms'); title('No modulation, 49.5 Hz + ramp: false alarms'); legend('Location', 'best');
  exportgraphics(f, fullfile(outdir, 'FIG_E2_sweeps.png'), 'Resolution', 130); fprintf('figure saved: FIG_E2_sweeps.png\n');
catch ME, fprintf('figure failed: %s\n', ME.message); end
end

function s = abbr(cl)
s = strrep(strrep(strrep(strrep(strrep(cl, 'RESONANCE', 'RES'), 'STABLE', 'STB'), 'MOD-MIXED', 'MIX'), 'MOD-INDET', 'IND'), 'INVALID-CLOCK', 'INVCLK');
end

function cs = allmeth(z, t, opt)
c = geo_v5(z, [], t, opt); p = cmp_pmu(z, t, 50, opt); q = cmp_tfls(z, t, 50, opt); m = cmp_mpencil(z, t, 50, opt); g = cmp_gdsc(z, t, c.T, opt);
cs = {c, p, q, m, g};
end

function [z, t] = synth(fs, dur, f1, ramp, kind, depth, fm, dist, snr_db, seed)
t = (0:1/fs:dur).'; th = 2*pi*(f1*t + 0.5*ramp*t.^2); A = ones(size(t)); ph = zeros(size(t));
switch kind, case 'AM', A = 1 + depth*cos(2*pi*fm*t); case 'PM', ph = depth*cos(2*pi*fm*t); end
z = A.*exp(1i*(th + ph)); if dist, z = z + 0.05*exp(-1i*5*th) + 0.03*exp(1i*7*th) + 0.02*exp(-1i*th); end
rng(seed); z = z + 10^(-snr_db/20)*(randn(size(t)) + 1i*randn(size(t)))/sqrt(2);
end
