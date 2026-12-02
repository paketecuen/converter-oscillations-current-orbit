function analyze_e5(outdir)
%ANALYZE_E5  Switched-plant records (e5c_*.mat): the frozen pipeline geo_v5 (current + voltage) and the comparators on the
%  10 kS/s acquisition version, and geo_v5 alone on the 50 kS/s version (stress test of the top-decile noise floor under
%  PWM ripple). Writes E5_windows.csv and prints the classification and floor tables.
if nargin < 1, outdir = pwd; end
here = fileparts(mfilename('fullpath')); addpath(here); addpath(fullfile(here, '..', 'e2'));
wd = fullfile(getenv('HOME'), 'Documents', 'MATLAB', 'vsc_lib_work');
Cab = sqrt(2/3)*[1 -1/2 -1/2; 0 sqrt(3)/2 -sqrt(3)/2]; opt = e2_opts(); W = 1.5;
files = dir(fullfile(wd, 'e5c_*.mat')); rows = {};
fprintf('\n==== E5 analysis (%d switched-plant captures) ====\n', numel(files));
for f = 1:numel(files)
  S = load(fullfile(wd, files(f).name)); info = S.info; tag = info.tag;
  for ver = {'acq10k', 'raw50k'}
    if strcmp(ver{1}, 'acq10k'), R = S; else, if ~isfield(S, 'raw50k'), continue; end; R = S.raw50k; end
    t = R.t(:); if isfield(R, 'VM'), V = R.VM; else, V = R.VG; end; IG = R.IG;
    if size(IG, 2) ~= 3, IG = IG.'; end; if size(V, 2) ~= 3, V = V.'; end
    ab = (Cab*IG.').'; z = ab(:, 1) + 1i*ab(:, 2); abv = (Cab*V.').'; w = abv(:, 1) + 1i*abv(:, 2);
    dur = t(end) - t(1); if dur >= 7.5, rel = [2 4 6]; elseif dur >= 4.5, rel = [1.5 3]; else, rel = [1 2]; end
    starts = t(1) + rel(rel + W <= dur);
    for ws = starts
      m = t >= ws & t < ws + W; zz = z(m); ww = w(m); tt = t(m); dt = median(diff(tt));
      c = geo_v5(zz, ww, tt, opt);
      n = numel(zz); X = abs(fft((zz - mean(zz)).*(0.5 - 0.5*cos(2*pi*(0:n-1)'/(n-1))))).^2; fr = (0:n-1)'/(n*dt); fr(fr > 1/(2*dt)) = fr(fr > 1/(2*dt)) - 1/dt;
      Ehf = sum(X(abs(fr) > 1500))/sum(X);
      Pm = []; if isfield(R, 'PP'), Pm = R.PP(m); end; if isfield(S, 'PP') && strcmp(ver{1}, 'acq10k'), Pm = S.PP(m); end
      if strcmp(ver{1}, 'acq10k')
        p = cmp_pmu(zz, tt, 50, opt); q = cmp_tfls(zz, tt, 50, opt); mp = cmp_mpencil(zz, tt, 50, opt); g = cmp_gdsc(zz, tt, c.T, opt); li = cmp_lissajous(zz, ww, tt, c.T, opt);
        cmpc = {p.class, q.class, mp.class, g.class, li.class}; cmpP = [p.P q.P mp.P g.P li.P];
      else
        cmpc = {'', '', '', '', ''}; cmpP = nan(1, 5);
      end
      rows(end+1, :) = {tag, ver{1}, ws - t(1), c.class, c.classvi, c.P, c.psi, c.eps, c.defect, c.floor, c.sigma, c.fD, c.tau, c.th, c.r, c.slips, c.clock_reason, Ehf, ...
        cmpc{1}, cmpP(1), cmpc{2}, cmpP(2), cmpc{3}, cmpP(3), cmpc{4}, cmpP(4), cmpc{5}, cmpP(5), std(Pm)}; %#ok<AGROW>
    end
  end
end
T = cell2table(rows, 'VariableNames', {'tag', 'version', 't0_rel', 'geo_class', 'geo_class_vi', 'P', 'psi', 'eps', 'defect', 'floor', 'sigma', 'fD', 'tau_ms', 'theta_deg', 'r', 'slips', 'clock', 'E_above_1500Hz', ...
  'pmu_class', 'pmu_P', 'tfls_class', 'tfls_P', 'pencil_class', 'pencil_P', 'gdsc_class', 'gdsc_P', 'liss_class', 'liss_P', 'P_std'});
writetable(T, fullfile(outdir, 'E5_windows.csv'));
fprintf('\n%-22s %-7s %4s | %-12s %-12s %+5s %5s %4s %7s %7s %6s %6s | %6s %5s %5s | %6s %5s | %s\n', 'tag', 'ver', 't0', 'geo', 'geo_vi', 'P', 'psi', 'eps', 'defect', 'floor', 'fD', 'Ehf', 'tau', 'th', 'r', 'Pstd', 'slips', 'clock');
for i = 1:size(rows, 1)
  fprintf('%-22s %-7s %4.1f | %-12s %-12s %+5.2f %5.1f %4.2f %7.4f %7.4f %6.0f %6.4f | %6.1f %+5.0f %5.3f | %6.3f %5d | %s\n', rows{i, 1}, rows{i, 2}, rows{i, 3}, rows{i, 4}, rows{i, 5}, rows{i, 6}, rows{i, 7}, rows{i, 8}, rows{i, 9}, rows{i, 10}, rows{i, 12}, rows{i, 18}, rows{i, 13}, rows{i, 14}, rows{i, 15}, rows{i, 29}, rows{i, 16}, rows{i, 17});
end
fprintf('\n==== comparators on the 10 kS/s acquisition (class / P) ====\n');
sel = strcmp(T.version, 'acq10k');
disp(T(sel, {'tag', 't0_rel', 'pmu_class', 'pmu_P', 'tfls_class', 'tfls_P', 'pencil_class', 'pencil_P', 'gdsc_class', 'gdsc_P', 'liss_class', 'liss_P'}));
fprintf('\n==== noise floor under PWM ripple: geo_v5 defect vs top-decile floor (3*floor gate = %.4f abs floor) ====\n', opt.abs_floor);
fprintf('%-22s %-7s %7s %7s %7s %8s %-12s\n', 'tag', 'ver', 'defect', 'floor', '3floor', 'def/gate', 'class');
for i = 1:height(T)
  gate = max(3*T.floor(i), opt.abs_floor);
  fprintf('%-22s %-7s %7.4f %7.4f %7.4f %8.2f %-12s\n', T.tag{i}, T.version{i}, T.defect(i), T.floor(i), 3*T.floor(i), T.defect(i)/gate, T.geo_class{i});
end
fprintf('==== end E5 analysis ====\n');
end

function s = ab(cl)
s = strrep(strrep(strrep(strrep(strrep(strrep(cl, 'RESONANCE', 'RES'), 'STABLE', 'STB'), 'MOD-MIXED', 'MIX'), 'MOD-INDET', 'IND'), 'LOSS-OF-SYNC', 'LOS'), 'INVALID-CLOCK', 'INVCLK');
end
