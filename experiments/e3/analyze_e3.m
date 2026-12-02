function analyze_e3(outdir)
%ANALYZE_E3  Reads every e3_*.mat capture (GFL_test) and applies the frozen pipeline geo_v5 (current + voltage) on sliding
%  windows. Produces: per-window table (E3_windows.csv), the continuation summary in wn_PLL with a square-root (Hopf)
%  fit of the amplitude near the stable boundary, the sustained-oscillation check over 30 s, the E4 sweep outcome
%  (w_V, w_P) and the ideal-PLL oracle outcome. Figure FIG_E3.png.
if nargin < 1, outdir = pwd; end
here = fileparts(mfilename('fullpath')); addpath(here); addpath(fullfile(here, '..', 'e2'));
wd = fullfile(getenv('HOME'), 'Documents', 'MATLAB', 'vsc_lib_work');
Cab = sqrt(2/3)*[1 -1/2 -1/2; 0 sqrt(3)/2 -sqrt(3)/2]; opt = e2_opts(); W = 1.5;
files = dir(fullfile(wd, 'e3c_*.mat')); rows = {}; runs = struct([]);
fprintf('\n==== E3/E4 analysis (%d captures) ====\n', numel(files));
for f = 1:numel(files)
  S = load(fullfile(wd, files(f).name)); t = S.t(:); IG = S.IG; VM = S.VM; if size(IG, 2) ~= 3, IG = IG.'; end; if size(VM, 2) ~= 3, VM = VM.'; end
  ab = (Cab*IG.').'; z = ab(:, 1) + 1i*ab(:, 2); abv = (Cab*VM.').'; w = abv(:, 1) + 1i*abv(:, 2);
  info = S.info; tag = info.tag; tend = t(end);
  dur = tend - t(1);
  if dur >= 20, rel = 3:3:(dur - W); elseif dur >= 9, rel = [1 2.5 4 6 8]; else, rel = [1 2.5 4]; end
  starts = t(1) + rel(rel + W <= dur);
  R = struct('tag', tag, 'Lg', info.Lg, 'wn', info.wn_PLL, 'wV', info.w_V, 'wP', info.w_P, 'tend', tend, 'cls', {{}}, 'Pstd', [], 'defect', [], 'psi', [], 'eps', [], 'tau', [], 'th', [], 'r', [], 'Pmean', [], 'fmin', [], 'fmax', [], 'Igmax', [], 'ts', []);
  for ws = starts
    m = t >= ws & t < ws + W; c = geo_v5(z(m), w(m), t(m), opt);
    Pm = S.PP(m); Fm = S.FF(m); Igm = max(max(abs(IG(m, :))));
    rows(end+1, :) = {tag, info.Lg*1e3, info.wn_PLL, info.w_V, info.w_P, ws, c.class, c.classvi, c.P, c.psi, c.eps, c.defect, c.tau, c.th, c.r, c.tau2, c.th2, c.r2, c.slips, std(Pm), mean(Pm), min(Fm), max(Fm), Igm, c.clock_reason}; %#ok<AGROW>
    R.cls{end+1} = c.class; R.Pstd(end+1) = std(Pm); R.defect(end+1) = c.defect; R.psi(end+1) = c.psi; R.eps(end+1) = c.eps; R.tau(end+1) = c.tau; R.th(end+1) = c.th; R.r(end+1) = c.r;
    R.Pmean(end+1) = mean(Pm); R.fmin(end+1) = min(Fm); R.fmax(end+1) = max(Fm); R.Igmax(end+1) = Igm; R.ts(end+1) = ws;
  end
  runs = [runs; R]; %#ok<AGROW>
end
T = cell2table(rows, 'VariableNames', {'tag', 'Lg_mH', 'wn_PLL', 'w_V', 'w_P', 't0', 'class', 'class_vi', 'P', 'psi', 'eps', 'defect', 'tau_ms', 'theta_deg', 'r', 'tau2_ms', 'theta2_deg', 'r2', 'slips', 'P_std', 'P_mean', 'f_min', 'f_max', 'Ig_max_pu', 'clock'});
writetable(T, fullfile(outdir, 'E3_windows.csv'));
fprintf('\n%-16s %4s %4s %4s | %5s | %-12s %-12s %+5s %5s %4s %6s | %6s %5s %5s | %5s %5s %5s %5s | %s\n', 'tag', 'wn', 'wV', 'wP', 't0', 'class', 'class_vi', 'P', 'psi', 'eps', 'defect', 'tau', 'th', 'r', 'Pstd', 'fmin', 'fmax', 'Igmax', 'clock');
for i = 1:height(T)
  fprintf('%-16s %4d %4d %4d | %5.1f | %-12s %-12s %+5.2f %5.1f %4.2f %6.3f | %6.1f %+5.0f %5.3f | %5.3f %5.3f %5.3f %5.2f | %s\n', T.tag{i}, T.wn_PLL(i), T.w_V(i), T.w_P(i), T.t0(i), T.class{i}, T.class_vi{i}, T.P(i), T.psi(i), T.eps(i), T.defect(i), T.tau_ms(i), T.theta_deg(i), T.r(i), T.P_std(i), T.f_min(i), T.f_max(i), T.Ig_max_pu(i), T.clock{i});
end
% ---------- sustained check (30 s) ----------
k = find(strcmp({runs.tag}, 'showcase30'));
if ~isempty(k)
  R = runs(k); fprintf('\n==== A: showcase 30 s (Lg %.1f mH, wn %d) ====\n', R.Lg*1e3, R.wn);
  pf = polyfit(R.ts, R.Pstd, 1);
  fprintf('P std per window: first %.3f, last %.3f, mean %.3f, cv %.3f, trend %+.2e per s (%.1f %% over the record)\n', R.Pstd(1), R.Pstd(end), mean(R.Pstd), std(R.Pstd)/mean(R.Pstd), pf(1), 100*pf(1)*(R.ts(end) - R.ts(1))/mean(R.Pstd));
  fprintf('classes: %s\n', strjoin(unique(R.cls), ', '));
  fprintf('psi %.1f..%.1f  eps %.2f..%.2f  tau %.1f..%.1f ms  theta %+.0f..%+.0f  r %.3f..%.3f\n', min(R.psi), max(R.psi), min(R.eps), max(R.eps), min(R.tau), max(R.tau), min(R.th), max(R.th), min(R.r), max(R.r));
  fprintf('P mean %.3f  f range %.3f..%.3f pu  |Ig| max %.2f pu (Imax 5)\n', mean(R.Pmean), min(R.fmin), max(R.fmax), max(R.Igmax));
end
% ---------- continuation in wn_PLL ----------
sel = find(arrayfun(@(r) abs(r.Lg - 0.8e-3) < 1e-9 && r.wV == 50 && r.wP == 5 && ~startsWith(r.tag, 'oracle') && ~startsWith(r.tag, 'hyst'), runs));
if ~isempty(sel)
  wn = arrayfun(@(r) r.wn, runs(sel)); [wn, ix] = sort(wn); sel = sel(ix);
  A = arrayfun(@(r) mean(r.Pstd(r.ts - r.ts(1) >= 3)), runs(sel)); Dd = arrayfun(@(r) mean(r.defect(r.ts - r.ts(1) >= 3)), runs(sel));
  cl = arrayfun(@(r) strjoin(unique(r.cls), '/'), runs(sel), 'UniformOutput', false);
  fprintf('\n==== B: continuation at Lg 0.8 mH ====\n%5s %8s %8s  %s\n', 'wn', 'P_std', 'defect', 'classes');
  for i = 1:numel(sel), fprintf('%5d %8.4f %8.4f  %s\n', wn(i), A(i), Dd(i), cl{i}); end
  osc = A > 0.01 & ~contains(cl, 'LOSS'); st = find(A <= 0.01, 1);
  if any(osc) && ~isempty(st)
    j = find(osc); j = j(wn(j) < wn(st)); j = j(max(1, end-2):end);   % the oscillating points nearest the stable boundary
    if numel(j) >= 2
      pf = polyfit(wn(j), A(j).^2, 1); wnc = -pf(2)/pf(1);
      fprintf('square-root law fit on wn = %s: A^2 = %.3e*(wn_c - wn), wn_c = %.1f rad/s (first stable point at %d)\n', mat2str(wn(j)), -pf(1), wnc, wn(st));
      big = find(A > 0.05); if ~isempty(big), fprintf('hard-onset check: last amplitude on the large branch A(%d) = %.3f, next point A(%d) = %.4f (ratio %.0f): %s\n', wn(big(end)), A(big(end)), wn(min(big(end)+1, numel(A))), A(min(big(end)+1, numel(A))), A(big(end))/max(A(min(big(end)+1, numel(A))), 1e-6), 'the amplitude does not go to zero continuously; see the hysteresis test'); end
    end
  end
end
% ---------- E4 ----------
sel = find(arrayfun(@(r) startsWith(r.tag, 'wV_') || startsWith(r.tag, 'wP_') || startsWith(r.tag, 'e4x_'), runs));
if ~isempty(sel)
  fprintf('\n==== D (E4): stable cell Lg 0.5 mH, wn 240; sweeps of w_V, w_P and the extra probes (P std first/last window; psi/eps of the last window; two-stage probe of the last window) ====\n%-22s %5s %5s %9s %9s %-20s %5s %5s %7s %6s\n', 'tag', 'wV', 'wP', 'Pstd_1st', 'Pstd_last', 'classes', 'psi', 'eps', 'tau2', 'th2');
  for i = sel.', R = runs(i); fprintf('%-22s %5d %5d %9.4f %9.4f %-20s %5.1f %5.2f %7s %6s\n', R.tag, R.wV, R.wP, R.Pstd(1), R.Pstd(end), strjoin(unique(R.cls), '/'), R.psi(end), R.eps(end), '', ''); end
end
% ---------- hysteresis ----------
sel = find(arrayfun(@(r) startsWith(r.tag, 'hyst'), runs));
if ~isempty(sel)
  fprintf('\n==== B2: hysteresis (restart from the wn=320 limit-cycle state) ====\n%-22s %4s %8s %8s %-20s\n', 'tag', 'wn', 'Pstd_1st', 'Pstd_last', 'classes');
  for i = sel.', R = runs(i); fprintf('%-22s %4d %8.4f %8.4f %-20s\n', R.tag, R.wn, R.Pstd(1), R.Pstd(end), strjoin(unique(R.cls), '/')); end
end
% ---------- oracle ----------
sel = find(arrayfun(@(r) startsWith(r.tag, 'oracle'), runs));
if ~isempty(sel)
  fprintf('\n==== C: ideal-PLL oracle ====\n%-16s %4s %8s %-20s %6s %6s\n', 'tag', 'wn', 'P_std', 'classes', 'fmin', 'fmax');
  for i = sel.', R = runs(i); fprintf('%-16s %4d %8.4f %-20s %6.3f %6.3f\n', R.tag, R.wn, mean(R.Pstd), strjoin(unique(R.cls), '/'), min(R.fmin), max(R.fmax)); end
end
% ---------- figure ----------
try
  fg = figure('Position', [40 40 1500 420], 'visible', 'off');
  subplot(1, 3, 1); hold on; grid on;
  sel = find(arrayfun(@(r) abs(r.Lg - 0.8e-3) < 1e-9 && r.wV == 50 && r.wP == 5 && ~startsWith(r.tag, 'oracle') && ~startsWith(r.tag, 'hyst'), runs));
  if ~isempty(sel), wn = arrayfun(@(r) r.wn, runs(sel)); A = arrayfun(@(r) mean(r.Pstd(r.ts - r.ts(1) >= 3)), runs(sel)); [wn, ix] = sort(wn); A = A(ix); plot(wn, A, 'o-'); end
  xlabel('wn_{PLL} (rad/s)'); ylabel('std of P over 1.5 s windows (pu)'); title('Continuation at L_g = 0.8 mH');
  subplot(1, 3, 2); hold on; grid on; k = find(strcmp({runs.tag}, 'showcase30'));
  if ~isempty(k), yyaxis left; plot(runs(k).ts, runs(k).psi, 'o-'); ylabel('\psi (deg)'); yyaxis right; plot(runs(k).ts, runs(k).eps, 's-'); ylabel('\epsilon'); end
  xlabel('window start (s)'); title('Showcase 30 s: orientation and ellipticity per window');
  subplot(1, 3, 3); hold on; grid on;
  for nm = {'e3c_showcase30.mat', 'e3c_oracle_wn240.mat'}
    fn = fullfile(wd, nm{1}); if exist(fn, 'file'), S = load(fn, 't', 'PP'); plot(S.t, S.PP, 'DisplayName', strrep(nm{1}, '.mat', '')); end
  end
  xlim([0 10]); xlabel('t (s)'); ylabel('P (pu)'); title('Showcase vs ideal-PLL oracle (wn 240)'); legend('Location', 'best');
  exportgraphics(fg, fullfile(outdir, 'FIG_E3.png'), 'Resolution', 130); fprintf('figure saved: FIG_E3.png\n');
catch ME, fprintf('figure failed: %s\n', ME.message); end
fprintf('==== end E3 analysis ====\n');
end
