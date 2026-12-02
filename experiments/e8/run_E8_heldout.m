function run_E8_heldout(outdir, pattern)
%RUN_E8_HELDOUT  Part D of battery E8: the E6 held-out campaign (same 40 records, same verified truth, same declared
%  perturbations, same window lengths and positions, same pre-registered scorer score_e6.m) re-run with the orbit
%  readings only:
%    cur_only   current orbit alone, frozen rule without any voltage (no loss-of-synchronism channel)
%    geo_v5     the monitor of the paper: current orbit + voltage-referenced synchronism indicators
%    geo_v5_vi  the voltage-referenced branch already inside geo_v5 (product spinor with the shared LOSS flag)
%    pvec       the three-phase vector of per-phase instantaneous powers (u_R i_R, u_S i_S, u_T i_T), same instrument,
%               own clock (its 2 f1 rotation) and own LOSS flag (geo_pvec)
%    vfc        the current in the voltage frame (PowerFree: active and non-active components), same instrument, own
%               intrinsic LOSS flag (geo_power 'V')
%    pow        the product u i (geo_power 'M'); adm: the quotient u^-1 i (geo_power 'Y'): the |u|-scaled variants
%    pq_raw     unfiltered p-q comparator of E2 (no chord; its MOD subtypes are mapped to MOD-MIXED for the shared scorer)
%  Output: E8_windows.csv in the E6 format, then score_e6 is applied to it (per-method gates at 5 % false alarm on the
%  calibration split, latch, paired differences against geo_v5).
if nargin < 1, outdir = pwd; end; if nargin < 2, pattern = 'e6c_*.mat'; end
here = fileparts(mfilename('fullpath')); addpath(here); addpath(fullfile(here, '..', 'e6'));
wd = fullfile(getenv('HOME'), 'Documents', 'MATLAB', 'vsc_lib_work');
Cab = sqrt(2/3)*[1 -1/2 -1/2; 0 sqrt(3)/2 -sqrt(3)/2]; opt = e2_opts();
files = dir(fullfile(wd, pattern)); lens = [0.5 1 2]; hop = 1.5;
truthmap = containers.Map('KeyType', 'char', 'ValueType', 'char'); fid = fopen(fullfile(wd, 'E6_manifest_verified.csv'), 'r'); fgetl(fid);
while true, ln = fgetl(fid); if ~ischar(ln), break; end; c = strsplit(ln, ','); if numel(c) >= 10, truthmap(c{1}) = c{end-6}; end, end; fclose(fid);
rows = {}; T0 = tic; nrec = 0;
fprintf('\n==== E8-D run: %d held-out records, orbit readings (current / per-phase power vector / voltage frame / product / quotient) ====\n', numel(files));
for f = 1:numel(files)
  S = load(fullfile(wd, files(f).name)); info = S.info; t = S.t(:); IG = S.IG; V = S.VM;
  if ~isKey(truthmap, info.tag) || strcmp(truthmap(info.tag), 'REVIEW'), fprintf('  skipped %s (truth under review)\n', info.tag); continue; end
  truth = truthmap(info.tag); nrec = nrec + 1;
  if size(IG, 2) ~= 3, IG = IG.'; end; if size(V, 2) ~= 3, V = V.'; end
  ab = (Cab*IG.').'; z0 = ab(:, 1) + 1i*ab(:, 2); abv = (Cab*V.').'; w0 = abv(:, 1) + 1i*abv(:, 2);
  Pv = S.PP(:); Fv = S.FF(:);
  for L = lens
    starts = (t(1) + 1.0):hop:(t(end) - L - 0.1);
    for ws = starts
      m = t >= ws & t < ws + L; tt = t(m); if nnz(m) < 0.4/median(diff(t)), continue; end
      Vs = e6_perturb(z0(m), w0(m), tt, 1000*f + round(10*ws));
      for v = 1:numel(Vs)
        zz = Vs(v).z; ww = Vs(v).w;
        c = geo_v5(zz, ww, tt, opt); if isempty(c.fD), c.fD = NaN; end; if isempty(c.fDvi), c.fDvi = NaN; end
        base = {info.tag, truth, info.truth_knob, Vs(v).name, Vs(v).regime, L, ws - t(1), std(Pv(m)), max(abs(Fv(m) - 1))};
        cl_cur = e2_decide(0, c.defect, c.floor, c.fD, c.psi, c.eps, c.clock_valid, opt);
        rows(end+1, :) = [base, {'cur_only', cl_cur, c.defect, c.psi, c.eps, c.fD, 0, c.clock_reason, c.latency}]; %#ok<AGROW>
        rows(end+1, :) = [base, {'geo_v5', c.class, c.defect, c.psi, c.eps, c.fD, double(c.lost), c.clock_reason, c.latency}]; %#ok<AGROW>
        rows(end+1, :) = [base, {'geo_v5_vi', c.classvi, c.defvi, c.psivi, c.epsvi, c.fDvi, double(c.lost), c.clock_reason, c.latency}]; %#ok<AGROW>
        p = geo_pvec(zz, ww, tt, opt);
        rows(end+1, :) = [base, {'pvec', p.class, p.defect, p.psi, p.eps, p.fD, double(p.lost), sprintf('%s; share_n=%.2f; rho_p=%.3f; swing=%.2f', p.clock_reason, p.share_n, p.rho_p, p.Pbar_swing), p.latency}]; %#ok<AGROW>
        g = geo_power(zz, ww, tt, opt, 'V');
        rows(end+1, :) = [base, {'vfc', g.class, g.defect, g.psi, g.eps, g.fD, double(g.lost), sprintf('%s; psi_an=%.1f; rho=%.3f', g.clock_reason, g.psi_an, g.rho), g.latency}]; %#ok<AGROW>
        pm = geo_power(zz, ww, tt, opt, 'M');
        rows(end+1, :) = [base, {'pow', pm.class, pm.defect, pm.psi, pm.eps, pm.fD, double(pm.lost), sprintf('%s; rho=%.3f', pm.clock_reason, pm.rho), pm.latency}]; %#ok<AGROW>
        y = geo_power(zz, ww, tt, opt, 'Y');
        rows(end+1, :) = [base, {'adm', y.class, y.defect, y.psi, y.eps, y.fD, double(y.lost), y.clock_reason, y.latency}]; %#ok<AGROW>
        q = cmp_pq(zz, ww, tt, opt); qc = q.class; if startsWith(qc, 'MOD'), qc = 'MOD-MIXED'; end
        rows(end+1, :) = [base, {'pq_raw', qc, q.defect, NaN, NaN, q.fD, 0, q.class, L}]; %#ok<AGROW>
      end
    end
  end
  fprintf('  [%6.0f s] %-32s %-13s rows so far %d\n', toc(T0), info.tag, truth, size(rows, 1));
end
T = cell2table(rows, 'VariableNames', {'tag', 'truth', 'truth_knob', 'variant', 'regime', 'win_s', 't0_rel', 'P_std', 'f_dev', 'method', 'class', 'stat', 'psi', 'eps', 'fD', 'lost', 'note', 'latency_s'});
writetable(T, fullfile(outdir, 'E8_windows.csv'));
fprintf('==== E8-D run done: %d records, %d rows, %.0f s ====\n', nrec, height(T), toc(T0));
score_e6(fullfile(outdir, 'E8_windows.csv'), outdir);
end
