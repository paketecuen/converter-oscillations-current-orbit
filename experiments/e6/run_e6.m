function run_e6(outdir, pattern)
%RUN_E6  Held-out campaign runner. For every e6c_*.mat record (truth assigned at capture), every declared perturbation
%  variant, every window length (0.5, 1, 2 s) and position: the frozen pipeline geo_v5.1 (current + voltage) and the
%  comparators in independent code. Nothing is tuned here: the frozen rule is applied as is, and every method's raw
%  statistics are stored so the scorer can calibrate the STABLE gate per method on the calibration split.
%  Output: E6_windows.csv (one row per record x variant x window x method).
if nargin < 1, outdir = pwd; end; if nargin < 2, pattern = 'e6c_*.mat'; end
here = fileparts(mfilename('fullpath')); addpath(here); addpath(fullfile(here, '..', 'e2'));
wd = fullfile(getenv('HOME'), 'Documents', 'MATLAB', 'vsc_lib_work');
Cab = sqrt(2/3)*[1 -1/2 -1/2; 0 sqrt(3)/2 -sqrt(3)/2]; opt = e2_opts();
files = dir(fullfile(wd, pattern)); lens = [0.5 1 2]; hop = 1.5;
% verified truth (verify_e6.m): knob class confirmed by the simulation's own P/f/|Ig|, or relabelled, or REVIEW (excluded)
truthmap = containers.Map('KeyType', 'char', 'ValueType', 'char'); fid = fopen(fullfile(wd, 'E6_manifest_verified.csv'), 'r'); hdr = fgetl(fid); %#ok<NASGU>
while true, ln = fgetl(fid); if ~ischar(ln), break; end; c = strsplit(ln, ','); if numel(c) >= 10, truthmap(c{1}) = c{end-6}; end, end; fclose(fid);   % truth_final = 7th field from the end (robust to commas in the plant name)
rows = {}; T0 = tic; nrec = 0;
fprintf('\n==== E6 run: %d held-out records, pipeline %s ====\n', numel(files), 'geo_v5.1 (frozen, see FREEZE_geo_v5.txt)');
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
        c = geo_v5(zz, ww, tt, opt);
        base = {info.tag, truth, info.truth_knob, Vs(v).name, Vs(v).regime, L, ws - t(1), std(Pv(m)), max(abs(Fv(m) - 1))};
        rows(end+1, :) = [base, {'geo_v5', c.class, c.defect, c.psi, c.eps, c.fD, double(c.lost), c.clock_reason, c.latency}]; %#ok<AGROW>
        rows(end+1, :) = [base, {'geo_v5_vi', c.classvi, c.defvi, c.psivi, c.epsvi, c.fDvi, double(c.lost), c.clock_reason, c.latency}]; %#ok<AGROW>
        p = cmp_pmu(zz, tt, 50, opt);  rows(end+1, :) = [base, {'pmu_P', p.class, p.defect, p.psi, p.eps, p.fD, 0, '', L + 0.04}]; %#ok<AGROW>
        q = cmp_tfls(zz, tt, 50, opt); rows(end+1, :) = [base, {'tf_ls', q.class, q.defect, q.psi, q.eps, q.fD, 0, sprintf('res=%.4f', q.res_rel), L + 0.06}]; %#ok<AGROW>
        g = cmp_gdsc(zz, tt, c.T, opt); rows(end+1, :) = [base, {'gdsc', g.class, g.defect, g.psi, g.eps, g.fD, 0, '', L + 0.02}]; %#ok<AGROW>
        li = cmp_lissajous(zz, ww, tt, c.T, opt); rows(end+1, :) = [base, {'lissajous', li.class, li.defect, li.psi, li.eps, li.fD, 0, '', L + c.T}]; %#ok<AGROW>
        if L >= 1
          mp = cmp_mpencil(zz, tt, 50, opt); rows(end+1, :) = [base, {'m_pencil', mp.class, mp.defect, mp.psi, mp.eps, mp.fD, 0, mp.note, L}]; %#ok<AGROW>
        else
          rows(end+1, :) = [base, {'m_pencil', 'n/a', NaN, NaN, NaN, NaN, 0, 'window < 1 s', NaN}]; %#ok<AGROW>
        end
      end
    end
  end
  fprintf('  [%6.0f s] %-32s %-13s rows so far %d\n', toc(T0), info.tag, truth, size(rows, 1));
end
T = cell2table(rows, 'VariableNames', {'tag', 'truth', 'truth_knob', 'variant', 'regime', 'win_s', 't0_rel', 'P_std', 'f_dev', 'method', 'class', 'stat', 'psi', 'eps', 'fD', 'lost', 'note', 'latency_s'});
writetable(T, fullfile(outdir, 'E6_windows.csv'));
fprintf('==== E6 run done: %d records, %d rows, %.0f s ====\n', nrec, height(T), toc(T0));
end
