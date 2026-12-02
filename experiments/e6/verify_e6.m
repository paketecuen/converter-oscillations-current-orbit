function verify_e6()
%VERIFY_E6  Objective truth per held-out record from the simulation's own P, f and |Ig| (last 2 s, edges of the
%  acquisition FIR excluded), compared with the knob class. Rule (declared before scoring):
%    STABLE       : std(P) < 0.01 and max|f-1| < 0.02, or a decaying ringing (std(P) < 0.05, second half < 0.7 first half)
%    MOD          : std(P) > 0.02, max|f-1| < 0.5, |Ig| < 3 pu, P never below -0.25, not decaying (bounded sustained oscillation)
%    RESONANCE    : as MOD but on GFM_CC (LCL plant; the oscillation is the LCL resonance, verified by the spectrum of Ig:
%                   more energy above 300 Hz than below 100 Hz, fundamental excluded)
%    LOSS-OF-SYNC : max|f-1| > 0.5, or (mean P < 0.5 P0 and |Ig| > 2 pu), or pole slipping (std P > 0.2 and P swings below -0.25)
%  truth_final = knob class if it verifies; otherwise the single class that verifies (relabelled, logged);
%  otherwise REVIEW (excluded from scoring). Writes E6_manifest_verified.csv. The pipeline never sees this step.
wd = fullfile(getenv('HOME'), 'Documents', 'MATLAB', 'vsc_lib_work');
files = dir(fullfile(wd, 'e6c_*.mat')); Cab = sqrt(2/3)*[1 -1/2 -1/2; 0 sqrt(3)/2 -sqrt(3)/2];
fid = fopen(fullfile(wd, 'E6_manifest_verified.csv'), 'w');
fprintf(fid, 'tag,plant,truth_knob,truth_final,status,P_mean,P_std,f_dev,Ig_max,E_hf_ratio\n');
fprintf('%-30s %-13s %-13s %-10s %7s %7s %7s %6s %6s\n', 'tag', 'knob', 'final', 'status', 'Pmean', 'Pstd', 'fdev', 'Igmax', 'Ehf');
for f = 1:numel(files)
  S = load(fullfile(wd, files(f).name)); info = S.info; t = S.t(:); dt = median(diff(t));
  m = t > t(end) - 2.1 & t < t(end) - 0.1; P = S.PP(m); F = S.FF(m); IG = S.IG; if size(IG, 2) ~= 3, IG = IG.'; end
  Igm = max(max(abs(IG(m, :)))); Pm = mean(P); Ps = std(P); fdev = max(abs(F - 1));
  P0 = 0.5; if isfield(info, 'P0'), P0 = info.P0; end
  ab = (Cab*IG(m, :).').'; z = ab(:, 1) + 1i*ab(:, 2); n = numel(z); w = 0.5 - 0.5*cos(2*pi*(0:n-1)'/(n-1));
  X = abs(fft((z - mean(z)).*w)).^2; fr = (0:n-1)'/(n*dt); fr(fr > 1/(2*dt)) = fr(fr > 1/(2*dt)) - 1/dt; fa = abs(fr);
  Ehf = sum(X(fa > 300))/max(sum(X(fa < 100 & abs(fa - 50) > 3)), eps);
  isLCL = contains(info.tag, 'gfmcc');
  h = floor(numel(P)/2); decaying = std(P(h+1:end)) < 0.7*std(P(1:h));   % ringing after an event that is dying out
  v = struct('STABLE', (Ps < 0.01 && fdev < 0.02) || (Ps < 0.05 && fdev < 0.02 && decaying), ...
             'MOD', Ps > 0.02 && fdev < 0.5 && Igm < 3 && min(P) > -0.25 && ~(isLCL && Ehf > 1) && ~decaying, ...
             'RESONANCE', Ps > 0.02 && fdev < 0.5 && isLCL && Ehf > 1 && ~decaying, ...
             'LOSS_OF_SYNC', fdev > 0.5 || (Pm < 0.5*P0 && Igm > 2) || (Ps > 0.2 && min(P) < -0.25));   % third clause: pole slipping of a current-limited plant (P swings deeply negative)
  knob = info.truth_knob; kf = strrep(knob, '-', '_');
  if v.(kf), final = knob; status = 'verified';
  else
    ok = fieldnames(v); ok = ok(cellfun(@(k) v.(k), ok));
    if numel(ok) == 1, final = strrep(ok{1}, '_', '-'); status = 'relabelled'; else, final = 'REVIEW'; status = 'review'; end
  end
  fprintf(fid, '%s,%s,%s,%s,%s,%.4f,%.4f,%.4f,%.3f,%.3f\n', info.tag, strrep(info.plant, ',', ';'), knob, final, status, Pm, Ps, fdev, Igm, Ehf);
  fprintf('%-30s %-13s %-13s %-10s %7.3f %7.4f %7.3f %6.2f %6.2f\n', info.tag, knob, final, status, Pm, Ps, fdev, Igm, Ehf);
end
fclose(fid);
end
