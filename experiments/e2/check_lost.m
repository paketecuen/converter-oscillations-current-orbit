% Candidate loss-of-synchronism discriminators on collapse vs resonance vs oscillation windows:
% rho_lock (voltage-locked current fraction), kappa = |mean complex power over a period| / (Vrms*Irms), slips of the mean-power angle,
% slips of the instantaneous v-i angle, P mean. Records: GFL violent collapses (cont_wn200, wV_0400), GFM_L slow collapse, GFM_CC
% detailed N8k/N5k, averaged N8k, torus, stable.
addpath(pwd); wd = fullfile(getenv('HOME'),'Documents','MATLAB','vsc_lib_work'); Cab = sqrt(2/3)*[1 -1/2 -1/2; 0 sqrt(3)/2 -sqrt(3)/2]; fs = 1e4; opt = e2_opts();
recs = {};
for nm = {'e3c_cont_wn200','e3c_wV_0400','e3c_e4x_Qmode_wP_200','e3c_showcase30','e3c_wV_0100','e5c_gfmcc_N8k_sync','e5c_gfmcc_N5k_sync','e5c_gfmcc_stable_sync'}
  S = load(fullfile(wd,[nm{1} '.mat'])); t = S.t(:); IG = S.IG; V = []; if isfield(S,'VM'), V = S.VM; else, V = S.VG; end
  ab = (Cab*IG.').'; z = ab(:,1)+1i*ab(:,2); abv = (Cab*V.').'; w = abv(:,1)+1i*abv(:,2);
  t0s = [t(1)+1.5, t(1)+4]; if t(end) - t(1) < 6, t0s = t(1)+1.5; end
  for t0 = t0s, m = t >= t0 & t < t0+1.5; recs(end+1,:) = {sprintf('%s@%.1f', nm{1}(5:end), t0-t(1)), z(m), w(m), t(m), S.PP(m)}; end %#ok<AGROW>
end
C3 = load(fullfile(wd,'capture03.mat')); for k = 1:numel(C3.runs), if strcmp(C3.runs(k).R.tag,'A_SCR0.60'), Tr = C3.runs(k).R; end, end
t = Tr.t(:); tu = (t(1):1/fs:t(end)).'; IGu = interp1(t, Tr.Ig, tu, 'linear'); VGu = interp1(t, Tr.Vg, tu, 'linear'); ab = (Cab*IGu.').'; abv = (Cab*VGu.').'; z = ab(:,1)+1i*ab(:,2); w = abv(:,1)+1i*abv(:,2);
for t0 = [tu(1)+1, tu(1)+2, tu(1)+3], m = tu >= t0 & tu < t0+1.5; recs(end+1,:) = {sprintf('GFM_L_collapse@%.0f', t0-tu(1)), z(m), w(m), tu(m), interp1(t, Tr.P, tu(m))}; end
E = load(fullfile(wd,'e1b_cases.mat')); R = E.R; r = R(strcmp({R.name},'N8k')); t = r.tI(:); tu = (t(1):1/fs:t(end)).'; IGu = interp1(t, r.IG, tu, 'linear'); VGu = interp1(r.tV(:), r.VG, tu, 'linear'); ab = (Cab*IGu.').'; abv = (Cab*VGu.').'; z = ab(:,1)+1i*ab(:,2); w = abv(:,1)+1i*abv(:,2);
m = tu >= tu(1)+2 & tu < tu(1)+3.5; recs(end+1,:) = {'avg_N8k@2', z(m), w(m), tu(m), interp1(r.tP, r.P, tu(m))};
fprintf('%-26s | %-13s %-13s | %6s %6s %6s %6s %7s %7s %6s | %6s\n', 'record', 'class', 'class_vi', 'rho', 'kappa', 'slips', 'sl_in', 'drift', 'Pmean', 'fD', 'r');
for k = 1:size(recs,1)
  z = recs{k,2}; w = recs{k,3}; t = recs{k,4}; P = recs{k,5};
  c = geo_v5(z, w, t, opt);
  % kappa with the measured voltage period
  Tv = e2_localperiod(w, t, 0.25, [35 65], 0.05); Svi = conj(w).*z; Ic = cumtrapz(t, Svi); Sbar = (Ic - interp1(t, Ic, t - Tv, 'linear', NaN))./Tv; ok = ~isnan(Sbar);
  kappa = mean(abs(Sbar(ok)))/(rms(abs(w))*rms(abs(z)));
  fprintf('%-26s | %-13s %-13s | %6.3f %6.3f %6d %6d %+7.1f %+7.3f %6.0f | %6.3f\n', recs{k,1}, c.class, c.classvi, c.rho_lock, kappa, c.slips, c.slips_inst, c.drift, mean(P), c.fD, c.r);
end
