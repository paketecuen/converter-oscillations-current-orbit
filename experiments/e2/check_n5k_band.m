% Where does the energy of the cycle difference D live for the averaged GFM_CC records (stable, N5k, N8k) and for the
% switched ones? Energy fractions of D by band (unfiltered, 10 kS/s) and the energy-median fD for f_band = Inf, 1200, 1500, 2000.
addpath(pwd); wd = fullfile(getenv('HOME'),'Documents','MATLAB','vsc_lib_work'); fs = 1e4; Cab = sqrt(2/3)*[1 -1/2 -1/2; 0 sqrt(3)/2 -sqrt(3)/2];
E = load(fullfile(wd,'e1b_cases.mat')); R = E.R;
recs = {};
for nm = {'stable','N5k','N8k'}
  r = R(strcmp({R.name}, nm{1})); t = r.tI(:); IG = r.IG; if size(IG,2)~=3, IG = IG.'; end
  tu = (t(1):1/fs:t(end)).'; IGu = interp1(t, IG, tu, 'linear'); ab = (Cab*IGu.').'; z = ab(:,1)+1i*ab(:,2);
  m = tu >= tu(1)+2 & tu < tu(1)+3.5; recs(end+1,:) = {['avg_' nm{1}], z(m), tu(m)}; %#ok<AGROW>
end
for nm = {'e5c_gfmcc_N5k_sync','e5c_gfmcc_N8k_sync','e5c_gfmcc_stable_async','e5c_gfl_swd_sync_stable'}
  f = fullfile(wd, [nm{1} '.mat']); if ~exist(f,'file'), continue; end
  S = load(f); t = S.t(:); IG = S.IG; ab = (Cab*IG.').'; z = ab(:,1)+1i*ab(:,2); m = t >= t(1)+1.5 & t < t(1)+3; recs(end+1,:) = {nm{1}(5:end), z(m), t(m)}; %#ok<AGROW>
end
edges = [0 100 300 600 1200 1500 2000 5000];
fprintf('%-24s | energy fraction of D (unfiltered) by band (Hz): %s | fD for f_band = Inf / 1200 / 1500 / 2000\n', 'record', mat2str(edges));
for k = 1:size(recs,1)
  z = recs{k,2}; t = recs{k,3}; dt = 1/fs;
  Tl = e2_localperiod(z, t, 0.25, [35 65], 0.05); zp = interp1(t, z, t - Tl, 'spline', NaN); ok = ~isnan(zp); D = z(ok) - zp(ok); D = D - mean(D);
  n = numel(D); w = 0.5-0.5*cos(2*pi*(0:n-1)'/(n-1)); X = abs(fft(D.*w)).^2; fr = (0:n-1)'/(n*dt); fr(fr>fs/2) = fr(fr>fs/2)-fs; fa = abs(fr);
  frac = zeros(1, numel(edges)-1); for j = 1:numel(edges)-1, frac(j) = sum(X(fa>=edges(j) & fa<edges(j+1)))/sum(X); end
  fDs = zeros(1,4); fb = [Inf 1200 1500 2000];
  for j = 1:4
    opt = e2_opts(struct('f_band', fb(j))); c = geo_v5(z, [], t, opt); fDs(j) = c.fD;
  end
  fprintf('%-24s | %s | %6.0f %6.0f %6.0f %6.0f  (def %.4f)\n', recs{k,1}, sprintf('%5.2f ', frac), fDs, c.defect);
end
