addpath(pwd); wd = fullfile(getenv('HOME'),'Documents','MATLAB','vsc_lib_work'); fs = 1e4; dt = 1/fs; Cab = sqrt(2/3)*[1 -1/2 -1/2; 0 sqrt(3)/2 -sqrt(3)/2];
E = load(fullfile(wd,'e1b_cases.mat')); R = E.R; r = R(strcmp({R.name},'N5k')); t = r.tI(:); IG = r.IG; if size(IG,2)~=3, IG = IG.'; end
tu = (t(1):1/fs:t(end)).'; IGu = interp1(t, IG, tu, 'linear'); ab = (Cab*IGu.').'; z0 = ab(:,1)+1i*ab(:,2); m = tu >= tu(1)+2 & tu < tu(1)+3.5; z0 = z0(m); t0 = tu(m);
edges = [0 100 300 600 1200 5000];
for fb = [Inf 1200]
  z = z0; t = t0; opt = e2_opts(struct('f_band', fb));
  if isfinite(fb)
    N = 2*round(4/(fb*dt)); b = fir1(N, fb*2*dt); gd = N/2; zf = filter(b,1,z); z = zf(N+1:end); t = t(gd+1:end-gd);
    fprintf('FIR order %d, gd %d, numel z %d, numel t %d, max|b| %.3f, sum b %.4f\n', N, gd, numel(z), numel(t), max(abs(b)), sum(b));
  end
  Tl = e2_localperiod(z, t, 0.25, [35 65], 0.05); zp = interp1(t, z, t - Tl, 'spline', NaN); okc = ~isnan(zp); D = z - zp;
  Tm = median(Tl); del = max(2*dt, Tm/40); Tg = interp1(t, z, t+del, 'spline', NaN) - interp1(t, z, t-del, 'spline', NaN); Tg = Tg./max(abs(Tg), eps);
  dd = D.*conj(Tg); mm = okc & ~isnan(dd); dd = dd(mm); dd = dd - mean(dd);
  n = numel(dd); w = 0.5-0.5*cos(2*pi*(0:n-1)'/(n-1)); X = abs(fft(dd.*w)).^2; fr = (0:n-1)'/(n*dt); fr(fr>fs/2) = fr(fr>fs/2)-fs; fa = abs(fr);
  frac = zeros(1,numel(edges)-1); for j = 1:numel(edges)-1, frac(j) = sum(X(fa>=edges(j)&fa<edges(j+1)))/sum(X); end
  Xd = abs(fft((D(okc)-mean(D(okc))).*(0.5-0.5*cos(2*pi*(0:nnz(okc)-1)'/(nnz(okc)-1))))).^2; nn = nnz(okc); frd = (0:nn-1)'/(nn*dt); frd(frd>fs/2) = frd(frd>fs/2)-fs; fad = abs(frd);
  fracD = zeros(1,numel(edges)-1); for j = 1:numel(edges)-1, fracD(j) = sum(Xd(fad>=edges(j)&fad<edges(j+1)))/sum(Xd); end
  c = geo_v5(z0, [], t0, opt);
  fprintf('f_band %5s: T %.4f ms | dd bands %s | D bands %s | medfreq(dd) %.1f | geo fD %.1f defect %.4f class %s | Tg NaN %d\n', num2str(fb), 1e3*Tm, sprintf('%.2f ',frac), sprintf('%.2f ',fracD), e2_medfreq(dd, dt), c.fD, c.defect, c.class, nnz(isnan(Tg)));
end
