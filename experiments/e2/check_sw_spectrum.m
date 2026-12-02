addpath(pwd); wd = fullfile(getenv('HOME'),'Documents','MATLAB','vsc_lib_work'); Cab = sqrt(2/3)*[1 -1/2 -1/2; 0 sqrt(3)/2 -sqrt(3)/2];
for nm = {'e5c_gfl_swd_sync_stabL03','e5c_gfl_swd_sync_stable','e5c_gfl_swd_sync_showcase','e5c_gfl_avg_Ts5_showcase'}
  f = fullfile(wd,[nm{1} '.mat']); if ~exist(f,'file'), continue; end
  S = load(f); t = S.raw50k.t(:); IG = S.raw50k.IG; ab = (Cab*IG.').'; z = ab(:,1)+1i*ab(:,2); m = t >= t(1)+1.5 & t < t(1)+4.5; z = z(m); t = t(m); dt = median(diff(t)); fs = 1/dt;
  n = numel(z); w = 0.5-0.5*cos(2*pi*(0:n-1)'/(n-1)); X = abs(fft((z-mean(z)).*w)); fr = (0:n-1)'/(n*dt); fr(fr>fs/2) = fr(fr>fs/2)-fs;
  sub = abs(fr) < 500; Xs = X(sub); fsub = fr(sub); [pk, ix] = findpeaks(Xs, 'SortStr','descend','NPeaks',8); A1 = max(X);
  fprintf('%-24s lines <500 Hz (f:rel): ', nm{1}(5:end)); for k = 1:numel(pk), fprintf('%+.1f:%.3f ', fsub(ix(k)), pk(k)/A1); end
  P = S.raw50k.PP(m); P = P - mean(P); XP = abs(fft(P.*w)).^2;
  fprintf('| ripple >1500 Hz: %.4f of current energy | P std %.3f, P energy >500 Hz %.2f, 10-100 Hz %.2f\n', sum(X(abs(fr)>1500).^2)/sum(X.^2), std(S.raw50k.PP(m)), sum(XP(abs(fr)>500))/sum(XP), sum(XP(abs(fr)>10 & abs(fr)<100))/sum(XP));
end
