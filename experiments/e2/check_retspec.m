addpath(pwd); fs = 1e4; t = (0:1/fs:1.5).'; th = 2*pi*50*t;
z = exp(1i*(th + 0.28*cos(2*pi*21*t))).*(1 + 0.1*cos(2*pi*21*t)) + 0.05*exp(-1i*5*th) + 0.03*exp(1i*7*th); rng(3); z = z + 1e-3*(randn(size(t)) + 1i*randn(size(t)));
tic; rr_new = e2_retspec(z, t, [25 120]); tn = toc;
taus = rr_new.taus; r_old = nan(size(taus)); th_old = r_old; tic;
for k = 1:numel(taus), zi = interp1(t, z, t + taus(k), 'linear', NaN); ok = ~isnan(zi); C = sum(zi(ok).*conj(z(ok))); Ea = sum(abs(zi(ok)).^2); Eb = sum(abs(z(ok)).^2); r_old(k) = sqrt(max(Ea + Eb - 2*abs(C), 0)/Eb); th_old(k) = angle(C)*180/pi; end
to = toc;
fprintf('max |r_new - r_old| = %.2e, max |th diff| = %.2e deg, argmin same: %d, time new %.3f s vs old %.3f s\n', max(abs(rr_new.r - r_old)), max(abs(angle(exp(1i*(rr_new.th - th_old)*pi/180))))*180/pi, isequal(find(rr_new.r == min(rr_new.r), 1), find(r_old == min(r_old), 1)), tn, to);
