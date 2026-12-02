addpath(pwd);
fs = 1e4; t = (0:1/fs:3).'; th = 2*pi*50*t; ph = 0.28*cos(2*pi*21*t);
z = exp(1i*(th+ph)) + 0.05*exp(-1i*5*th) + 0.03*exp(1i*7*th) + 0.02*exp(-1i*th); rng(1); z = z + 10^(-50/20)*(randn(size(t))+1i*randn(size(t)))/sqrt(2);
c = cmp_mpencil(z, t, 50, e2_opts());
fprintf('PM 0.28 @21 Hz distorted: class=%s  %s\n', c.class, c.note);
m = sortrows(c.modes, 1); fprintf('   f(Hz)   sigma(1/s)   |R|\n'); fprintf('%8.2f %10.3f %8.4f\n', m.');
% GDSC flatness on a pure tone + distortion (must be constant magnitude)
g = cmp_gdsc(z.*0 + exp(1i*th) + 0.05*exp(-1i*5*th) + 0.03*exp(1i*7*th) + 0.02*exp(-1i*th), t, 1/50, e2_opts());
fprintf('GDSC pure tone + distortion: class=%s defect=%.2e P=%.3f\n', g.class, g.defect, g.P);
g = cmp_gdsc(z, t, 1/50, e2_opts()); fprintf('GDSC PM 0.28: class=%s defect=%.4f P=%.3f psi=%.1f\n', g.class, g.defect, g.P, g.psi);
