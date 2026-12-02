function smoke_e8()
here = fileparts(mfilename('fullpath')); addpath(here); opt = e2_opts(); fs = 1e4; t = (0:1/fs:3).';
th = 2*pi*50*t; rng(1);
% stiff AM 21 Hz d=0.1 with distortion and 50 dB noise
z = (1 + 0.1*cos(2*pi*21*t)).*exp(1i*th) + 0.05*exp(-1i*5*th) + 0.03*exp(1i*7*th) + 0.02*exp(-1i*th) + 10^(-50/20)*(randn(size(t)) + 1i*randn(size(t)))/sqrt(2);
w = exp(1i*th) + 0.015*exp(-1i*5*th) + 0.01*exp(1i*7*th) + 0.025*exp(-1i*th) + 10^(-50/20)*(randn(size(t)) + 1i*randn(size(t)))/sqrt(2);
tic; c = geo_v5(z, w, t, opt); fprintf('geo_v5: %.2f s  class %s (vi %s) P %+.3f psi %.1f eps %.2f defect %.4f floor %.4f fD %.1f\n', toc, c.class, c.classvi, c.P, c.psi, c.eps, c.defect, c.floor, c.fD);
tic; m = geo_power(z, w, t, opt, 'M'); fprintf('pow   : %.2f s  class %s P %+.3f psi %.1f eps %.2f defect %.4f floor %.4f fD %.1f psi_pq %.1f q/p %.2f rhoM %.3f slips %d | u: psi %.1f def %.4f | i: psi %.1f def %.4f | ident %.1e clock %s\n', toc, m.class, m.P, m.psi, m.eps, m.defect, m.floor, m.fD, m.psi_pq, m.q_over_p, m.rho_M, m.slips, m.psi_u, m.defect_u, m.psi_i, m.defect_i, m.ident_err, m.clock_reason);
tic; y = geo_power(z, w, t, opt, 'Y'); fprintf('adm   : %.2f s  class %s P %+.3f psi %.1f eps %.2f defect %.4f floor %.4f fD %.1f ident %.1e\n', toc, y.class, y.P, y.psi, y.eps, y.defect, y.floor, y.fD, y.ident_err);
q = cmp_pq(z, w, t, opt); fprintf('pq_raw: class %s defect %.4f floor %.4f q/p %.2f\n', q.class, q.defect, q.floor, q.q_over_p);
% slip 1 Hz
z2 = exp(1i*(th + 2*pi*1.0*t)) + 10^(-50/20)*(randn(size(t)) + 1i*randn(size(t)))/sqrt(2);
c = geo_v5(z2, w, t, opt); m = geo_power(z2, w, t, opt, 'M');
fprintf('slip 1 Hz: geo_v5 %s (lost %d slips %d rho_lock %.3f) | pow %s (slips %d rhoM %.3f defect %.4f psi %.1f)\n', c.class, c.lost, c.slips, c.rho_lock, m.class, m.slips, m.rho_M, m.defect, m.psi);
% torus record window
wd = fullfile(getenv('HOME'), 'Documents', 'MATLAB', 'vsc_lib_work'); Cab = sqrt(2/3)*[1 -1/2 -1/2; 0 sqrt(3)/2 -sqrt(3)/2];
G2 = load(fullfile(wd, 'gfl_sustained_v2.mat')); tu = G2.t_IG(:); ab = (Cab*G2.IG.').'; z = ab(:,1) + 1i*ab(:,2); abv = (Cab*G2.VM.').'; w = abv(:,1) + 1i*abv(:,2);
fprintf('torus: dt %.2e, N %d, |z| rms %.3f |w| rms %.3f\n', median(diff(tu)), numel(tu), rms(abs(z)), rms(abs(w)));
msk = tu >= 5 & tu < 6.5; c = geo_v5(z(msk), w(msk), tu(msk), opt); m = geo_power(z(msk), w(msk), tu(msk), opt, 'M'); y = geo_power(z(msk), w(msk), tu(msk), opt, 'Y');
fprintf('torus window: geo_v5 %s psi %.1f eps %.2f | vi %s psi %.1f | pow %s psi %.1f eps %.2f psi_pq %.1f q/p %.2f rhoM %.3f tau2 %.1f th2 %.0f r2 %.3f | u psi %.1f def %.4f | i(vclock) psi %.1f def %.4f | adm %s psi %.1f | ident %.1e\n', ...
  c.class, c.psi, c.eps, c.classvi, c.psivi, m.class, m.psi, m.eps, m.psi_pq, m.q_over_p, m.rho_M, m.tau2, m.th2, m.r2, m.psi_u, m.defect_u, m.psi_i, m.defect_i, y.class, y.psi, m.ident_err);
end
