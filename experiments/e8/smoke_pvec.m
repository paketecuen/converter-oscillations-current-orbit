function smoke_pvec()
here = fileparts(mfilename('fullpath')); addpath(here); opt = e2_opts(); fs = 1e4;
G = struct('type', 'stiff', 'scr', Inf, 'pf', 0, 'conv', '', 'vdist', true);
for kind = {'none', 'AM', 'PM'}
  [z, w, t] = e8_synth(fs, 3, 50, 0, kind{1}, 0.1, 21, true, 50, 1, G); tic; p = geo_pvec(z, w, t, opt);
  fprintf('stiff %-4s: %.2f s class %-10s P %+.3f psi %5.1f eps %.2f defect %.4f (plane %.4f, n %.4f) floor %.4f fD %6.1f share_n %.2f rho_p %.3f swing %.3f Pmean %.3f rplane %.3f T %.5f ident %.1e clock %s\n', kind{1}, toc, p.class, p.P, p.psi, p.eps, p.defect, p.defect_plane, p.defect_n, p.floor, p.fD, p.share_n, p.rho_p, p.Pbar_swing, p.p_mean, p.r_plane, p.T, p.ident_err, p.clock_reason);
end
G9 = G; G9.pf = 60;
for kind = {'AM', 'PM'}
  [z, w, t] = e8_synth(fs, 3, 50, 0, kind{1}, 0.1, 21, true, 50, 11, G9); p = geo_pvec(z, w, t, opt);
  fprintf('pf60  %-4s: class %-10s P %+.3f psi %5.1f eps %.2f defect %.4f share_n %.2f rho_p %.3f Pmean %.3f\n', kind{1}, p.class, p.P, p.psi, p.eps, p.defect, p.share_n, p.rho_p, p.p_mean);
end
t = (0:1/fs:3).'; rng(13); nz = 1e-3*(randn(size(t)) + 1i*randn(size(t)))/sqrt(2); th = 2*pi*50*t;
for df = [1.0 0.5]
  z = exp(1i*(th + 2*pi*df*t)) + nz; w = exp(1i*th); p = geo_pvec(z, w, t, opt);
  fprintf('slip %.1f Hz: class %-12s defect %.4f psi %.1f share_n %.2f rho_p %.3f swing %.3f crosses %d Pmean %.3f clock %s\n', df, p.class, p.defect, p.psi, p.share_n, p.rho_p, p.Pbar_swing, p.crosses, p.p_mean, p.clock_reason);
end
z = exp(1i*th) + 0.03*exp(1i*2*pi*1007*t) + nz; w = exp(1i*th); p = geo_pvec(z, w, t, opt);
fprintf('res 1007: class %-12s defect %.4f fD %.1f share_n %.2f rho_p %.3f\n', p.class, p.defect, p.fD, p.share_n, p.rho_p);
wd = fullfile(getenv('HOME'), 'Documents', 'MATLAB', 'vsc_lib_work'); Cab = sqrt(2/3)*[1 -1/2 -1/2; 0 sqrt(3)/2 -sqrt(3)/2];
G2 = load(fullfile(wd, 'gfl_sustained_v2.mat')); tI = G2.t_IG(:); tu = (tI(1):1/fs:tI(end)).'; IG = interp1(tI, G2.IG, tu); VM = interp1(G2.t_VM(:), G2.VM, tu);
ab = (Cab*IG.').'; z = ab(:,1) + 1i*ab(:,2); abv = (Cab*VM.').'; w = abv(:,1) + 1i*abv(:,2); m = tu >= 5 & tu < 6.5;
p = geo_pvec(z(m), w(m), tu(m), opt); c = geo_v5(z(m), w(m), tu(m), opt);
fprintf('torus: geo_v5 %s psi %.1f | pvec %s P %+.3f psi %.1f eps %.2f defect %.4f share_n %.2f rho_p %.3f swing %.3f Pmean %.3f T %.5f tau2 %.1f th2 %.0f r2 %.3f ident %.1e clock %s\n', c.class, c.psi, p.class, p.P, p.psi, p.eps, p.defect, p.share_n, p.rho_p, p.Pbar_swing, p.p_mean, p.T, p.tau2, p.th2, p.r2, p.ident_err, p.clock_reason);
S = load(fullfile(wd, 'e6c_gfml_E_A_SCR0.55.mat')); tu = S.t(:); IG = S.IG; VM = S.VM; ab = (Cab*IG.').'; z = ab(:,1) + 1i*ab(:,2); abv = (Cab*VM.').'; w = abv(:,1) + 1i*abv(:,2);
for ws = [1.0 3.0 4.5]
  m = tu >= ws & tu < ws + 1.5; p = geo_pvec(z(m), w(m), tu(m), opt); c = geo_v5(z(m), w(m), tu(m), opt);
  fprintf('pole slip t=%.1f: geo_v5 %-12s (lost %d) | pvec %-12s defect %.4f psi %.1f share_n %.2f rho_p %.3f swing %.3f crosses %d Pmean %.3f rplane %.3f\n', ws, c.class, c.lost, p.class, p.defect, p.psi, p.share_n, p.rho_p, p.Pbar_swing, p.crosses, p.p_mean, p.r_plane);
end
end
