function cl = e2_decide(slips, defect, flr, fD, psi, ep, valid, opt)
%E2_DECIDE  Shared decision layer (same thresholds for the geometric pipeline and every comparator).
if slips >= 1, cl = 'LOSS-OF-SYNC'; return; end   % v5.1: slips come from the one-period mean complex power (see geo_v5)
if ~valid, cl = 'INVALID-CLOCK'; return; end
if defect <= max(3*flr, opt.abs_floor)
  cl = 'STABLE';
elseif ~isnan(fD) && fD > opt.f_res
  cl = 'RESONANCE';
elseif ep >= opt.eps_indet
  cl = 'MOD-INDET';
elseif psi >= opt.psi_T
  cl = 'MOD-T';
elseif psi <= opt.psi_N
  cl = 'MOD-N';
else
  cl = 'MOD-MIXED';
end
end
