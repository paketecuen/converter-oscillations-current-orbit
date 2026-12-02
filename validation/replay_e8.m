function replay_e8()
% Repeat the E8 synthetic B controls and the eight-point figure sweep with the
% unchanged MATLAB helpers; independent algebra and scoring are checked in Python.
here = fileparts(mfilename('fullpath')); paper = fileparts(here);
e8 = fullfile(paper, 'experiments', 'e8');
addpath(fullfile(paper, 'experiments', 'e2')); addpath(e8);
opt = e2_opts(); fs = 1e4; T = readtable(fullfile(e8, 'E8_B.csv'), 'TextType', 'char', 'VariableNamingRule', 'preserve');
cases = unique(T.case, 'stable'); errors = [];
for k = 1:numel(cases)
    name = cases{k}; G = struct('type', 'weak', 'scr', Inf, 'pf', 0, 'conv', '', 'vdist', true);
    if startsWith(name, 'B2')
        tok = regexp(name, 'B2 grid-(AM|PM) conv=(.*)', 'tokens', 'once');
        kind = tok{1}; G.type = 'imposed'; G.conv = tok{2}; G.pf = 30; fm = 21; seed = 41;
    else
        tok = regexp(name, 'B (AM|PM) fm=([\d.]+) SCR=([\d.]+)', 'tokens', 'once');
        if isempty(tok)
            tok = regexp(name, 'B none SCR=([\d.]+)', 'tokens', 'once');
            kind = 'none'; fm = 21; G.scr = str2double(tok{1});
        else
            kind = tok{1}; fm = str2double(tok{2}); G.scr = str2double(tok{3});
        end
        seed = 31;
    end
    [z,w,t] = e8_synth(fs,3,50,0,kind,.1,fm,true,50,seed,G);
    values = {geo_v5(z,w,t,opt), geo_pvec(z,w,t,opt), geo_power(z,w,t,opt,'V'), geo_power(z,w,t,opt,'M'), geo_power(z,w,t,opt,'Y')};
    methods = {'geo_v5','pvec','vfc','pow','adm'};
    for m = 1:numel(methods)
        idx = find(strcmp(T.case,name) & strcmp(T.method,methods{m})); c = values{m};
        assert(strcmp(c.class,T.class{idx}), 'E8 class changed');
        er = [abs(c.defect-T.defect(idx)), abs(c.psi-T.psi(idx)), abs(c.eps-T.eps(idx))];
        assert(max(er) < 1e-8, 'E8 B numeric mismatch'); errors(end+1,:) = er; %#ok<AGROW>
    end
end
fprintf('E8 B replay: %d cases x 5 readings match. Max errors: %.3g %.3g %.3g\n',numel(cases),max(errors));
% Regenerate all eight plotted grid strengths, not only the three in E8_B.csv.
scrs = [20 10 6 4 3 2 1.5 1.2]; rows = [];
for scr = scrs
    G = struct('type','weak','scr',scr,'pf',0,'conv','','vdist',true); row = 1/scr;
    for kind = {'AM','PM'}
        [z,w,t] = e8_synth(fs,3,50,0,kind{1},.1,21,true,50,31,G);
        a = geo_v5(z,w,t,opt); b = geo_pvec(z,w,t,opt); c = geo_power(z,w,t,opt,'V');
        d = geo_power(z,w,t,opt,'M'); e = geo_power(z,w,t,opt,'Y');
        row = [row a.psi b.psi c.psi d.psi e.psi]; %#ok<AGROW>
    end
    rows(end+1,:) = row; %#ok<AGROW>
end
fid = fopen(fullfile(paper,'figs','data','figS5_weakgrid.dat'),'w');
fprintf(fid,'X am_i am_p am_V am_M am_Y pm_i pm_p pm_V pm_M pm_Y\n');
fprintf(fid,[repmat('%.12g ',1,10) '%.12g\n'],rows.'); fclose(fid);
fprintf('Weak-grid figure: eight strengths regenerated from e8_synth.\n');
% Repeat the six raw-record diagnostic windows at the implemented clock.
% check_e8_rhop reads six E3 records from the folder used by the capture scripts.
wd = fullfile(getenv('HOME'), 'Documents', 'MATLAB', 'vsc_lib_work');
if exist(fullfile(wd, 'e3c_cont_wn200.mat'), 'file')
    fprintf('\nSix raw-record diagnostics:\n'); check_e8_rhop();
else
    fprintf('\nSix raw-record diagnostics skipped: records not found in %s\n', wd);
end
save(fullfile(here,'replay_e8.mat'),'errors','rows');
fprintf('\nE8 replay PASSED. Frozen MATLAB sources unchanged.\n');
end
