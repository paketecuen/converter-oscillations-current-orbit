% Inspect GFL_test: mask knobs, PLL blocks, source parameters, landscape map
repo=fullfile(getenv('HOME'),'Documents','MATLAB','VSC_Lib','R2021a'); addpath(genpath(fullfile(repo,'Library')));
exdir=fullfile(repo,'Examples','2-Level','GFL','L-filter'); addpath(exdir); cd(exdir);
wd=fullfile(getenv('HOME'),'Documents','MATLAB','vsc_lib_work');
fn=50; Sn=1e6; Pn=1e6; Udcn=1500; Ts=20e-6;
mdl='GFL_test'; load_system(fullfile(exdir,[mdl '.slx']));
L=load(fullfile(wd,'gfl_landscape.mat')); fprintf('LANDSCAPE rows Lg(mH)=%s cols wnPLL=%s\n',mat2str(L.Lgs*1e3),mat2str(L.wps)); disp(L.M);
vsc=find_system(mdl,'SearchDepth',1,'MaskType','VSC'); vsc=vsc{1};
mn=get_param(vsc,'MaskNames'); mv=get_param(vsc,'MaskValues'); mp=get_param(vsc,'MaskPrompts');
fprintf('\n=== VSC mask (%s) ===\n',vsc); for k=1:numel(mn), fprintf('  %-14s = %-24s  %s\n',mn{k},mv{k},mp{k}); end
src=find_system(mdl,'LookUnderMasks','all','MaskType','Three-Phase Source'); fprintf('\n=== sources ===\n'); for k=1:numel(src), fprintf('  %s\n',src{k}); mn2=get_param(src{k},'MaskNames'); mv2=get_param(src{k},'MaskValues'); for j=1:numel(mn2), fprintf('     %-18s = %s\n',mn2{j},mv2{j}); end; end
br=find_system(mdl,'LookUnderMasks','all','MaskType','Three-Phase Series RLC Branch'); fprintf('\n=== RLC branches ===\n'); for k=1:numel(br), fprintf('  %s  L=%s R=%s\n',br{k},get_param(br{k},'Inductance'),get_param(br{k},'Resistance')); end
pll=find_system(mdl,'LookUnderMasks','all','FollowLinks','on','Regexp','on','Name','(?i)pll'); fprintf('\n=== blocks named *PLL* ===\n'); for k=1:numel(pll), fprintf('  %s  [%s]\n',pll{k},get_param(pll{k},'BlockType')); end
% signals in the output bus
bs0=find_system(mdl,'SearchDepth',1,'BlockType','BusSelector'); bs0=bs0{1}; fprintf('\n=== bus selector %s  OutputSignals=%s\n',bs0,get_param(bs0,'OutputSignals'));
ph=get_param(bs0,'PortHandles'); ln=get_param(ph.Inport(1),'Line'); srcb=get_param(ln,'SrcBlockHandle'); fprintf('bus source block: %s\n',getfullname(srcb));
try, sig=get_param(ph.Inport(1),'SignalHierarchy'); disp(sig); catch, end
% top-level blocks
tops=find_system(mdl,'SearchDepth',1); fprintf('\n=== top level ===\n'); for k=1:numel(tops), fprintf('  %s [%s]\n',tops{k},get_param(tops{k},'BlockType')); end
% inside VSC mask: subsystems one level down
sub=find_system(vsc,'LookUnderMasks','all','FollowLinks','on','SearchDepth',1,'BlockType','SubSystem'); fprintf('\n=== VSC subsystems ===\n'); for k=1:numel(sub), fprintf('  %s\n',sub{k}); end
