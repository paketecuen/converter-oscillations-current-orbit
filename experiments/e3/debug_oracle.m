% Debug the ideal-angle oracle: apply the surgery step by step and simulate 0.4 s; print what the model does.
assignin('base','fn',50); assignin('base','Sn',1e6); assignin('base','Pn',1e6); assignin('base','Udcn',1500); assignin('base','Ts',20e-6);
repo=fullfile(getenv('HOME'),'Documents','MATLAB','VSC_Lib','R2021a'); addpath(genpath(fullfile(repo,'Library')));
exdir=fullfile(repo,'Examples','2-Level','GFL','L-filter'); addpath(exdir); cd(exdir);
mdl='GFL_test'; if bdIsLoaded(mdl), bdclose(mdl); end; load_system(fullfile(exdir,[mdl '.slx']));
vsc=find_system(mdl,'SearchDepth',1,'MaskType','VSC'); vsc=vsc{1};
br=find_system(mdl,'LookUnderMasks','all','MaskType','Three-Phase Series RLC Branch'); br=br{1};
bs0=find_system(mdl,'SearchDepth',1,'BlockType','BusSelector'); bs0=bs0{1};
src=get_param(get_param(get_param(bs0,'PortHandles').Inport(1),'Line'),'SrcPortHandle');
mybs=add_block('simulink/Signal Routing/Bus Selector',[mdl '/E3BS'],'OutputSignals','Vm.abc_pu,Ig.abc_pu,P,Q,f');
mp=get_param(mybs,'PortHandles'); add_line(mdl,src,mp.Inport(1),'autorouting','on'); vars={'VM','IG','PP','QQ','FF'};
for j=1:5, tw=add_block('simulink/Sinks/To Workspace',[mdl '/e3tw_' vars{j}],'VariableName',vars{j},'SaveFormat','Timeseries','SampleTime','-1'); add_line(mdl,mp.Outport(j),get_param(tw,'PortHandles').Inport(1),'autorouting','on'); end
set_param(mdl,'ReturnWorkspaceOutputs','on','StopTime','0.4'); set_param(br,'Inductance','0.5e-3'); set_param(vsc,'wn_PLL','240');
stops=find_system(mdl,'LookUnderMasks','all','FollowLinks','on','BlockType','Stop'); fprintf('Stop blocks: %d\n',numel(stops)); for k=1:numel(stops), fprintf('  %s\n',strrep(stops{k},newline,' ')); end
function rep(out,tag)
  try, t=out.PP.Time; P=squeeze(out.PP.Data); F=squeeze(out.FF.Data); IG=squeeze(out.IG.Data); if size(IG,1)~=numel(t), IG=IG.'; end
    fprintf('%-28s samples=%d tend=%.3f | P(end)=%.3f f(end)=%.3f |Ig|max=%.2f\n',tag,numel(t),t(end),P(end),F(end),max(abs(IG(:))));
  catch ME, fprintf('%-28s report failed: %s\n',tag,ME.message); end
end
out=sim(mdl); rep(out,'baseline (no surgery)');
set_param(vsc,'LinkStatus','none'); pll=[vsc '/Control loops/PLL']; try, set_param([vsc '/Control loops'],'LinkStatus','none'); catch, end; try, set_param(pll,'LinkStatus','none'); catch, end
pic=find_system(pll,'LookUnderMasks','all','FollowLinks','on','SearchDepth',1,'BlockType','SubSystem','Name','PI PLL controller'); pic=pic{1};
thetaOut=find_system(pll,'LookUnderMasks','all','FollowLinks','on','SearchDepth',1,'BlockType','Outport','Name','Theta_rad'); thetaOut=thetaOut{1};
trig=find_system(pll,'LookUnderMasks','all','FollowLinks','on','SearchDepth',1,'BlockType','Trigonometry');
inp=find_system(pll,'LookUnderMasks','all','FollowLinks','on','SearchDepth',1,'BlockType','Inport','Name','abc_pu'); inp=inp{1};
ph=get_param(pic,'PortHandles'); thetaPort=[];
for p=ph.Outport, ln=get_param(p,'Line'); if ln<=0, continue; end; dst=get_param(ln,'DstBlockHandle'); if any(dst==get_param(thetaOut,'Handle')), thetaPort=p; delete_line(ln); end; end
tb=add_block('simulink/Sinks/Terminator',[pll '/IdealTerm1']); add_line(pll,thetaPort,get_param(tb,'PortHandles').Inport(1),'autorouting','on');
gK=add_block('simulink/Math Operations/Gain',[pll '/IdealClarke'],'Gain','sqrt(2/3)*[1 -1/2 -1/2; 0 sqrt(3)/2 -sqrt(3)/2]','Multiplication','Matrix(K*u)');
dm=add_block('simulink/Signal Routing/Demux',[pll '/IdealDemux'],'Outputs','2');
at=add_block('simulink/Math Operations/Trigonometric Function',[pll '/IdealAtan2'],'Operator','atan2');
bias=add_block('simulink/Math Operations/Bias',[pll '/IdealOffset'],'Bias','0');
hi=get_param(inp,'PortHandles'); hK=get_param(gK,'PortHandles'); hD=get_param(dm,'PortHandles'); hA=get_param(at,'PortHandles'); hB=get_param(bias,'PortHandles');
add_line(pll,hi.Outport(1),hK.Inport(1),'autorouting','on'); add_line(pll,hK.Outport(1),hD.Inport(1),'autorouting','on');
add_line(pll,hD.Outport(2),hA.Inport(1),'autorouting','on'); add_line(pll,hD.Outport(1),hA.Inport(2),'autorouting','on');
add_line(pll,hA.Outport(1),hB.Inport(1),'autorouting','on'); add_line(pll,hB.Outport(1),get_param(thetaOut,'PortHandles').Inport(1),'autorouting','on');
for k=1:numel(trig), ht=get_param(trig{k},'PortHandles'); if get_param(ht.Inport(1),'Line')<=0, add_line(pll,hB.Outport(1),ht.Inport(1),'autorouting','on'); end; end
% what is the Inport abc_pu dimension? print its line's signal dims after compile
for off=[0 pi/2 -pi/2 pi]
  set_param(bias,'Bias',num2str(off,'%.15g'));
  try, out=sim(mdl); rep(out,sprintf('angle only, offset %+.2f',off)); catch ME, fprintf('angle only, offset %+.2f: SIM ERROR %s\n',off,ME.message); end
end
bdclose(mdl);
