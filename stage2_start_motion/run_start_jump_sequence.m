function result=run_start_jump_sequence(p,cfg,folder)
% Sequential optimization. Every jump completes broad then narrow before the next.
result=[]; target=cfg.target; jumps=cell(cfg.jumpCount,1); timeOffset=0; footOffset=0;
initial=struct('x',0,'z',cfg.initialLegLength,'vx',0,'vz',0,'forceZ',p.m*p.g);
backward=isfield(cfg,'deriveInitialHeight') && cfg.deriveInitialHeight;
order=1:cfg.jumpCount;
if backward, order=cfg.jumpCount:-1:1; end
try
 improved=isfield(cfg,'improvedStartGeneration') && cfg.improvedStartGeneration;
 tab=build_exact_geometry_cache(p,improved);
 if improved, tab.startGeometry=build_toe_angle_start_table(p); end
 if isfield(cfg,'automaticTiming') && cfg.automaticTiming
  % Intermediate landing height is determined by the following optimized
  % jump. Before that solution exists, use a conservative geometric ceiling.
  finalAngle=atan2(-target.xRelative,target.z);
  reachCeiling=p.L1+p.L2+p.L4-p.LB;
  fprintf('Timing preflight: shared duty %.4g..%.4g; stance bounds derived per jump\n',...
   cfg.duty(1:2));
  for preview=1:cfg.jumpCount
   vx0=target.vx*(preview-1)/cfg.jumpCount;
   vz0=target.vz; if preview==1, vz0=0; end
   vxTarget=target.vx*preview/cfg.jumpCount;
   if preview==cfg.jumpCount
    landingZ=target.z; heightKind='exact';
   else
    landingZ=reachCeiling*cos(finalAngle*preview/cfg.jumpCount);
    heightKind='geometric ceiling; refined before this jump';
   end
   timing=start_jump_timing_bounds(p,cfg,vx0,vz0,vxTarget,target.vz,landingZ);
   fprintf('  jump %d: vx %.5g -> %.5g, vz %.5g -> %.5g m/s; T >= %.5g s; ',...
    preview,vx0,vxTarget,vz0,target.vz,timing.minimumPeriod);
   fprintf('Tf <= %.5g s (%s); T_st %.5g..%.5g s; usable duty %.4g..%.4g\n',...
    timing.maximumFlight,heightKind,timing.stance(1:2),timing.dutyFeasible);
  end
 end
 if ~backward
  initialStatic=initial_start_equilibrium(p,tab,cfg);
  save(fullfile(folder,'initial_static.mat'),'initialStatic');
 end
 prepare_optimization_pool(cfg);
 warningGuard=onCleanup(@()optimization_warning_mode('restore',cfg)); %#ok<NASGU>
 optimization_warning_mode('disable',cfg);
 for step=order
  if backward
   initial.vx=target.vx*(step-1)/cfg.jumpCount;
   initial.vz=target.vz; initial.forceZ=0;
   if step==1, initial.vz=0; initial.forceZ=p.m*p.g; end
   initial.x=0; initial.z=cfg.r_ref; % Replaced analytically for every candidate.
  end
  stepCfg=cfg; stepCfg.jumpIndex=step; stepCfg.initialState=initial;
  if step>2 && isfield(stepCfg,'maximumTakeoffLegLength')
   stepCfg=rmfield(stepCfg,'maximumTakeoffLegLength');
  end
  stepCfg.target=start_jump_target(cfg,step);
  if backward
   stepCfg.initialLegAngle=atan2(-target.xRelative,target.z)*(step-1)/cfg.jumpCount;
   if step<cfg.jumpCount
    next=jumps{step+1}.final.body;
    stepCfg.target.z=next.z(1); stepCfg.target.xRelative=next.x(1);
    stepCfg.target.legLength=next.r0;
   end
  end
  stepCfg.minimumNecessaryTime=(abs(stepCfg.target.vx-initial.vx)/p.frictionCoefficient...
   -(target.vz-initial.vz))/p.g;
  if isfield(cfg,'automaticTiming') && cfg.automaticTiming
   timing=start_jump_timing_bounds(p,cfg,initial.vx,initial.vz,...
    stepCfg.target.vx,stepCfg.target.vz,stepCfg.target.z);
   stepCfg.stanceTime=timing.stance;
   stepCfg.lower(1)=timing.stance(1); stepCfg.upper(1)=timing.stance(2);
   stepCfg.initial(1)=timing.stance(3); stepCfg.initial(2)=timing.dutyInitial;
   stepCfg.maximumFlightTime=timing.maximumFlight;
   fprintf('Jump %d timing: vx %.5g -> %.5g, vz %.5g -> %.5g m/s; duty %.4g..%.4g; ',...
    step,initial.vx,stepCfg.target.vx,initial.vz,stepCfg.target.vz,cfg.duty(1:2));
   fprintf('T_st %.5g..%.5g s (initial %.5g); T >= %.5g s, Tf <= %.5g s; usable duty %.4g..%.4g\n',...
    timing.stance,timing.minimumPeriod,timing.maximumFlight,timing.dutyFeasible);
  end
  stepFolder=fullfile(folder,sprintf('jump_%03d',step));
  if ~isfolder(stepFolder), mkdir(stepFolder); end
  settingsPath=fullfile(stepFolder,'settings.mat');
  if isfile(settingsPath)
   existingSettings=load(settingsPath,'cfg');
   stepCfg.broadStarts=existingSettings.cfg.broadStarts;
   stepCfg.localStarts=existingSettings.cfg.localStarts;
  end
  if ~isfile(settingsPath) && isfield(stepCfg,'requestedBroadStarts')
   stepCfg.broadStarts=stepCfg.requestedBroadStarts;
  end
  if isfield(stepCfg,'requestedLocalStarts')
   stepCfg.localStarts=stepCfg.requestedLocalStarts;
  end
  if isfield(stepCfg,'finishBroadEarly') && ...
    ~isfile(fullfile(stepFolder,'checkpoints','broad_00001.mat'))
   stepCfg.finishBroadEarly=false;
  end
  savedStepCfg=stepCfg;
  if isfield(savedStepCfg,'finishBroadEarly'), savedStepCfg=rmfield(savedStepCfg,'finishBroadEarly'); end
  if isfield(savedStepCfg,'requestedBroadStarts'), savedStepCfg=rmfield(savedStepCfg,'requestedBroadStarts'); end
  if isfield(savedStepCfg,'requestedLocalStarts'), savedStepCfg=rmfield(savedStepCfg,'requestedLocalStarts'); end
  if isfile(settingsPath), savedStepCfg.localStarts=existingSettings.cfg.localStarts; end
  if isfile(settingsPath)
   saved=load(settingsPath,'cfg');
   if ~isequaln(saved.cfg,savedStepCfg)
    error('EFLM:ResumeSettings',...
     'Jump %d was saved with a different landing-pose schedule. Start a new stage2 run; its checkpoints cannot be reused.',step);
   end
  else
   value=struct('cfg',savedStepCfg,'p',p); atomic(settingsPath,value);
  end
  fprintf('Jump %d/%d: target vx=%.6g, vz=%.6g m/s, next leg angle=%.6g deg\n',...
   step,cfg.jumpCount,stepCfg.target.vx,target.vz,rad2deg(stepCfg.target.legAngle));
  if stepCfg.stanceTime(2)/stepCfg.duty(1)<stepCfg.minimumNecessaryTime
   error('EFLM:InfeasibleTiming','Jump %d requires T >= %.6g s; timing bounds are too short.',step,stepCfg.minimumNecessaryTime);
  end
  resultPath=fullfile(stepFolder,'result.mat');
  if isfile(resultPath)
   saved=load(resultPath,'result'); one=saved.result;
  else
   one=optimize_start_motion(p,tab,stepCfg,stepFolder);
   one.sequenceTimeOffset=timeOffset; one.sequenceFootOffset=footOffset;
   atomic(resultPath,struct('result',one));
  end
  % Output can be regenerated after interruption without rerunning optimization.
  if ~isfile(fullfile(stepFolder,'outputs_complete.mat'))
   export=one; export.final.body=rmfield(export.final.body,{'horizontalGRF','verticalGRF'});
   save_run_outputs(export,stepFolder);
   for axis={'x','z'}
    c=one.final.body.grf.(['c' axis{1}]);
    writetable(table((0:numel(c)-1)',c,'VariableNames',{'controlIndex','forceN'}),...
     fullfile(stepFolder,['grf_' axis{1} '_controls.csv']));
   end
   fid=fopen(fullfile(stepFolder,'report.txt'),'w');
   fprintf(fid,'Jump %d/%d\nStatus: %s\nTarget vx: %.12g\nTarget vz: %.12g\nWork: %.12g J\nMax violation: %.12g\n',...
    step,cfg.jumpCount,one.status,stepCfg.target.vx,target.vz,one.final.energy,one.final.maxViolation);
   startAngle=atan2(-one.final.body.x(1),one.final.body.z(1));
   fprintf(fid,'Start leg length: %.12g m; start leg angle: %.12g deg\n',...
    one.final.body.r0,rad2deg(startAngle));
   if backward
    fprintf(fid,'CoT: %.12g; leg-length penalty: %.12g; objective: %.12g; r_ref: %.12g m\n',...
     one.final.cot,one.final.legLengthPenalty,one.final.objective,cfg.r_ref);
   end
   fprintf(fid,'Landing target leg length: %.12g m; leg angle: %.12g deg\n',...
    stepCfg.target.legLength,rad2deg(stepCfg.target.legAngle));
   fprintf(fid,'Broad: %d starts, %d feasible; narrow: %d starts, %d feasible\n',...
    one.stageStats.broad.starts,one.stageStats.broad.feasibleStarts,...
    one.stageStats.narrow.starts,one.stageStats.narrow.feasibleStarts);
   fprintf(fid,'Landing residual [z vx vz]: %.12g %.12g %.12g\n',one.final.terminalResidual);
   fclose(fid);
   if cfg.video, render_cycle_dashboard_video(one,stepFolder); end
   atomic(fullfile(stepFolder,'outputs_complete.mat'),struct('complete',true));
  end
  if ~one.valid, error('EFLM:NoSolution','Jump %d is infeasible; subsequent jumps were not started.',step); end
  jumps{step}=one;
  b=one.final.body;
  timeOffset=timeOffset+b.T; footOffset=footOffset+b.landingFootX;
  % The optimized landing must meet this fixed pose within constraint tolerance.
  % Use its exact prescribed coordinates for the next stance; carry velocities.
  initial=struct('x',stepCfg.target.xRelative,'z',stepCfg.target.z,...
   'vx',b.flightVx(end),'vz',b.flightVz(end),'forceZ',0);
 end
 if backward
  % Assemble chronological offsets after reverse optimization has finished.
  timeOffset=0; footOffset=0;
  for step=1:cfg.jumpCount
   one=jumps{step}; one.sequenceTimeOffset=timeOffset; one.sequenceFootOffset=footOffset;
   timeOffset=timeOffset+one.final.body.T; footOffset=footOffset+one.final.body.landingFootX;
   jumps{step}=one;
   atomic(fullfile(folder,sprintf('jump_%03d',step),'result.mat'),struct('result',one));
  end
  initialStatic=jumps{1}.final.initialStatic;
  save(fullfile(folder,'initial_static.mat'),'initialStatic');
 end
 result=struct('settings',cfg,'parameters',p,'jumps',{jumps},'valid',true,...
  'status','all_jumps_feasible','totalTime',timeOffset,...
  'totalWork',sum(cellfun(@(r)r.final.energy,jumps)));
 atomic(fullfile(folder,'result.mat'),struct('result',result));
 fid=fopen(fullfile(folder,'report.txt'),'w');
 fprintf(fid,'Sequential start motion\nJumps: %d\nStatus: %s\nTotal time: %.12g s\nTotal work: %.12g J\n',...
  cfg.jumpCount,result.status,result.totalTime,result.totalWork);
 for step=1:cfg.jumpCount
  fprintf(fid,'Jump %d: target vx %.12g, target vz %.12g, work %.12g J\n',...
   step,jumps{step}.settings.target.vx,target.vz,jumps{step}.final.energy);
 end
 fclose(fid);
 if cfg.video
  render_start_jump_sequence(result,folder);
 end
catch ME
 fid=fopen(fullfile(folder,'error.txt'),'w'); fprintf(fid,'%s\n',getReport(ME,'extended')); fclose(fid);
 fprintf('Stage2 stopped: %s\nResume using the parent folder: %s\n',ME.message,folder);
 result=[];
end
end
function atomic(path,value)
tmp=[path '.tmp']; save(tmp,'-struct','value','-v7'); movefile(tmp,path,'f');
end
