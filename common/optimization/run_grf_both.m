function [result,folder]=run_grf_both(options,root)
% Generate once per swing interval, then solve exactly the same rows twice.
names={'spring','rigid'};
if isempty(options.resumeFolder)
 options=rmfield(options,'resumeFolder');
 for m=1:2
  options.springEnabled=m==1;
  [configs{m},p]=grf_optimization_settings(options);
 end
 cfg=configs{1};
 assert(cfg.adaptiveSwing && cfg.adaptiveFlightTime,'Both requires adaptive flight-time optimization.');
 assert(isequal(cfg.lower,configs{2}.lower) && isequal(cfg.upper,configs{2}.upper));
 folder=fullfile(root,'_logs','stage1_point_mass_both',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS')));
 mkdir(folder); mkdir(fullfile(folder,'shared'));
 for m=1:2
  cfg=configs{m};
  mkdir(fullfile(folder,names{m},'checkpoints'));
  save(fullfile(folder,names{m},'settings.mat'),'cfg','p');
 end
 state=struct('box',0,'offset',0,'chunk',0,'interval',0,'centers',[],...
  'pool',[],'done',false,'reference',[1 1]*cfg.swingReference,'fastest',[-Inf -Inf],...
  'report',nan(2,3),'stanceTime',[NaN NaN]);
 state.best={[],[]}; state.stats=cell(2,1);
 persist();
else
 folder=char(options.resumeFolder);
 assert(numel(fieldnames(options))==1,'Resume both using only resumeFolder and mode.');
 saved=load(fullfile(folder,'both.mat'),'state','configs','p');
 state=saved.state; configs=saved.configs; p=saved.p;
end
fprintf('Stage 1 both | %s\n',folder);
cfg=configs{1};
prepare_optimization_pool(cfg);
guard=onCleanup(@()optimization_warning_mode('restore',cfg));
optimization_warning_mode('disable',cfg);
for m=1:2
 configs{m}.startMass=p.m;
 tabs{m}=build_exact_geometry_cache(p,m==1);
 screens{m}=build_toe_angle_start_table(p,m==1);
end
while ~state.done
 broad=state.box==0;
 if broad
  total=cfg.broadStarts; label='broad'; center=(cfg.initial-cfg.lower)./(cfg.upper-cfg.lower);
 else
  total=cfg.localStarts; label=sprintf('narrow_near_box_%03d',state.box);
  center=state.centers(state.box,:);
 end
 last=min(total,state.offset+cfg.swingCheckInterval);
 path=fullfile(folder,'shared',sprintf('%s_%09d.mat',label,state.offset+1));
 if isfile(path)
  saved=load(path,'batch'); batch=saved.batch;
  % Finish an already generated short interval when resuming an older run.
  assert(batch.offset==state.offset && batch.last>state.offset && batch.last<=last && batch.chunk==state.chunk);
  last=batch.last;
 else
  batch=generate_pair(configs,screens,state,label,total,last,center);
  temporary=[path '.tmp']; save(temporary,'batch'); movefile(temporary,path,'f');
 end
 for m=1:2
  pair=batch; pair.name=names{m}; pair.reference=state.reference(m);
  [~,fileName,ext]=fileparts(path); pair.sharedFile=[fileName ext];
  pair.fastest=state.fastest(m); pair.report=state.report(m,:); pair.stanceTime=state.stanceTime(m);
  model=configs{m};
  model.broadNodes=model.nodes;
  if ~broad, model.nodes=model.narrowNodes; end
  part=optimize_grf_two_stage(p,tabs{m},model,fullfile(folder,names{m}),false,pair);
  state.reference(m)=part.reference; state.fastest(m)=part.fastest;
  state.report(m,:)=part.report; state.stanceTime(m)=part.stanceTime;
  stats=part.stats; previous=state.stats{m,state.box+1};
  if ~isempty(previous)
   for key=fieldnames(stats)', k=key{1}; stats.(k)=stats.(k)+previous.(k); end
  end
  state.stats{m,state.box+1}=stats;
  hit=part.accepted;
  if ~isempty(hit)
   if isempty(state.best{m}) || hit.stance.objective<state.best{m}.stance.objective
    state.best{m}=hit;
   end
   if broad, state.pool(end+1,:)=[hit.stance.objective,hit.x(:)']; end
  end
 end
 state.chunk=part.chunk; state.offset=last; state.interval=state.interval+1;
 if last==total
  if broad
   % Rank verified candidates from either model and share disjoint boxes.
   state.centers=zeros(0,numel(center));
   if ~isempty(state.pool)
    for row=sortrows(state.pool,1)'
     x=row(2:end)';
     if any(all(abs(state.centers-x)<=2*cfg.localRadius,2)), continue; end
     state.centers(end+1,:)=x;
     if size(state.centers,1)==cfg.narrowCenterCount, break; end
    end
   end
   if ~isempty(state.centers)
    state.stats(:,2:size(state.centers,1)+1)=cell(2,size(state.centers,1));
   end
  end
  state.box=state.box+1; state.offset=0; state.chunk=0;
  state.done=state.box>size(state.centers,1);
 end
 persist();
end
result=struct;
for m=1:2
 dest=fullfile(folder,names{m}); hit=state.best{m}; result.(names{m})=[];
 if isempty(hit)
  fprintf('%s | no swing-verified solution\n',names{m}); continue
 end
 boxes=[state.stats{m,2:end}]; local=struct;
 for key=fieldnames(boxes)', k=key{1}; local.(k)=sum([boxes.(k)]); end
 local.boxes=boxes; local.centers=state.centers;
 polish=struct('starts',0,'successfulStarts',0,'iterations',0,'functionEvaluations',0,'elapsed',0);
 model=configs{m}; model.broadNodes=model.nodes; model.nodes=model.finalNodes; model.flightEndpointsOnly=true;
 final=hit.stance;
 valid=final.success && final.maxViolation<=model.constraintTolerance && final.body.distance>0 && ...
  max(abs(final.body.periodic([1 3])))<1e-8;
 status='completed_but_infeasible'; if valid, status='feasible_within_sampled_constraints'; end
 r=struct('parameters',p,'settings',model,'bestVariables',model.lower+hit.x(:)'.*(model.upper-model.lower),...
  'final',final,'swing',hit.swing,'elapsed',state.stats{m,1}.elapsed+local.elapsed,...
  'valid',valid,'status',status,'broadStoppedEarly',false,'broadCompletedStarts',model.broadStarts,...
  'stageStats',struct('global',state.stats{m,1},'local',local,'polish',polish));
 result.(names{m})=finish_grf_run(r,dest,configs{m},p);
end
 function persist()
  pathState=fullfile(folder,'both.mat'); tempState=[pathState '.tmp'];
  save(tempState,'state','configs','p','-v7'); movefile(tempState,pathState,'f');
 end
end

function batch=generate_pair(configs,screens,state,label,total,last,center)
broad=state.box==0; count=last-state.offset;
quota=floor(count/2)*[1 1];
if mod(count,2), quota(1+mod(state.interval,2))=ceil(count/2); end
cfg=configs{1}; span=cfg.upper-cfg.lower;
lb=zeros(size(center)); ub=ones(size(center));
if broad
 flightLo=max(cfg.swingLower,.8*state.reference);
 flightHi=(state.reference+cfg.swingUpper)/2;
 lb(5)=(min(flightLo)-cfg.lower(5))/span(5);
 ub(5)=(max(flightHi)-cfg.lower(5))/span(5);
else
 lb=max(lb,center-cfg.localRadius); ub=min(ub,center+cfg.localRadius);
end
batch=struct('label',label,'offset',state.offset,'last',last,'total',total,...
 'chunk',state.chunk,'lb',lb,'ub',ub,'referenceBefore',state.reference);
made=[0 0]; previousWidth=0; groups=cell(1,2); update(1,0);
for m=1:2
 cfg=configs{m}; cfg.toeAngleStartTable=screens{m};
 problem=struct('x0',center,'lb',lb,'ub',ub);
 if broad
  problem.lb(5)=(flightLo(m)-cfg.lower(5))/span(5);
  problem.ub(5)=(flightHi(m)-cfg.lower(5))/span(5);
 else
  cfg.nodes=cfg.narrowNodes;
  % A verified center may be reachable for only one of the two mechanisms.
  cfg.alternateStartTable=screens{3-m};
  problem.lb=max(lb,center-cfg.narrowStartRadius);
  problem.ub=min(ub,center+cfg.narrowStartRadius);
 end
 problem.x0=max(problem.lb,min(problem.ub,center));
 seed=mod(double(cfg.seed)+2*state.interval+m-1,2^32);
 first=state.offset==0 && m==1;
 if quota(m)==0
  groups{m}=zeros(0,numel(center));
 elseif cfg.useParallel
  groups{m}=parallel_grf_start_points(seed,quota(m),cfg,problem,broad,first,@(n)update(m,n));
 else
  stream=RandStream('mt19937ar','Seed',seed);
  groups{m}=grf_start_points(stream,quota(m),cfg,problem,broad,first,@(n)update(m,n));
 end
end
fprintf('\n');
% Interleave sources so a partial checkpoint is balanced as well.
[~,order]=sort([(1:quota(1))*2-1,(1:quota(2))*2]);
points=vertcat(groups{:}); source=[ones(quota(1),1);2*ones(quota(2),1)];
assert(size(points,1)==count && all(points>=lb-1e-10 & points<=ub+1e-10,'all'));
batch.points=points(order,:); batch.source=source(order);
 function update(side,n)
  made(side)=n;
  if n~=quota(side) && mod(n,max(1,ceil(quota(side)/100)))~=0, return; end
  bars=cell(1,2);
  for j=1:2
   filled=floor(10*made(j)/max(1,quota(j)));
   bars{j}=sprintf('[%s%s]%d/%d',repmat('=',1,filled),repmat(' ',1,10-filled),made(j),quota(j));
  end
  line=sprintf('%s %d-%d/%d | start point generation | spring %s | rigid %s',label,state.offset+1,last,total,bars{:});
  fprintf('%s%s',repmat(char(8),1,previousWidth),line); previousWidth=numel(line);
 end
end
