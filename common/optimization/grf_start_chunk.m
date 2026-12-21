function points=grf_start_chunk(folder,label,chunk,total,cfg,problem,onGenerated)
% Keep all large start-point data outside optimizer callback workspaces.
first=(chunk-1)*cfg.save_interval+1;
if isfield(cfg,'startChunkFirst'), first=cfg.startChunkFirst; end
last=min(total,first+cfg.save_interval-1); count=last-first+1;
path=fullfile(folder,sprintf('%s_points_%05d.mat',label,chunk));
nv=numel(cfg.lower);
isBroad=strcmp(label,'broad');
if isfile(path)
 saved=load(path); points=saved.points;
 if ~isBroad && (saved.total~=total || saved.first~=first || ...
     (isfield(saved,'plannedCount') && saved.plannedCount~=count))
  % Unfinished start sets can be regenerated with the requested budget.
  delete(path);
  points=grf_start_chunk(folder,label,chunk,total,cfg,problem,onGenerated);
  return;
 end
 allowedTotal=total;
 if strcmp(label,'broad') && isfield(cfg,'checkpointBroadTotal')
  allowedTotal=[total cfg.checkpointBroadTotal];
 end
 expectedCount=count;
 if (~isBroad || (isfield(cfg,'adaptiveSwing') && cfg.adaptiveSwing)) && ...
     isfield(saved,'plannedCount') && saved.plannedCount==count
  expectedCount=size(points,1);
 end
 if ~ismember(saved.total,allowedTotal) || saved.first~=first || ...
    expectedCount>count || size(points,1)~=expectedCount || size(points,2)~=nv
  error('EFLM:ResumeSettings','Start-point chunk does not match settings.');
 end
 if cfg.layoutVersion==4 && size(points,1)<count
  missing=count-size(points,1);
  refillSeed=mod(double(cfg.seed)+double(first)+2000000000,2^32);
  refillProblem=problem;
  if ~isBroad
   refillProblem.lb=max(problem.lb,problem.x0-cfg.narrowStartRadius);
   refillProblem.ub=min(problem.ub,problem.x0+cfg.narrowStartRadius);
  end
  if cfg.useParallel
   extra=parallel_grf_start_points(refillSeed,missing,cfg,refillProblem,isBroad,false,[]);
  else
   refillStream=RandStream('mt19937ar','Seed',refillSeed);
   extra=grf_start_points(refillStream,missing,cfg,refillProblem,isBroad,false,[]);
  end
  points=[points;extra];
  plannedCount=count; temporary=[path '.tmp'];
  save(temporary,'points','first','total','plannedCount','-v7'); movefile(temporary,path,'f');
 end
 onGenerated(last);
 return;
end
legacy=fullfile(folder,[label '_starts.mat']);
if isfile(legacy)
 % Old v7 files cannot be sliced without loading the entire array.
 % Convert once in this isolated function; never send that array to workers.
 streamPath=fullfile(folder,[label '_starts_stream.mat']);
 if ~isfile(streamPath)
  convertLegacy(legacy,streamPath,label,problem.x0,total,nv);
 end
 source=matfile(streamPath);
 if ~isequal(size(source,'starts'),[total nv])
  error('EFLM:ResumeSettings','Saved starts do not match settings.');
 end
 points=source.starts(first:last,:);
else
 % A private per-chunk stream makes restarting independent of solver RNG use.
 seed=mod(double(cfg.seed)+chunk-1+double(~strcmp(label,'broad'))*1000000000,2^32);
 if startsWith(label,'narrow_box_')
  seed=mod(seed+104729*str2double(extractAfter(label,'narrow_box_')),2^32);
 elseif startsWith(label,'narrow_near_box_')
  seed=mod(seed+104729*str2double(extractAfter(label,'narrow_near_box_')),2^32);
 end
 stream=RandStream('mt19937ar','Seed',seed);
 if cfg.layoutVersion==4
  startProblem=problem;
  if ~isBroad
   startProblem.lb=max(problem.lb,problem.x0-cfg.narrowStartRadius);
   startProblem.ub=min(problem.ub,problem.x0+cfg.narrowStartRadius);
  end
  if cfg.useParallel
   points=parallel_grf_start_points(seed,count,cfg,startProblem,isBroad,first==1,...
    @(generated)onGenerated(first-1+generated));
  else
   points=grf_start_points(stream,count,cfg,startProblem,isBroad,first==1,...
    @(generated)onGenerated(first-1+generated));
  end
 elseif strcmp(label,'broad')
  lo=cfg.lower; width=cfg.upper-lo;
  physical=lo+rand(stream,count,nv).*width;
  op=spline_operators(cfg.bsplineXN,1); w=op.I(2:end-1);
  c=physical(:,cfg.index.fx); c=c-(c*w')/(w*w')*w;
  c=c./max(1,max(abs(c),[],2)/cfg.bsplineForceBound);
  physical(:,cfg.index.fx)=c;
  z=physical(:,cfg.index.fz); physical(:,cfg.index.fz)=z./sum(z,2);
  if first==1, physical(1,:)=cfg.initial; end
  points=(physical-lo)./width;
 else
  points=problem.lb+rand(stream,count,nv).*(problem.ub-problem.lb);
  if first==1, points(1,:)=problem.x0; end
 end
end
temporary=[path '.tmp'];
plannedCount=count;
save(temporary,'points','first','total','plannedCount','-v7'); movefile(temporary,path,'f');
onGenerated(last);
end

function convertLegacy(path,destination,label,winner,total,nv)
if strcmp(label,'narrow')
 saved=load(path,'starts','broadWinner');
else
 saved=load(path,'starts');
end
if ~isequal(size(saved.starts),[total nv])
 error('EFLM:ResumeSettings','Legacy starts do not match settings.');
end
if strcmp(label,'narrow') && ~isequal(saved.broadWinner,winner)
 error('EFLM:ResumeSettings','Narrow starts belong to a different broad winner.');
end
temporary=[destination '.tmp'];
save(temporary,'-struct','saved','-v7.3');
movefile(temporary,destination,'f');
end
