function points=parallel_grf_start_points(seed,count,cfg,problem,isBroad,isFirst,onGenerated)
% Generate independent groups, then return them in deterministic group order.
groupSize=25;
groupCount=ceil(count/groupSize);
groups=cell(groupCount,1);
finished=0;
queue=parallel.pool.DataQueue;
afterEach(queue,@receiveProgress);
workers=cfg.parallelWorkers;
parfor (group=1:groupCount,workers)
 firstRow=(group-1)*groupSize+1;
 groupRows=min(groupSize,count-firstRow+1);
 % A fixed substream per group makes scheduling irrelevant to the draws.
 stream=RandStream('mrg32k3a','Seed',seed);
 stream.Substream=group;
 groups{group}=grf_start_points(stream,groupRows,cfg,problem,isBroad,...
  isFirst && group==1,@(~)send(queue,1));
end
% Ensure all progress messages are handled before handing starts to MultiStart.
drawnow;
if ~isempty(onGenerated), onGenerated(count); end
points=vertcat(groups{:});

 function receiveProgress(increment)
  finished=finished+increment;
  if ~isempty(onGenerated), onGenerated(min(count,finished)); end
 end
end
