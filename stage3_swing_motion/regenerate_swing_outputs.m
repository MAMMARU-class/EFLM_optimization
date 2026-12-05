function regenerate_swing_outputs(folder)
% Rebuild per-jump exports from saved swings, without rerunning optimization.
s=load(fullfile(folder,'result.mat'),'result'); result=s.result;
source=load(fullfile(result.sourceFolder,'result.mat'),'result'); sequence=source.result;
target=load(fullfile(sequence.settings.targetFolder,'result.mat'),'result'); gait=target.result;
motions=[sequence.jumps(:);{gait}];
for i=1:numel(result.swings)
 one=result.swings{i}; if isempty(one), continue; end
 next=gait; if i<numel(sequence.jumps), next=sequence.jumps{i+1}; end
 label=sprintf('Start jump %d',i); if i>numel(sequence.jumps), label='Periodic gait'; end
 fprintf('%s: valid %d; exporting\n',label,one.valid);
 save_swing_outputs(one,motions{i},next,gait.parameters,...
  fullfile(folder,sprintf('jump_%03d',i)),label);
 % Preserve the original saved payload while relocating the old flat layout.
 legacyMat=fullfile(folder,sprintf('swing_%03d.mat',i));
 legacyCsv=fullfile(folder,sprintf('swing_%03d.csv',i));
 jumpFolder=fullfile(folder,sprintf('jump_%03d',i));
 if isfile(legacyMat), movefile(legacyMat,fullfile(jumpFolder,'result.mat'),'f'); end
 if isfile(legacyCsv), movefile(legacyCsv,fullfile(jumpFolder,'swing.csv'),'f'); end
end
if result.valid && numel(result.swings)==numel(motions)
 render_swing_sequence(folder);
end
end
