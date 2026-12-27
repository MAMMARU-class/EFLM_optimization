function files=stage1_completed_checkpoint_files(folder)
% Completed optimizer records, excluding starts, recovery and swing audits.
files=dir(fullfile(folder,'*.mat'));
keep=arrayfun(@(f)~isempty(regexp(f.name,...
 '^(broad|narrow(?:_near)?(?:_box_\d+)?)_\d+\.mat$','once')),files);
files=files(keep);
end
