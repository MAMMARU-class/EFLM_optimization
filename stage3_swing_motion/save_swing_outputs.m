function save_swing_outputs(one,current,next,p,folder,label)
% Save every attempt; visualize only swings that passed the final check.
if ~isfolder(folder), mkdir(folder); end
save(fullfile(folder,'result.mat'),'one');
T=table(one.t,one.l,one.theta,one.foot(:,1),one.foot(:,2),one.q(:,1),one.q(:,2),...
 one.qd(:,1),one.qd(:,2),one.tau(:,1),one.tau(:,2),...
 'VariableNames',{'time','length','angle','footX','footZ','hip','knee','hipVelocity','kneeVelocity','hipTorque','kneeTorque'});
writetable(T,fullfile(folder,'swing.csv'));
fid=fopen(fullfile(folder,'report.txt'),'w');
assert(fid>=0,'Could not open swing report.');
guard=onCleanup(@()fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s\nValid: %d\nMax violation: %.12g\nCost: %.12g\nExit flag: %d\n',...
 label,one.valid,one.maxViolation,one.cost,one.exitflag);
if ~one.valid
 fprintf(fid,'Animation and plots were not generated because the swing is infeasible.\n');
 return;
end
render_swing_outputs(one,current,next,p,folder,label);
end
