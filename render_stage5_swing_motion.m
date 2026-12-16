function render_stage5_swing_motion(folder)
% Render a saved Stage 5 swing over the corresponding Stage 4 stance.
saved=load(fullfile(folder,'result.mat'),'result');
render_stage4_torque_outputs(saved.result.stanceFolder,saved.result.simplified,folder);
end
