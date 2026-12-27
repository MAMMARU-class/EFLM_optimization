function mesh=biped_trunk_mesh(model,n)
% Reproduce biped.xml in world axes (forward, left, up), centered on trunk.
folder=fullfile(model,'mujoco','visual_meshes');
mesh=readPart('body');
motor=readPart('hip_motor');
for side=[-1,1]
 if n==1 && side==1, continue; end
 vertices=motor.vertices.*[side side 1]+[0 side*.012 0];
 mesh.faces=[mesh.faces;motor.faces+size(mesh.vertices,1)];
 mesh.vertices=[mesh.vertices;vertices];
end
 function shape=readPart(name)
  raw=stlread(fullfile(folder,[name '.stl']));
  shape=struct('faces',raw.ConnectivityList,'vertices',raw.Points(:,[3 1 2]));
  if size(shape.faces,1)>12000, shape=reducepatch(shape,12000); end
 end
end
