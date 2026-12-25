"""Run: python view_model.py."""
from pathlib import Path
import time
import mujoco
import mujoco.viewer

model=mujoco.MjModel.from_xml_path(str(Path(__file__).with_name('biped.xml')))
data=mujoco.MjData(model)
with mujoco.viewer.launch_passive(model,data) as viewer:
    viewer.cam.lookat[:]=[0,0,-.13]
    viewer.cam.distance=.85
    viewer.cam.azimuth=145
    viewer.cam.elevation=-10
    while viewer.is_running():
        start=time.perf_counter()
        mujoco.mj_step(model,data)
        viewer.sync()
        time.sleep(max(0,model.opt.timestep-(time.perf_counter()-start)))
