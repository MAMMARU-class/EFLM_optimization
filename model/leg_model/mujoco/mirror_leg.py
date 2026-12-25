"""Generate opposite-leg meshes and CAD mass properties about local Y=0."""
from pathlib import Path
import json
import struct
import numpy as np
ROOT = Path(__file__).resolve().parent
FACET = np.dtype([("normal", "<f4", 3), ("vertices", "<f4", (3, 3)), ("attribute", "<u2")])
NAMES = ("spring_link_lower", "spring_link_upper", "thigh_L1", "toe_L4", "shank_L2")

def generate():
    for folder in (ROOT.parent / "stl", ROOT / "visual_meshes"):
        for name in NAMES:
            src = folder / (name + ".stl")
            a = np.fromfile(src, dtype=FACET, offset=84)
            assert src.stat().st_size == 84 + 50 * len(a)
            before = a["vertices"].copy()
            a["vertices"][:, :, 1] *= -1
            a["vertices"] = a["vertices"][:, [0, 2, 1], :]
            normals = np.cross(a["vertices"][:, 1]-a["vertices"][:, 0], a["vertices"][:, 2]-a["vertices"][:, 0])
            lengths = np.linalg.norm(normals, axis=1)
            a["normal"] = normals / np.where(lengths > 0, lengths, 1)[:, None]
            restored = a["vertices"][:, [0, 2, 1], :].copy()
            restored[:, :, 1] *= -1
            assert np.array_equal(restored, before)
            dst = folder / (name + "_mirrored.stl")
            with dst.open("wb") as f:
                f.write(b"EFLM mirrored Y=0".ljust(80, b"\0"))
                f.write(struct.pack("<I", len(a)))
                a.tofile(f)
            print(dst.name, len(a), "triangles")
    info = ROOT.parent / "info"
    generate_info()

def generate_info():
    info = ROOT.parent / "info"
    for name in ("thigh_L1", "toe_L4", "shank_L2", "spring_link_L3", "spring_link_lower"):
        src = info / (name + "_mass_properties.json")
        d = json.loads(src.read_text(encoding="utf-8"))
        d["source_mass_properties"] = src.name
        d["body_id"] += "_mirrored"
        d["cad_name"] += "_derived_mirror_Y"
        d["coordinate_frame_note"] = "Derived mirror about CAD local Y=0. X,Z unchanged; Y negated. Assembly placement is separate."
        d["center_of_mass_mm"]["y"] *= -1
        for key in ("inertia_at_com_g_mm2", "inertia_at_global_origin_g_mm2"):
            for component in ("yx", "zy"):
                d[key][component] *= -1
        d.pop("rotation_global_to_principal_deg", None)
        d["principal_axes_note"] = "Original Euler angles omitted because CAD Euler convention is unspecified. Principal moments unchanged; tensor is authoritative."
        (info / (name + "_mirrored_mass_properties.json")).write_text(json.dumps(d, ensure_ascii=False, indent=2)+"\n", encoding="utf-8")
    split = {
        "reflection_matrix": [[1,0,0],[0,-1,0],[0,0,1]],
        "plane": "CAD local Y=0 (XZ plane)",
        "assembly_note": "Mirror all attachment offsets, not only STL. Opposite joint axial vectors transform as det(S)*S*a. Existing Y hinge axis remains +Y. Global hip spacing not inferred from the perspective image."
    }
    for part, name, offset in [("upper","spring_link_L3",0.0155),("lower","spring_link_lower",0)]:
        filename = name + "_mirrored_mass_properties.json"
        data = json.loads((info / filename).read_text())
        com = [data["center_of_mass_mm"][k]*.001 for k in "xyz"]
        com[1] += offset
        i = data["inertia_at_com_g_mm2"]
        split["spring_"+part] = {
            "mass_properties_file": filename, "mesh_offset_m": [0,offset,0],
            "com_in_"+part+"_body_m": com, "mass_kg": data["mass_g"]*.001,
            "inertia_at_com_kg_m2": [[i[k]*1e-9 for k in row] for row in
                (("xx","yx","zx"),("yx","yy","zy"),("zx","zy","zz"))]
        }
    (info / "mirrored_leg_assembly.json").write_text(json.dumps(split,indent=2)+"\n",encoding="utf-8")

if __name__ == "__main__":
    generate()
