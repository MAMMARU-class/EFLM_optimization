"""Generate lightweight visual STLs from the original CAD exports."""
from pathlib import Path
import struct

import numpy as np

ROOT = Path(__file__).resolve().parent
FACET = np.dtype([("normal", "<f4", 3), ("vertices", "<f4", (3, 3)), ("attribute", "<u2")])
CELL_M = 0.002


def simplify(source, target):
    facets = np.fromfile(source, dtype=FACET, offset=84)
    vertices, indices = np.unique(
        facets["vertices"].reshape(-1, 3), axis=0, return_inverse=True
    )
    cells = np.floor(vertices / CELL_M + 0.5).astype(int)
    _, groups = np.unique(cells, axis=0, return_inverse=True)
    counts = np.bincount(groups)
    centers = np.column_stack([
        np.bincount(groups, weights=axis) / counts for axis in vertices.T
    ])
    faces = groups[indices].reshape(-1, 3)
    faces = faces[np.all(faces != np.roll(faces, 1, axis=1), axis=1)]
    _, unique_faces = np.unique(np.sort(faces, axis=1), axis=0, return_index=True)
    triangles = centers[faces[unique_faces]]
    normals = np.cross(triangles[:, 1] - triangles[:, 0], triangles[:, 2] - triangles[:, 0])
    areas = np.linalg.norm(normals, axis=1)
    valid = areas > 1e-14
    result = np.zeros(np.count_nonzero(valid), dtype=FACET)
    result["vertices"] = triangles[valid]
    result["normal"] = normals[valid] / areas[valid, None]
    with target.open("wb") as output:
        output.write(b"EFLM simplified visual mesh".ljust(80, b"\0"))
        output.write(struct.pack("<I", len(result)))
        result.tofile(output)
    print(f"{source.name}: {len(facets):,} -> {len(result):,}")


if __name__ == "__main__":
    destination = ROOT / "visual_meshes"
    destination.mkdir(exist_ok=True)
    for source in sorted((ROOT.parent / "stl").glob("*.stl")):
        simplify(source, destination / source.name)
