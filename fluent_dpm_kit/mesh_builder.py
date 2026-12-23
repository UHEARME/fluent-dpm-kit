"""Pure-Python parametric Ansys Fluent ASCII (.msh) generators for two-phase verification benchmarks."""
from __future__ import annotations

from pathlib import Path
from typing import Any
import numpy as np


def write_2d_channel_msh(
    path: Path,
    nx: int = 40,
    ny: int = 16,
    length_m: float = 0.2,
    height_m: float = 0.04,
) -> dict[str, Any]:
    """Generate a valid right-hand-oriented 2D quad channel mesh in Fluent ASCII format."""
    if nx < 2 or ny < 2 or length_m <= 0 or height_m <= 0:
        raise ValueError("Invalid 2D channel mesh parameters")

    def node(i: int, j: int) -> int:
        return 1 + j * (nx + 1) + i

    def cell(i: int, j: int) -> int:
        return 1 + j * nx + i

    groups: dict[int, list[tuple[int, int, int, int]]] = {2: [], 3: [], 4: [], 5: []}
    for j in range(ny):
        groups[3].append((node(0, j + 1), node(0, j), cell(0, j), 0))
        groups[4].append((node(nx, j), node(nx, j + 1), cell(nx - 1, j), 0))
        for i in range(1, nx):
            groups[2].append((node(i, j), node(i, j + 1), cell(i - 1, j), cell(i, j)))
    for i in range(nx):
        groups[5].append((node(i, 0), node(i + 1, 0), cell(i, 0), 0))
        groups[5].append((node(i + 1, ny), node(i, ny), cell(i, ny - 1), 0))
        for j in range(1, ny):
            groups[2].append((node(i + 1, j), node(i, j), cell(i, j - 1), cell(i, j)))

    nn = (nx + 1) * (ny + 1)
    nc = nx * ny
    nf = sum(len(g) for g in groups.values())
    lines = [
        '(0 "fluent-dpm-kit parametric 2D channel benchmark (SI)")',
        "(2 2)",
        f"(10 (0 1 {nn:x} 0 2))",
        f"(12 (0 1 {nc:x} 0))",
        f"(13 (0 1 {nf:x} 0))",
        f"(10 (1 1 {nn:x} 1 2)(",
    ]
    lines.extend(
        f"{i * length_m / nx:.16g} {j * height_m / ny:.16g}"
        for j in range(ny + 1)
        for i in range(nx + 1)
    )
    lines.extend(["))", f"(12 (1 1 {nc:x} 1 3))"])

    start = 1
    bc_map = {2: 2, 3: 10, 4: 5, 5: 3}
    for zone, faces in groups.items():
        lines.append(f"(13 ({zone:x} {start:x} {start + len(faces) - 1:x} {bc_map[zone]:x} 2)(")
        lines.extend(" ".join(f"{n:x}" for n in f) for f in faces)
        lines.append("))")
        start += len(faces)
    lines.extend([
        "(45 (1 fluid gas)())",
        "(45 (2 interior interior)())",
        "(45 (3 velocity-inlet inlet)())",
        "(45 (4 pressure-outlet outlet)())",
        "(45 (5 wall walls)())",
    ])
    out = Path(path).resolve()
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("\n".join(lines) + "\n", encoding="ascii")
    return {"path": str(out), "dimension": 2, "nodes": nn, "cells": nc, "faces": nf, "area_m2": length_m * height_m}


def write_3d_box_msh(
    path: Path,
    nx: int = 8,
    ny: int = 8,
    nz: int = 12,
    lx: float = 0.4,
    ly: float = 0.4,
    lz: float = 0.8,
) -> dict[str, Any]:
    """Generate a 3D structured hexahedral spray-chamber benchmark mesh in Fluent ASCII format."""
    if min(nx, ny, nz) < 2 or min(lx, ly, lz) <= 0:
        raise ValueError("Invalid 3D box mesh parameters")

    def nid(i: int, j: int, k: int) -> int:
        return 1 + (k * (ny + 1) + j) * (nx + 1) + i

    def cid(i: int, j: int, k: int) -> int:
        return 1 + (k * ny + j) * nx + i

    # Zones: 2=interior, 3=top_wall (nozzle mount), 4=bottom_pool, 5=side_walls
    groups: dict[int, list[tuple[int, int, int, int, int, int]]] = {2: [], 3: [], 4: [], 5: []}

    # X-normal faces (right-hand rule points toward +X; boundary faces point INTO c0!)
    for k in range(nz):
        for j in range(ny):
            # x = 0 boundary -> normal into +x (cell 0, j, k)
            groups[5].append((nid(0, j, k), nid(0, j + 1, k), nid(0, j + 1, k + 1), nid(0, j, k + 1), cid(0, j, k), 0))
            # x = nx boundary -> normal into -x (cell nx-1, j, k)
            groups[5].append((nid(nx, j, k), nid(nx, j, k + 1), nid(nx, j + 1, k + 1), nid(nx, j + 1, k), cid(nx - 1, j, k), 0))
            for i in range(1, nx):
                # interior: normal points +x from c0=(i-1) to c1=(i) -> wait: Fluent interior convention points from c0 to c1!
                groups[2].append((nid(i, j, k), nid(i, j + 1, k), nid(i, j + 1, k + 1), nid(i, j, k + 1), cid(i - 1, j, k), cid(i, j, k)))

    # Y-normal faces
    for k in range(nz):
        for i in range(nx):
            groups[5].append((nid(i, 0, k), nid(i, 0, k + 1), nid(i + 1, 0, k + 1), nid(i + 1, 0, k), cid(i, 0, k), 0))
            groups[5].append((nid(i, ny, k), nid(i + 1, ny, k), nid(i + 1, ny, k + 1), nid(i, ny, k + 1), cid(i, ny - 1, k), 0))
            for j in range(1, ny):
                groups[2].append((nid(i, j, k), nid(i, j, k + 1), nid(i + 1, j, k + 1), nid(i + 1, j, k), cid(i, j - 1, k), cid(i, j, k)))

    # Z-normal faces
    for j in range(ny):
        for i in range(nx):
            # z = 0 bottom_pool -> normal +z into cell (i,j,0)
            groups[4].append((nid(i, j, 0), nid(i + 1, j, 0), nid(i + 1, j + 1, 0), nid(i, j + 1, 0), cid(i, j, 0), 0))
            # z = nz top_wall -> normal -z into cell (i,j,nz-1)
            groups[3].append((nid(i, j, nz), nid(i, j + 1, nz), nid(i + 1, j + 1, nz), nid(i + 1, j, nz), cid(i, j, nz - 1), 0))
            for k in range(1, nz):
                groups[2].append((nid(i, j, k), nid(i + 1, j, k), nid(i + 1, j + 1, k), nid(i, j + 1, k), cid(i, j, k - 1), cid(i, j, k)))

    nn = (nx + 1) * (ny + 1) * (nz + 1)
    nc = nx * ny * nz
    nf = sum(len(g) for g in groups.values())

    lines = [
        '(0 "fluent-dpm-kit 3D structured spray-chamber benchmark (SI)")',
        "(2 3)",
        f"(10 (0 1 {nn:x} 0 3))",
        f"(12 (0 1 {nc:x} 0))",
        f"(13 (0 1 {nf:x} 0))",
        f"(10 (1 1 {nn:x} 1 3)(",
    ]
    for k in range(nz + 1):
        for j in range(ny + 1):
            for i in range(nx + 1):
                lines.append(f"{i * lx / nx:.16g} {j * ly / ny:.16g} {k * lz / nz:.16g}")
    lines.extend(["))", f"(12 (1 1 {nc:x} 1 4))"])  # element type 4 = hexahedra

    start = 1
    for zone, faces in groups.items():
        bc = 2 if zone == 2 else 3
        lines.append(f"(13 ({zone:x} {start:x} {start + len(faces) - 1:x} {bc:x} 4)(")  # face type 4 = quad
        for face in faces:
            lines.append(" ".join(f"{v:x}" for v in face))
        lines.append("))")
        start += len(faces)

    lines.extend([
        "(45 (1 fluid gas)())",
        "(45 (2 interior interior)())",
        "(45 (3 wall top_wall)())",
        "(45 (4 wall bottom_pool)())",
        "(45 (5 wall side_walls)())",
    ])
    out = Path(path).resolve()
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("\n".join(lines) + "\n", encoding="ascii")
    return {
        "path": str(out),
        "dimension": 3,
        "nodes": nn,
        "cells": nc,
        "faces": nf,
        "volume_m3": round(lx * ly * lz, 9),
    }


def write_3d_tet_msh(
    path: Path,
    nodes_xyz: np.ndarray,
    tets_1based: np.ndarray,
    bottom_z_m: float | None = None,
) -> dict[str, Any]:
    """Write a 3D tetrahedral mesh to Fluent ASCII with verified inward-to-c0 face normals."""
    nodes = np.asarray(nodes_xyz, dtype=np.float64)
    tets = np.asarray(tets_1based, dtype=np.int64)
    face_map: dict[tuple[int, int, int], list[Any]] = {}
    volume = 0.0

    for cell_id, tet in enumerate(tets, 1):
        pts = nodes[tet - 1]
        det = float(np.linalg.det(np.array([pts[1] - pts[0], pts[2] - pts[0], pts[3] - pts[0]])))
        volume += abs(det) / 6.0
        for idxs in ((0, 1, 2), (0, 3, 1), (1, 3, 2), (2, 3, 0)):
            ids = [int(tet[j]) for j in idxs]
            key = tuple(sorted(ids))
            if key in face_map:
                face_map[key][2] = cell_id
            else:
                tri = nodes[np.array(ids) - 1]
                normal = np.cross(tri[1] - tri[0], tri[2] - tri[0])
                # Fluent face convention: right-hand normal points INTO c0 (opposite of outward STL)
                if float(np.dot(normal, pts.mean(axis=0) - tri.mean(axis=0))) < 0:
                    ids[1], ids[2] = ids[2], ids[1]
                face_map[key] = [ids, cell_id, 0]

    groups: dict[int, list[tuple[int, int, int, int, int]]] = {2: [], 3: [], 4: []}
    for ids, c0, c1 in face_map.values():
        if c1:
            zone = 2
        elif bottom_z_m is not None and max(abs(nodes[i - 1, 2] - bottom_z_m) for i in ids) < 1e-7:
            zone = 4
        else:
            zone = 3
        groups[zone].append((ids[0], ids[1], ids[2], c0, c1))

    nn, nc = len(nodes), len(tets)
    nf = sum(len(g) for g in groups.values())
    out = Path(path).resolve()
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", encoding="ascii", newline="\n") as handle:
        handle.write('(0 "fluent-dpm-kit 3D tetrahedral mesh (SI)")\n(2 3)\n')
        handle.write(f"(10 (0 1 {nn:x} 0 3))\n(12 (0 1 {nc:x} 0))\n(13 (0 1 {nf:x} 0))\n")
        handle.write(f"(10 (1 1 {nn:x} 1 3)(\n")
        for xyz in nodes:
            handle.write(" ".join(f"{v:.16g}" for v in xyz) + "\n")
        handle.write(f"))\n(12 (1 1 {nc:x} 1 2))\n")
        start = 1
        for zone, faces in groups.items():
            if not faces:
                continue
            bc = 2 if zone == 2 else 3
            handle.write(f"(13 ({zone:x} {start:x} {start + len(faces) - 1:x} {bc:x} 3)(\n")
            for face in faces:
                handle.write(" ".join(f"{v:x}" for v in face) + "\n")
            handle.write("))\n")
            start += len(faces)
        handle.write("(45 (1 fluid gas)())\n(45 (2 interior interior)())\n(45 (3 wall shell_wall)())\n")
        if groups[4]:
            handle.write("(45 (4 wall bottom_pool)())\n")

    return {"path": str(out), "dimension": 3, "nodes": nn, "cells": nc, "faces": nf, "volume_m3": volume}
