"""Convert NASA TMR 2DN00 NACA 0012 Family-I PLOT3D C-grids (n0012familyI.{4,5,6,7}.p2dfmt.gz)
into natively oriented SU2 (.su2) meshes with exact zero-gap wake seam merging.
"""
import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_SRC = REPO_ROOT / "data" / "cfd_references"
DEFAULT_OUT = REPO_ROOT / "cfd" / "generated_meshes"


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def convert_familyI_oriented(src_dir: Path, out_dir: Path):
    out_dir.mkdir(parents=True, exist_ok=True)
    reports = []
    for level, wall_points in ((7, 65), (6, 129), (5, 257), (4, 513)):
        src = src_dir / f"n0012familyI.{level}.p2dfmt.gz"
        if not src.exists():
            raise FileNotFoundError(f"Missing NASA grid file: {src}")
        with gzip.open(src, "rt", encoding="utf-8") as f:
            tokens = f.read().split()
        ni, nj = map(int, tokens[1:3])
        count = ni * nj
        xs = list(map(float, tokens[3:3 + count]))
        ys = list(map(float, tokens[3 + count:]))
        wake = (ni - wall_points) // 2
        ids, points = {}, []
        max_gap = 0.0
        for j in range(nj):
            for i in range(ni):
                idx = j * ni + i
                if j == 0 and i >= ni - 1 - wake:
                    pair = ni - 1 - i
                    gap = math.hypot(xs[idx] - xs[pair], ys[idx] - ys[pair])
                    max_gap = max(max_gap, gap)
                    ids[(i, j)] = ids[(pair, 0)]
                else:
                    ids[(i, j)] = len(points)
                    points.append((xs[idx], ys[idx]))

        cells = []
        edge_dir_owner = {}
        for j in range(nj - 1):
            for i in range(ni - 1):
                c = [ids[(i, j)], ids[(i + 1, j)], ids[(i + 1, j + 1)], ids[(i, j + 1)]]
                xy = [points[k] for k in c]
                area = sum(xy[k][0] * xy[(k + 1) % 4][1] - xy[(k + 1) % 4][0] * xy[k][1] for k in range(4)) / 2.0
                if area < 0:
                    c.reverse()
                cells.append(c)
                for k in range(4):
                    a, b = c[k], c[(k + 1) % 4]
                    edge_dir_owner[tuple(sorted((a, b)))] = (a, b)

        raw_wall = [(ids[(i, 0)], ids[(i + 1, 0)]) for i in range(wake, ni - 1 - wake)]
        raw_far = (
            [(ids[(i, nj - 1)], ids[(i + 1, nj - 1)]) for i in range(ni - 1)]
            + [(ids[(0, j)], ids[(0, j + 1)]) for j in range(nj - 1)]
            + [(ids[(ni - 1, j)], ids[(ni - 1, j + 1)]) for j in range(nj - 1)]
        )
        wall_matches_ccw = (raw_wall[0] == edge_dir_owner[tuple(sorted(raw_wall[0]))])

        def orient_edge(e):
            ccw_e = edge_dir_owner[tuple(sorted(e))]
            return ccw_e if wall_matches_ccw else (ccw_e[1], ccw_e[0])

        wall = [orient_edge(e) for e in raw_wall]
        far = [orient_edge(e) for e in raw_far]

        target = out_dir / f"nasa_familyI_L{level}_oriented.su2"
        with target.open("w", encoding="utf-8", newline="\n") as f:
            f.write(f"NDIME= 2\nNELEM= {len(cells)}\n")
            for c in cells:
                f.write("9 " + " ".join(map(str, c)) + "\n")
            f.write(f"NPOIN= {len(points)}\n")
            for x, y in points:
                f.write(f"{x:.17g} {y:.17g}\n")
            f.write(f"NMARK= 2\nMARKER_TAG= airfoil\nMARKER_ELEMS= {len(wall)}\n")
            for a, b in wall:
                f.write(f"3 {a} {b}\n")
            f.write(f"MARKER_TAG= farfield\nMARKER_ELEMS= {len(far)}\n")
            for a, b in far:
                f.write(f"3 {a} {b}\n")

        reports.append({
            "level": level,
            "dimensions": [ni, nj],
            "cells": len(cells),
            "points": len(points),
            "wall_edges": len(wall),
            "farfield_edges": len(far),
            "max_wake_gap": max_gap,
            "mesh_sha256": sha256_file(target),
        })
    return reports


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--src-dir", type=Path, default=DEFAULT_SRC)
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT)
    args = ap.parse_args()
    rep = convert_familyI_oriented(args.src_dir, args.out_dir)
    print(json.dumps(rep, indent=2))
