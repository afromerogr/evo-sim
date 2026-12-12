#!/usr/bin/env python3
"""Bake a run's snapshots into one small data.json for viewer/primer.html (no server-side run needed).

Keeps about 1 in K organisms (same hash as the viewer, so the same blobs are kept across snapshots)
and stores food per cell as one base-36 character (0..z = empty..full).

usage: scripts/bake_primer.py output/seed1-view viewer/data.json [--sample 100]
"""
import argparse
import json
from pathlib import Path

M32 = 0xFFFFFFFF


def h(i):
    x = (i * 2654435761) & M32
    x ^= x >> 15
    x = (x * 2246822519) & M32
    x ^= x >> 13
    return x


def sample_hash(i):
    return h((i ^ 0x9E3779B9) & M32)


DIG = "0123456789abcdefghijklmnopqrstuvwxyz"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run")
    ap.add_argument("out")
    ap.add_argument("--sample", type=int, default=100)
    a = ap.parse_args()
    snapdir = Path(a.run) / "snapshots"
    idx = json.loads((snapdir / "index.json").read_text())
    rmax = idx["resource_max"]
    snaps = []
    for step in idx["steps"]:
        s = json.loads((snapdir / f"s{step:07d}.json").read_text())
        keep = [k for k, i in enumerate(s["id"]) if sample_hash(i) % a.sample == 0]
        res = "".join(DIG[max(0, min(35, round(r / rmax * 35)))] for r in s["resource"])
        snaps.append({
            "step": s["step"], "gen": s["generation"], "pop": s["pop"],
            "id": [s["id"][k] for k in keep], "x": [s["x"][k] for k in keep], "y": [s["y"][k] for k in keep],
            "opt": [s["opt"][k] for k in keep], "energy": [s["energy"][k] for k in keep], "res": res,
        })
        if "lin" in s:
            snaps[-1]["lin"] = [s["lin"][k] for k in keep]
    out = {"width": idx["width"], "height": idx["height"], "every": idx["every"], "temp": idx["temp"],
           "K": a.sample, "seed": idx["seed"], "snaps": snaps}
    for key in ("stats", "until", "end", "n_founders"):  # narration + summary inputs (newer runs only)
        if key in idx:
            out[key] = idx[key]
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_text(json.dumps(out, separators=(",", ":")))
    shown = [len(s["id"]) for s in snaps]
    print(f"{len(snaps)} snapshots, {min(shown)}-{max(shown)} blobs shown, {Path(a.out).stat().st_size/1e6:.2f} MB")


if __name__ == "__main__":
    main()
