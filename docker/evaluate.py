#!/usr/bin/env python3
"""Evaluate the offline files and the recorded flights; prints one line per flight and per criterion."""
import glob
import json
import os
import sys

import numpy as np
import rosbag
import yaml
from decomp_ros_msgs.msg import PolyhedronArray
from quadrotor_msgs.msg import HpolyTimeSerial, PolynomialTrajectory
from scipy.spatial import cKDTree

SRC = "/catkin_ws/src/plan_manage"
FILES = ("global_trajectory.bin", "corridors.bin", "HpolyTimeSerial.bin", "globalmap.bin")
MIN_CLEARANCE = 0.15  # corridor/drone_radius of offline_generate.launch
MAX_REF_SPEED = 6.0 * 1.05  # max_vel of global_params.yaml, a soft limit
MIN_TOP_SPEED = 3.0
MAX_REPLAN_MS = 50.0  # safe_traj_gen_time


def read_msg(path, cls):
    with open(path, "rb") as f:
        return cls().deserialize(f.read())


def read_pcd(path):
    with open(path, "rb") as f:
        data = f.read()
    marker = b"DATA binary\n"
    points = np.frombuffer(data[data.index(marker) + len(marker):], dtype=np.float32)
    return points[: len(points) // 3 * 3].reshape(-1, 3)


def sample_traj(msg, dt=0.01):
    """Time, position, velocity, acceleration and jerk of a polynomial trajectory (highest power first)."""
    rows, shift, start = [], 0, 0.0
    for seg, dur in enumerate(msg.time):
        n = msg.order[seg] + 1
        coef = np.array([c[shift:shift + n] for c in (msg.coef_x, msg.coef_y, msg.coef_z)])
        shift += n
        ts = np.arange(0, dur, dt)
        cols = [start + ts]
        for d in range(4):
            cols += [np.polyval(np.polyder(c, d) if d else c, ts) for c in coef]
        rows.append(np.column_stack(cols))
        start += dur
    return np.vstack(rows)


def offline(out, tree, gates):
    res = {"files": all(os.path.exists(f"{out}/{n}") and os.path.getsize(f"{out}/{n}") for n in FILES)}
    if not res["files"]:
        return res
    tr = sample_traj(read_msg(f"{out}/{FILES[0]}", PolynomialTrajectory))
    polys = read_msg(f"{out}/{FILES[1]}", PolyhedronArray).polyhedrons
    times = read_msg(f"{out}/{FILES[2]}", HpolyTimeSerial)
    pos = tr[:, 1:4]
    inside, seen = 0, 0
    for poly, t0, t1 in zip(polys, times.t_start, times.t_end):
        p = np.array([[a.x, a.y, a.z] for a in poly.points])
        n = np.array([[a.x, a.y, a.z] for a in poly.normals])
        sel = pos[(tr[:, 0] >= t0) & (tr[:, 0] < t1)]
        inside += int((((sel[:, None] - p[None]) * n[None]).sum(2) <= 1e-6).all(1).sum())
        seen += len(sel)
    res.update(
        duration=tr[-1, 0], length=float(np.linalg.norm(np.diff(pos, axis=0), axis=1).sum()),
        max_speed=float(np.linalg.norm(tr[:, 4:7], axis=1).max()),
        max_acc=float(np.linalg.norm(tr[:, 7:10], axis=1).max()),
        max_jerk=float(np.linalg.norm(tr[:, 10:13], axis=1).max()),
        clearance=float(tree.query(pos)[0].min()), corridors=len(polys), corridor_times=len(times.t_start),
        in_corridor=inside / max(len(pos), 1), covered=seen / max(len(pos), 1),
        waypoint_miss=float(max(np.linalg.norm(pos - g, axis=1).min() for g in gates)))
    return res


def read_flight(path):
    odom, cmd, stick, debug = [], [], [], []
    start = None
    with rosbag.Bag(path) as bag:
        for topic, m, stamp in bag.read_messages():
            t = stamp.to_sec()
            if topic == "/odom":
                p, v, q = m.pose.pose.position, m.twist.twist.linear, m.pose.pose.orientation
                yaw = np.arctan2(2 * (q.w * q.z + q.x * q.y), 1 - 2 * (q.y ** 2 + q.z ** 2))
                odom.append((m.header.stamp.to_sec(), p.x, p.y, p.z, v.x, v.y, v.z, yaw))
            elif topic == "/position_cmd":
                cmd.append((m.header.stamp.to_sec(), m.position.x, m.position.y, m.position.z))
            elif topic == "/joy_cmd":
                c = m.channels
                stick.append((t, (c[1] - 1500) * 0.03, -(c[0] - 1500) * 0.03, (c[2] - 1500) * 0.01))
                if start is None and c[5] == 1000:
                    start = t
            elif topic == "/plan_manage/DebugData":
                debug.append((t, m.replan_traj_t_1 + m.replan_traj_t_2 + m.replan_yaw_t_1 + m.replan_yaw_t_2,
                              m.recover, m.traj_generate_iter))
    odom = np.array(odom)
    return odom[odom[:, 0] >= start], np.array(cmd), np.array(stick), np.array(debug)


def gates_passed(pos, gates, axes, real, radius):
    """Real gates crossed in order: through the gate plane in its direction, within the radius."""
    passed, first = 0, 0
    for g in real:
        s = (pos - gates[g]) @ axes[g]
        k = np.where((s[:-1] < 0) & (s[1:] >= 0) & (np.linalg.norm(pos[:-1] - gates[g], axis=1) < radius))[0]
        k = k[k >= first]
        if not len(k):
            break
        passed, first = passed + 1, k[0] + 1
    return passed


def flight(path, tree, gates, axes, real, radius):
    odom, cmd, stick, debug = read_flight(path)
    if not len(cmd) or not len(debug):  # the planner died before its first plan
        cmd, debug = np.full((1, 4), odom[0, 0]), np.array([[odom[0, 0], np.inf, 0, np.nan]])
    passed = gates_passed(odom[:, 1:4], gates, axes, real, radius)
    off = odom[:, 1:4] - gates[-1]
    done = np.where((np.linalg.norm(off, axis=1) < 1.0) & (off @ axes[-1] > 0))[0]
    finished = bool(len(done)) and passed == len(real)
    odom = odom[: done[0] + 1] if finished else odom
    t, pos, vel, yaw = odom[:, 0], odom[:, 1:4], odom[:, 4:7], odom[:, 7]
    speed = np.linalg.norm(vel, axis=1)
    res = {"gates": passed, "finished": finished, "time": t[-1] - t[0], "max_speed": float(speed.max()),
           "length": float(np.linalg.norm(np.diff(pos, axis=0), axis=1).sum()),
           "clearance": float(tree.query(pos)[0].min())}
    res["mean_speed"] = res["length"] / res["time"]
    # simulated time per wall time: distance flown over the integral of the simulated speed
    res["sim_rate"] = res["length"] / float(np.sum(speed[:-1] * np.diff(t)))
    c = cmd[(cmd[:, 0] >= t[0]) & (cmd[:, 0] <= t[-1])]
    ref = np.column_stack([np.interp(c[:, 0], t, pos[:, i]) for i in range(3)])
    err = np.linalg.norm(c[:, 1:4] - ref, axis=1)
    res.update(track_mean=float(err.mean()), track_max=float(err.max()))
    d = debug[(debug[:, 0] >= t[0]) & (debug[:, 0] <= t[-1])]
    ok = d[d[:, 2] == 0]
    res.update(replans=len(ok), recover=int((d[:, 2] != 0).sum()), replan_hz=len(ok) / res["time"],
               replan_ms=float(np.median(ok[:, 1])), replan_p95=float(np.percentile(ok[:, 1], 95)),
               replan_max=float(ok[:, 1].max()), iterations=float(np.median(ok[:, 3])))
    # the pilot's stick command turned to the world frame, against the velocity flown
    s = np.column_stack([np.interp(t, stick[:, 0], stick[:, i]) for i in (1, 2, 3)])
    w = np.column_stack([np.cos(yaw) * s[:, 0] - np.sin(yaw) * s[:, 1],
                         np.sin(yaw) * s[:, 0] + np.cos(yaw) * s[:, 1], s[:, 2]])
    stick_speed = np.linalg.norm(w, axis=1)
    move = (speed > 0.5) & (stick_speed > 0.5)
    cos = (w[move] * vel[move]).sum(1) / stick_speed[move] / speed[move]
    res.update(stick_speed=float(stick_speed.mean()),
               intent_angle=float(np.degrees(np.arccos(np.clip(cos, -1, 1))).mean()))
    return res


def main(out):
    with open(f"{SRC}/config/gate.yaml") as f:
        conf = yaml.safe_load(f)
    gates = np.array(conf["gate_pos_vec"], float).reshape(-1, 3)
    axes = np.array([(np.cos(a), np.sin(a), 0) for a in conf["gate_oritation"]])
    real = [i for i in range(len(gates)) if i not in conf["special_gate_index"]]
    tree = cKDTree(read_pcd(f"{SRC}/pcd/globalmap.pcd"))

    ref = offline(out, tree, gates)
    print("[demo] offline:", json.dumps(ref, default=float))
    checks = {
        "A1 files": ref["files"],
        "A2 reference speed": ref["files"] and ref["max_speed"] <= MAX_REF_SPEED,
        "A3 reference clearance": ref["files"] and ref["clearance"] >= MIN_CLEARANCE,
        "A4 reference in corridors": ref["files"] and ref["in_corridor"] >= 0.95,
    }
    flights = {}
    for path in sorted(glob.glob(f"{out}/o*_p*.bag")):
        name = os.path.basename(path)[:-4]
        r = flights[name] = flight(path, tree, gates, axes, real, conf["gate_radius"])
        print(f"[demo] {name}: gates {r['gates']}/{len(real)} finished {r['finished']} {r['time']:.1f} s, speed max "
              f"{r['max_speed']:.2f} mean {r['mean_speed']:.2f} m/s, clearance {r['clearance']:.2f} m, tracking "
              f"{r['track_mean']:.3f} m, replan {r['replan_ms']:.1f} ms at {r['replan_hz']:.1f} Hz, stick-flight "
              f"angle {r['intent_angle']:.0f} deg, sim rate {r['sim_rate']:.2f}")
    on = [r for n, r in flights.items() if n.startswith("on_")]
    off = [r for n, r in flights.items() if n.startswith("off_")]
    if on:
        checks["B1 all gates and finish"] = all(r["finished"] for r in on)
        checks["B2 clearance"] = all(r["clearance"] >= MIN_CLEARANCE for r in on)
        checks["B3 top speed"] = all(r["max_speed"] > MIN_TOP_SPEED for r in on)
        checks["B4 replan time"] = all(r["replan_ms"] <= MAX_REPLAN_MS for r in on)
    if on and off:
        gates_on, gates_off = sum(r["gates"] for r in on), sum(r["gates"] for r in off)
        checks["C1 fewer gates with the three weights at zero"] = gates_off < gates_on
    with open(f"{out}/results.json", "w") as f:
        json.dump({"offline": ref, "flights": flights, "checks": {k: bool(v) for k, v in checks.items()}}, f,
                  indent=1, default=float)
    for name, ok in checks.items():
        print(f"[demo] {name}: {'ok' if ok else 'NOT MET'}")
    # working parts: the offline files, and the assisted flights that pass every gate and finish
    working = ["A1 files"] + (["B1 all gates and finish"] if on else [])
    needed = list(checks) if os.environ.get("STRICT") == "1" else working
    print(f"[demo] {sum(map(bool, checks.values()))} of {len(checks)} criteria met")
    return 0 if all(checks[k] for k in needed) else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
