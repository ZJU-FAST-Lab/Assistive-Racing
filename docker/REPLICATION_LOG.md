---
venue: ICRA
year: 2024
repo: ZJU-FAST-Lab__Assistive-Racing
url: https://github.com/ZJU-FAST-Lab/Assistive-Racing
commit: 7972c87
paper: A Trajectory-based Flight Assistive System for Novice Pilots in Drone Racing Scenario
languages: C++
ros: ROS 1 Noetic
upstream_docker: none
replication_files: Dockerfile, docker/ (run_demo.sh, flight_headless.launch, sim_pilot.py, evaluate.py)
base_image: osrf/ros:noetic-desktop-focal
gpu_required: "no"
data: bundled (point cloud map and gates of the authors' simulated course)
demo: "offline reference trajectory and corridors, then closed-loop flights in the authors' simulator with simulated pilots (our stand-in for joystick and person), with the assistance and with three of its weights set to zero (our ablation)"
run_command: "docker build -t assistive-racing . && docker run --rm assistive-racing"
result: partial
result_detail: "2 runs, both PASS: with assistance 10/10 flights pass the 9 gates and finish (top speed 4.2 to 10.3 m/s, at least 0.28 m from obstacles, median replan 1.4 to 1.8 ms); three weights at zero: 0/10 finish; reference trajectory 6.007 m/s maximum. The pilots are our scripts, so the human study is not confirmed; paper text not available, only its 6.0 m/s was known"
fixes: "rhoTup, a planner weight without value or default, set to 0 (without it 9 of 23 starts abort); folder plan_manage/offlines created; octomap installed (undeclared); messages built first; ROS packages from packages.ros.org; launch file without RViz and joystick"
image_size: 5.0 GB
build_minutes: 5
work_minutes: 75
date: "2026-12-24"
---

## Summary

The system lets a beginner fly a racing drone: the stick commands are followed only as far as a safe corridor and a
time-optimal reference trajectory allow. We ran the authors' planner, controller and simulator on their bundled course.

- With assistance, all five simulated pilots pass the 9 real gates and finish, in both runs (10 of 10 flights).
- With three weights of the planner set to zero (our ablation, not flying without help), no flight finishes (0 of 10, at
  most one gate).
- One planner weight (`rhoTup`) is never given a value. It holds whatever is in memory, and the planner aborted in 9 of
  23 starts. With a value it never aborted at the start.
- The planner uses four threads without locks. This probably caused two crashes in the middle of a flight (2 of 92
  flights).
- The pilots are scripts of ours. They say nothing about people, so the human study of the paper is **not** confirmed.
- We could not get the text of the paper. Only its headline speed (6.0 m/s) could be compared. Result: partial.

## Repository

- `map_generator`: offline step (reference trajectory, corridors), written to `plan_manage/offlines`.
- `plan_manage`, `traj_opt`, `plan_assist`: online planner at 20 Hz (position, progress along the reference, yaw).
- `uav_simulator`, `traj_server`: quadrotor, controller and trajectory sampling. A joystick is required.
- Issues: #1 (open) asks where to find the paper; #2 (closed) asks how its photos were made. Nothing about the code.

## Steps

1. **Paper.** Closed access. No public copy on arXiv, OpenAlex, Unpaywall or Semantic Scholar. Known numbers: 6.0 m/s
   top speed of a novice in the real race (abstract, README picture), and from an article of the motion-capture
   company NOKOV: five participants, all finished, all with top speeds above 3.0 m/s, the best with 6.0 m/s and a mean
   speed close to 3.0 m/s.
2. **Criterion, written before the first build** (`CRITERION.txt`, not changed):
   - A, offline: four files written; reference at most 6.3 m/s; at least 0.15 m from the map; at least 95 % inside its
     corridors.
   - B, assistance on, five pilots: all 9 real gates in order and finish; at least 0.15 m from the map; top speed above
     3.0 m/s; median replanning time at most 50 ms (the 20 Hz period of the code).
   - C, the three weights at zero: fewer gates in total than with assistance.
3. **Build.** First build failed: `racing_map.cpp:29: fatal error: octomap/octomap.h: No such file or directory`.
   octomap is not in the README or in `package.xml`. Installed.
4. **Offline step on a fresh clone.** `plan_manage/offlines` is not in the repository. The generator then prints
   `Finish writing msgs to binary`, but writes nothing (`wr_msg.hpp` does not check the file). The Dockerfile creates
   the folder.
5. **Pilot.** `docker/sim_pilot.py` publishes `sensor_msgs/Joy` with the axes of `blacksheep.yaml`. It steers straight
   at the next gate with reaction delay (0.30 to 0.50 s), direction noise (10 to 20 deg) and speed noise (10 to 20 %),
   at 3, 4, 5, 6 and 8 m/s. It does not know the map, the reference or the corridors. Yaw stick at zero.
6. **First flight: the planner aborted at the start** (Eigen assertion). In a debugger:
   - `rhoTup` is used in `uniform_minco_progress.cc:553` and `:571`, but it is in no YAML file and has no default in
     `config.hpp:98`. Six starts showed 4e-61, 7e+26, 1e-22, 2e-307, 1e+123 and -1e-44.
   - We think that with a huge value the optimiser fails. The planner then goes on without a new trajectory
     and stops at `plan_manage.cpp:739` (no trajectory yet) or `lc_yaw_traj_opt_varied.cc:378` (about 2 s later).
     Both stops were seen in the debugger; we did not record the value and the stop in the same start.
   - Eight starts of 6 s each: 3 aborts without a value, 0 with `rhoTup` = 0.
   - We set 0 in our launch file, because the starts with a tiny value work. The value that the authors used is not
     known. More tests are in "Tests of the planner node" below.
7. **Two full runs** of the final image, then one run with `rhoTup` = 1000 (assistance on only).
8. **Check of the pilots without any planner** (own idealised drone, not part of the demo): in 15 of 15 flights (three
   seeds per pilot) the pilot comes closer than 0.15 m to the map within 1.4 to 8.2 s, after at most one gate. So the
   pilots do need the help.

## Result

| Offline step | Ours | Limit in the authors' configuration |
|---|---|---|
| Maximum speed | 6.007 m/s | 6.0 m/s (also the top speed in the paper) |
| Maximum acceleration, jerk | 6.03 m/s², 10.0 m/s³ | 6.0, 10.0 |
| Length, duration | 140.3 m, 28.9 s | - |
| Distance to the map | 0.50 m | 0.15 m (drone radius) |
| Inside the 88 corridors | 100 % | - |

Flights with assistance (run 1 / run 2):

| Pilot | Gates | Time (s) | Top speed (m/s) | Mean speed (m/s) | Smallest distance to map (m) | Mean tracking error (m) | Median replan (ms) |
|---|---|---|---|---|---|---|---|
| 1 (3 m/s) | 9 / 9 | 52.3 / 49.2 | 4.23 / 4.23 | 2.68 / 2.86 | 0.37 / 0.42 | 0.037 / 0.037 | 1.5 / 1.4 |
| 2 (4 m/s) | 9 / 9 | 39.1 / 39.6 | 5.70 / 5.51 | 3.60 / 3.55 | 0.34 / 0.31 | 0.053 / 0.052 | 1.5 / 1.4 |
| 3 (5 m/s) | 9 / 9 | 31.0 / 31.2 | 6.44 / 6.57 | 4.49 / 4.45 | 0.52 / 0.46 | 0.069 / 0.069 | 1.6 / 1.5 |
| 4 (6 m/s) | 9 / 9 | 27.6 / 27.9 | 7.63 / 7.61 | 5.08 / 5.04 | 0.48 / 0.47 | 0.086 / 0.085 | 1.7 / 1.6 |
| 5 (8 m/s) | 9 / 9 | 22.2 / 22.3 | 10.27 / 10.30 | 6.41 / 6.38 | 0.28 / 0.28 | 0.131 / 0.133 | 1.6 / 1.8 |

The longest replan of these flights took 15 ms. The simulator kept real time (rate 1.00). The flown direction differs
from the stick direction by 24 to 31 degrees on average.

Paper and ours (different course, and scripts instead of people, so this is not a confirmation):

| | Real race (NOKOV article) | Ours, simulation |
|---|---|---|
| Pilots that finish | 5 of 5 | 5 of 5, twice |
| Top speeds | above 3.0, best 6.0 m/s | 4.2 to 10.3 m/s |

Three weights at zero: gates passed 0, 0, 1, 0, 0 in both runs, no finish.

```
[demo] on_p5: gates 9/9 finished True 22.3 s, speed max 10.30 mean 6.38 m/s, clearance 0.28 m, tracking 0.133 m, replan 1.8 ms at 20.0 Hz, stick-flight angle 24 deg, sim rate 1.00
[demo] off_p5: gates 0/9 finished False 152.7 s, speed max 14.70 mean 0.30 m/s, clearance 0.37 m, tracking 0.020 m, replan 2.8 ms at 0.2 Hz, stick-flight angle 95 deg, sim rate 0.99
[demo] RESULT: PASS
```

The last line is from the first version of the demo. The current one prints each criterion, with the same limits, and
flies pilots 1 and 5 by default.

## Tests of the planner node

Done after the two full runs, all in the same simulator. Each test build changes only the lines that are named.

**Starts without a value for `rhoTup`** (6 s each, pilot 1):

| Build | Aborts at the start |
|---|---|
| Released code, first series / second series | 3 of 8 / 6 of 15 |
| Released code that also prints the value | 8 of 15 |
| `double rhoTup = 0.0;` in `config.hpp:98`, no parameter | 0 of 15 |

- With the printed values: 4 starts had a value below 1e-31 in size, and none aborted. 11 had more than 1e12, and 8 of
  them aborted (the smallest was 1e79 in size).
- memcheck (valgrind) reports the use of an uninitialised value in the optimiser, created on the stack of `main`, where
  the configuration lives. `rhoTup` is the only parameter that the planner uses and that has no value: the other 31 that
  are missing in the YAML file are not used by any code.
- **Meaning.** The term (`TimeboundCostGrad`) penalises a progress time that leaves the current one by more than the
  horizon (2.5 s). Its neighbour `rhoTPositive`, which keeps the time positive, has 100000, so a large positive value
  seems likely. Our 0 switches the term off.
- **Effect of the value**, five pilots, two flights each, mean time to the finish and top speed:

| `rhoTup` | Pilot 1 | Pilot 2 | Pilot 3 | Pilot 4 | Pilot 5 |
|---|---|---|---|---|---|
| 0 | 49.3 s, 4.4 m/s | 39.1 s, 5.5 m/s | 31.1 s, 6.6 m/s | 27.8 s, 7.6 m/s | 22.3 s, 10.2 m/s |
| 100000 | 49.8 s, 4.5 m/s | 40.2 s, 5.6 m/s | 33.1 s, 6.1 m/s | 30.6 s, 7.2 m/s | 24.5 s, 8.5 m/s |

  All 20 flights pass the 9 gates and finish. With 1000, 25 of 27 flights finish; the other two are the crashes below.

**Two crashes in the middle of a flight.** Both in one run with `rhoTup` = 1000 (after 4 and 5 gates): `std::bad_alloc`
and `corrupted double-linked list`, so damaged memory. In all, 2 of 92 assisted flights with a value for `rhoTup` and the
released threads crashed (15 of the 92 with a much faster joystick message, 1000 Hz, to provoke it). 12 more flights of the same two pilots with 1000 did not crash, and neither did the 65 flights with 0 or 100000.

- `main.cpp:10` starts four callback threads, and the planner has no locks.
- helgrind (valgrind) reports a data race: `lc_traj_` is assigned in the replanning timer (`plan_manage.cpp:678`, `:654`)
  while the 100 Hz timer draws it (`:1125`).
- memcheck finds no read or write outside the arrays.
- With `ros::AsyncSpinner spinner(1)` helgrind reports no race in the data of the planner any more. The planner keeps
  its 20 Hz, and 30 of 30 flights finish (15 with the fast
  joystick message, 5 with the changes of the next paragraph). This is too few flights to prove that the crash is gone: 30 flights of the
  released code can also pass. We did not catch a crash in a debugger, so the cause is likely, not proven.
- Two more runs of this build are not counted, because two of our test scripts overlapped: the second one replaced the
  program file while the first run (under helgrind) was using it, which ended that run with a bus error, and the ROS master
  of the second run stopped, so its flight reached the time limit. Both were repeated and ended normally.

**Starting values in the yaw planner.** memcheck reports two more uninitialised values. The branch that sets
`yaw_finState` (`plan_manage.cpp:764`, `else if (i == N_1 - 1)`) can never be reached, because `if (i < N_1)` comes
first. In `lc_yaw_traj_opt_varied.cc:347` the three sums `integral_grad_J*_to_c` are not set to zero. We saw no effect of
them on the flights. A build with 0 as default, one thread and `i == N_1` finished 5 of 5 flights.

**Two points that make no visible difference** (five pilots, two flights each, all finish, same times within 2 %):

- `plan_manage.cpp:613` and `:629` add the acceleration where a product seems intended (`0.5 * dt * dt + a`). Line 613 is
  reached in every replan, line 629 in about 1 of 1000. It only changes the starting guess: with the product the median
  number of iterations is 44 to 57 instead of 58 to 62.
- The distances to the corridor (`uniform_minco_progress.h:119`, metres) are stored as integers, so the threshold of 0.1 m
  acts as 1 m.

## How to reproduce

```bash
git clone -b osrr-docker https://github.com/OpenSourceRoboticsRepos/ZJU-FAST-Lab__Assistive-Racing.git
cd ZJU-FAST-Lab__Assistive-Racing
docker build -t assistive-racing .
docker run --rm assistive-racing                                # pilots 1 and 5, about 8 minutes
docker run --rm -e PILOTS="1 2 3 4 5" assistive-racing          # all pilots, about 18 minutes
docker run --rm -e RHOTUP=100000 assistive-racing               # another value of rhoTup
# keep the bags and results.json; <out> must be writable for user id 1000
docker run --rm -v <out>:/out -e RACING_OUT=/out assistive-racing
```

The two-pilot demo took 7 min 47 s from a fresh clone and met 9 of 9 criteria, also with `--network none`.

The exit code asks only for the working parts (offline files, assisted flights that finish); `-e STRICT=1` asks for every
criterion.

## Limitations / notes

- **No human pilots and no joystick.** Our pilot is a stand-in, with values chosen by us.
- **The case with three weights at zero is our own ablation** (`pnlCone`, `rhoTProgress`, `rhoTrajProgress` = 0), not a mode of the
  authors. It is a weak baseline: the planner stops planning when the drone leaves the corridors, so the drone then
  stands still. It shows that the three terms are needed by this planner, not how a person would fly without help.
- The online speed limit of the released configuration is 15 m/s. This is why pilots 4 and 5 fly faster than 6.0 m/s.
- Gates: 8 of the 17 points in `gate.yaml` are marked as not real; we count the other 9.
- After the finish, the stop trajectory uses a fixed target (-6, 0, 1) (`plan_manage.cpp:472`), which belongs to
  another course. We do not judge the flight after the finish.
- Built with 2 jobs and run with `--cpus=2`, CPU only, on a busy computer: times are only indicative.
- `traj_server` is compiled with `-march=native`: build the image on the machine that runs it.

## Reviewer note (2026-12-24)

- All 20 flights were computed again from the recorded bags with a separate script (closest approach to each gate in order, speed over 10 samples, distance to the map points):
  9 of 9 gates in the 10 flights with assistance, at least 0.28 m from the map, 0 or 1 gates without the terms. Same numbers as above.
- Without the terms the drone also reaches speeds near 14.7 m/s and comes as close as 0.01 m to the map points before it stands still, so this case shows a planner that has lost its guidance, not
  a flight without help.
- `rhoTup` was read in the source: declared without a value (`config.hpp:98`), read with `getParam` from a parameter that no file sets (`:250`), used at `uniform_minco_progress.cc:553` and `:571`.
- The criterion file is older than the first build log. `partial`: the pilots are scripts, and the text of the paper was not available.
