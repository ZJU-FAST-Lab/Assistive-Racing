#!/bin/bash
# Offline step, flights of the simulated pilots with and without assistance, evaluation. See the Dockerfile header.
# Meant for a fresh container, where plan_manage/offlines is empty.
set -eo pipefail
. /catkin_ws/devel/setup.bash
OUT=${RACING_OUT:-$(mktemp -d)}
PILOTS=${PILOTS:-1 5}
ASSIST=${ASSIST:-on off}
mkdir -p "$OUT"
export ROS_LOG_DIR="$OUT/ros_log"
# everything runs in this container: works also without a network (docker run --network none)
export ROS_HOSTNAME=localhost ROS_MASTER_URI=http://localhost:11311

fail() {
    echo "[demo] ERROR: $1"
    tail -n 20 "$2"
    exit 1
}

# interrupt a launch and wait for its end, at most 60 s
stop() {
    kill -INT "$1" 2> /dev/null || true
    for _ in $(seq 120); do
        if ! kill -0 "$1" 2> /dev/null; then break; fi
        sleep 0.5
    done
    kill -KILL "$1" 2> /dev/null || true
    wait "$1" || true
}

roscore > "$OUT/roscore.log" 2>&1 &
CORE=$!
for _ in $(seq 60); do
    if timeout 10 rostopic list > /dev/null 2>&1; then break; fi
    if ! kill -0 $CORE 2> /dev/null; then fail "roscore stopped" "$OUT/roscore.log"; fi
    sleep 0.5
done
timeout 10 rostopic list > /dev/null 2>&1 || fail "roscore does not answer" "$OUT/roscore.log"

echo "[demo] offline step"
roslaunch map_generator offline_generate.launch > "$OUT/offline.log" 2>&1 &
JOB=$!
# the node keeps publishing for RViz; stop it when it says that the last file is written (or after 120 s)
for _ in $(seq 240); do
    if grep -q "Finish writing map clouds to binary" "$OUT/offline.log"; then break; fi
    sleep 0.5
done
sleep 1
stop $JOB
grep -q "Finish writing map clouds to binary" "$OUT/offline.log" \
    || fail "the offline step did not finish" "$OUT/offline.log"
cp /catkin_ws/src/plan_manage/offlines/*.bin "$OUT"/

for mode in $ASSIST; do
    flag=true
    if [ "$mode" = off ]; then flag=false; fi
    for pilot in $PILOTS; do
        name="${mode}_p${pilot}"
        timeout 20 rosparam delete /plan_manage > /dev/null 2>&1 || true
        roslaunch /demo/flight_headless.launch assist:=$flag rhotup:="${RHOTUP:-0.0}" bag:="$OUT/$name.bag" \
            > "$OUT/$name.log" 2>&1 &
        JOB=$!
        echo "[demo] flight $name"
        timeout -k 10 240 python3 /demo/sim_pilot.py --pilot "$pilot" || echo "[demo] pilot ended with an error"
        stop $JOB
    done
done
stop $CORE

python3 /demo/evaluate.py "$OUT"
