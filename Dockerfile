# Assistive-Racing (Zhong et al., "A Trajectory-based Flight Assistive System for Novice Pilots in Drone Racing
# Scenario", ICRA 2024) on ROS 1 Noetic / Ubuntu 20.04, CPU only, headless.
#
# Build:   docker build -t assistive-racing .
#
# Demo:    1. offline_generate.launch of the authors: reference trajectory and flight corridors for the bundled map
#          2. closed-loop flights (planner, trajectory server, controller and simulator of the authors) with
#             SIMULATED pilots, once with the assistance and once with three of its weights set to zero (our ablation)
#          3. evaluation: one line per flight and one line per criterion
#          docker run --rm assistive-racing                              # two pilots
#          docker run --rm -e PILOTS="1 2 3 4 5" assistive-racing        # all five pilots
#          docker run --rm -v <out>:/out -e RACING_OUT=/out assistive-racing     # keep the bags and results.json
#          env: PILOTS (default "1 5", the slowest and the fastest), ASSIST (default "on off"), RACING_OUT (default a
#               fresh temporary dir), RHOTUP (default 0, see docker/flight_headless.launch),
#               STRICT=1 (the exit code asks for every criterion, not only for the working parts)
#
# The joystick and the person are replaced by docker/sim_pilot.py. It is a stand-in, not the authors' code, and says
# nothing about human pilots.

FROM osrf/ros:noetic-desktop-focal

ENV DEBIAN_FRONTEND=noninteractive

# The image's ROS apt source (snapshots.ros.org) answers 403 Forbidden: use packages.ros.org with the current key.
RUN rm -f /etc/apt/sources.list.d/ros1-snapshots.list \
    && printf 'Acquire::Retries "10";\n' > /etc/apt/apt.conf.d/80retries \
    && apt-get update && apt-get install -y --no-install-recommends curl ca-certificates \
    && curl -fsSL --retry 10 https://raw.githubusercontent.com/ros/rosdistro/master/ros.key \
       -o /usr/share/keyrings/ros-archive-keyring.gpg \
    && echo "deb [signed-by=/usr/share/keyrings/ros-archive-keyring.gpg] http://packages.ros.org/ros/ubuntu focal main" \
       > /etc/apt/sources.list.d/ros1-latest.list

RUN apt-get update && apt-get install -y --no-install-recommends \
        ros-noetic-pcl-ros ros-noetic-pcl-conversions \
    && rm -rf /var/lib/apt/lists/*

RUN apt-get update && apt-get install -y --no-install-recommends \
        ros-noetic-mavros ros-noetic-mavros-msgs ros-noetic-joy ros-noetic-octomap \
        libarmadillo-dev qtbase5-dev python3-numpy python3-scipy \
    && rm -rf /var/lib/apt/lists/*

COPY src /catkin_ws/src
# The offline generator does not create plan_manage/offlines: without the folder it reports success but writes nothing.
# The messages are built first: most packages use them without declaring the dependency (add_dependencies).
RUN . /opt/ros/noetic/setup.sh && cd /catkin_ws \
    && catkin_make -j2 quadrotor_msgs_generate_messages decomp_ros_msgs_generate_messages \
    && catkin_make -j2 \
    && mkdir -p /catkin_ws/src/plan_manage/offlines

COPY docker /demo
RUN useradd -m -u 1000 racer && chown racer /catkin_ws/src/plan_manage/offlines && chmod +x /demo/*.py /demo/*.sh
ENV ROSCONSOLE_STDOUT_LINE_BUFFERED=1 PYTHONUNBUFFERED=1
USER racer
CMD ["/demo/run_demo.sh"]
