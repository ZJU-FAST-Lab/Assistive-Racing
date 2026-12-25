#!/usr/bin/env python3
"""STAND-IN for the joystick and the person: a simulated novice pilot (not the authors' code).

It publishes sensor_msgs/Joy on /joy with the axis layout of the authors' blacksheep.yaml, and it only uses what a
first-person view shows: the next gate (/circle_odom) and the drone's own pose, both seen after a reaction delay.
It steers in a straight line to the centre of the next gate at a preferred speed, with random errors in direction and
speed. It does not know the map, the reference trajectory or the corridors.

Axes (blacksheep.yaml, RC.cpp): v_forward = -15 a2, v_left = 15 a1, v_up = -5 a0 [m/s], yaw stick a3 = 0
(yaw is planned by the system), a5 = -1 starts the flight.
"""
import argparse
import collections
import math

import numpy as np
import rospy
from geometry_msgs.msg import PoseStamped
from nav_msgs.msg import Odometry
from sensor_msgs.msg import Joy

# speed [m/s], reaction delay [s], direction noise [deg], speed noise [-]
PILOTS = {
    1: (3.0, 0.50, 20.0, 0.20),
    2: (4.0, 0.45, 20.0, 0.20),
    3: (5.0, 0.40, 15.0, 0.20),
    4: (6.0, 0.35, 15.0, 0.15),
    5: (8.0, 0.30, 10.0, 0.10),
}
RATE = 50.0
NOISE_TAU = 0.5  # correlation time of the hand errors [s]
VX, VY, VZ = 15.0, 15.0, 5.0  # rc_vel*_max of planner_params.yaml


class Pilot:
    def __init__(self, number, max_time):
        self.speed, self.delay, ang, self.sp_noise = PILOTS[number]
        self.ang = math.radians(ang)
        self.rng = np.random.default_rng(100 + number)
        self.noise = np.zeros(3)  # horizontal angle, vertical angle, speed (unit variance)
        self.views = collections.deque()
        self.gate = None
        self.now = None
        self.direction = np.array([1.0, 0.0, 0.0])
        gates = np.array(rospy.get_param("/plan_manage/gate_pos_vec")).reshape(-1, 3)
        yaw = rospy.get_param("/plan_manage/gate_oritation")[-1]
        self.last_gate = gates[-1]
        self.last_axis = np.array([math.cos(yaw), math.sin(yaw), 0.0])
        self.max_time = max_time
        self.pub = rospy.Publisher("/joy", Joy, queue_size=1)
        rospy.Subscriber("/circle_odom", PoseStamped, self.on_gate, queue_size=1)
        rospy.Subscriber("/odom", Odometry, self.on_odom, queue_size=1)

    def on_gate(self, msg):
        p = msg.pose.position
        self.gate = np.array([p.x, p.y, p.z])

    def on_odom(self, msg):
        p, q = msg.pose.pose.position, msg.pose.pose.orientation
        yaw = math.atan2(2 * (q.w * q.z + q.x * q.y), 1 - 2 * (q.y * q.y + q.z * q.z))
        self.now = (np.array([p.x, p.y, p.z]), yaw)

    def send(self, v_body, start):
        axes = [0.0] * 8
        axes[0] = float(np.clip(-v_body[2] / VZ, -1, 1))
        axes[1] = float(np.clip(v_body[1] / VY, -1, 1))
        axes[2] = float(np.clip(-v_body[0] / VX, -1, 1))
        axes[5] = -1.0 if start else 0.0
        msg = Joy(axes=axes, buttons=[0] * 4)
        msg.header.stamp = rospy.Time.now()
        self.pub.publish(msg)

    def command(self, t):
        """Velocity command in the yaw frame from the delayed view."""
        self.views.append((t, self.gate, *self.now))
        while len(self.views) > 1 and self.views[1][0] <= t - self.delay:
            self.views.popleft()
        _, gate, pos, yaw = self.views[0]
        to_gate = gate - pos
        if np.linalg.norm(to_gate) > 0.5:
            c, s = math.cos(yaw), math.sin(yaw)
            body = np.array([c * to_gate[0] + s * to_gate[1], -s * to_gate[0] + c * to_gate[1], to_gate[2]])
            self.direction = body / np.linalg.norm(body)
        a = 1.0 / (RATE * NOISE_TAU)
        self.noise += -a * self.noise + math.sqrt(2 * a) * self.rng.standard_normal(3)
        heading = math.atan2(self.direction[1], self.direction[0]) + self.ang * self.noise[0]
        climb = math.asin(np.clip(self.direction[2], -1, 1)) + self.ang * self.noise[1]
        speed = max(0.0, self.speed * (1 + self.sp_noise * self.noise[2]))
        return speed * np.array([math.cos(climb) * math.cos(heading), math.cos(climb) * math.sin(heading),
                                 math.sin(climb)])

    def run(self):
        rate = rospy.Rate(RATE)
        while not rospy.is_shutdown() and (self.gate is None or self.now is None):
            rate.sleep()
        hold = rospy.Time.now()
        while not rospy.is_shutdown() and (rospy.Time.now() - hold).to_sec() < 3.0:
            self.send(np.zeros(3), False)
            rate.sleep()
        start = rospy.Time.now()
        while not rospy.is_shutdown():
            t = (rospy.Time.now() - start).to_sec()
            if t > self.max_time:
                print("[pilot] time limit", flush=True)
                break
            offset = self.now[0] - self.last_gate
            if np.linalg.norm(offset) < 1.0 and offset @ self.last_axis > 0:
                print("[pilot] finish after %.2f s" % t, flush=True)
                break
            self.send(self.command(t), True)
            rate.sleep()
        end = rospy.Time.now()
        while not rospy.is_shutdown() and (rospy.Time.now() - end).to_sec() < 2.0:
            self.send(np.zeros(3), True)
            rate.sleep()


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--pilot", type=int, choices=sorted(PILOTS), required=True)
    parser.add_argument("--max-time", type=float, default=150.0)
    args = parser.parse_args()
    rospy.init_node("sim_pilot")
    while not rospy.is_shutdown() and not rospy.has_param("/plan_manage/gate_oritation"):
        rospy.sleep(0.2)
    Pilot(args.pilot, args.max_time).run()
