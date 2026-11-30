"""Ride check on a synthetic car: four tyres (circles) under a box body with a low front lip, tilted on purpose."""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from birdaero import ride  # noqa: E402


def _tyre(cx, cz, r=0.33, w=0.24, n=72):
    return np.array([(cx + r * math.cos(a), r + r * math.sin(a), cz + z)
                     for a in np.linspace(0, 2 * np.pi, n, endpoint=False) for z in np.linspace(-w / 2, w / 2, 5)])


def _car(pitch_deg=0.0, roll_deg=0.0):
    P = [_tyre(0.95, 0.8), _tyre(0.95, -0.8), _tyre(3.75, 0.8), _tyre(3.75, -0.8)]
    X, Z = np.meshgrid(np.linspace(0, 4.7, 120), np.linspace(-0.95, 0.95, 40))
    P += [np.c_[X.ravel(), np.full(X.size, 0.16), Z.ravel()], np.c_[X.ravel(), np.full(X.size, 1.45), Z.ravel()],
          np.c_[np.full(40, 0.05), np.full(40, 0.07), np.linspace(-0.95, 0.95, 40)]]  # front lip
    P = np.vstack(P) - [2.35, 0, 0]
    a, b = math.radians(pitch_deg), math.radians(roll_deg)
    Rz = np.array([[math.cos(a), math.sin(a), 0], [-math.sin(a), math.cos(a), 0], [0, 0, 1]])
    Rx = np.array([[1, 0, 0], [0, math.cos(b), -math.sin(b)], [0, math.sin(b), math.cos(b)]])
    return P @ Rz.T @ Rx.T + [2.35, 0, 0]


def test_level():
    r = ride.check(_car())
    assert r['found'] == 4 and r['level']


def test_nose_up_and_down():
    r = ride.check(_car(0.5))
    assert r['found'] == 4 and not r['level'] and abs(r['pitch_deg'] - 0.5) < 0.02 and r['front_mm'] > 20
    r = ride.check(_car(-0.4))
    assert abs(r['pitch_deg'] + 0.4) < 0.02 and r['front_mm'] < -15
    assert ride.describe(r)[0] == 'WARNING'


def test_roll():
    r = ride.check(_car(0.0, 0.6))
    assert abs(abs(r['roll_deg']) - 0.6) < 0.03 and abs(r['side_mm']) > 10


if __name__ == '__main__':
    test_level(); test_nose_up_and_down(); test_roll(); print("ride: ok")
