"""Link historical HSC astrometry and the 2023 short arc, with holdout tests."""

import argparse
import csv
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy import units as u
from astropy.coordinates import get_body_barycentric, solar_system_ephemeris
from astropy.time import Time
from scipy.linalg import cholesky, solve_triangular
from scipy.optimize import least_squares

from orbit import GM, model, prepare_dynamics, propagate

RV_SCALE = 0.001


def elements(state, time):
    def sun(t):
        return get_body_barycentric(
            "sun", Time(t, format="jd", scale="tdb")
        ).xyz.to_value(u.au)

    p = state[:3] - sun(time)
    v = state[3:] - (sun(time + 0.01) - sun(time - 0.01)) / 0.02
    eps = np.deg2rad(23.439291111)
    rot = np.array(
        [[1, 0, 0], [0, np.cos(eps), np.sin(eps)], [0, -np.sin(eps), np.cos(eps)]]
    )
    p, v = rot @ p, rot @ v
    h = np.cross(p, v)
    e = np.cross(v, h) / GM - p / np.linalg.norm(p)
    a = 1 / (2 / np.linalg.norm(p) - v @ v / GM)
    return np.array(
        [
            a,
            np.linalg.norm(e),
            np.rad2deg(np.arccos(h[2] / np.linalg.norm(h))),
            a * (1 - np.linalg.norm(e)),
            a * (1 + np.linalg.norm(e)),
        ]
    )
