#!/usr/bin/env python3
"""Pointwise one-tori on Y5: the fifteen weight planes of size at most 22."""

from argparse import ArgumentParser
from collections import Counter
from itertools import combinations
from pathlib import Path
import json
import sympy as S
import flint

from verify_fivefold_projective_planes import W, dot, normal, spans_plane
from verify_fivefold_torus_exhaustion import jacobi, CERTIFICATE
from verify_intrinsic_orbit_action import lie_actions, pullback
from verify_fivefold_plane_regular import X, verify_cover, section
from verify_fivefold_plane_algebroid import transform, prove, rk
from verify_fivefold_plane_pivots import raw, span, bracket2, F
from verify_fivefold_nonvertical_e5 import at, orbit, evaluate
from verify_fivefold_jump_sextics import tensor_matrix, chart
from verify_fivefold_plane_values import forms, coefficients, convert

DEST = CERTIFICATE.with_name("fivefold_fixed_planes.json")


def indices(n):
    return [i for i, w in enumerate(W) if not dot(n, w)]


def planes():
    normals = set()
    for a, b in combinations(sorted(set(W)), 2):
        g = normal((0, 0, 0), a, b)
        if not any(g):
            continue
        i, j = sorted(map(abs, g[:2]), reverse=True)
        normals.add((i, j, abs(g[2])))
    return sorted(normals, key=lambda n: (len(indices(n)), n))


NN = planes()

FIXES = {
    14: [
        {70: 1, 35: 0},
        {70: 0, 72: 1, 37: 0},
        {70: 0, 72: 0, 35: 1, 32: 0},
        {70: 0, 72: 0, 35: 0, 67: 1, 32: 0},
        {70: 0, 72: 0, 35: 1, 67: -1},
        {70: 0, 72: 0, 35: 0, 67: 0, 37: 1},
        {70: 0, 72: 0, 35: 0, 67: 0, 37: 0, 32: 1},
    ],
    11: [{26: 1, 32: 0}],
    13: [
        {114: 1, 120: 0},
        {114: 0, 120: 0, 1: 1, 5: 0},
        {114: 0, 120: 0, 1: 0, 5: 0, 22: 1, 31: 0},
    ],
}
GRAPHS = {
    "10.0": "{2: x2, 12: (x107**3*x82**2 - x107**3*x95**2 - 2*x107**2*x82**2*x89 - 2*x107**2*x82*x89*x95 + 12*x107**2*x89*x95**2 + 4*x107*x82*x89**2*x95 - 44*x107*x89**2*x95**2 + 48*x89**3*x95**2)/(x107**4 - 10*x107**3*x89 + 25*x107**2*x89**2), 19: (x107*x95 - 2*x89*x95)/x107, 40: (x107**2*x82**2 - x107**2*x95**2 - 2*x107*x82*x89*x95 + 10*x107*x89*x95**2 - 24*x89**2*x95**2)/(x107**3 - 10*x107**2*x89 + 25*x107*x89**2), 52: -x95, 62: (-x107*x95 + 2*x89*x95)/x107, 69: x107 - 2*x89, 71: (-x107**2*x82**2*x89 + x107**2*x89*x95**2 + 2*x107*x82*x89**2*x95 - 10*x107*x89**2*x95**2 + 24*x89**3*x95**2)/(x107**4 - 10*x107**3*x89 + 25*x107**2*x89**2), 77: (x107*x82 - 2*x89*x95)/x107, 82: x82, 89: x89, 95: x95, 107: x107}",
    "11.0.0": "{12: -x71*x93/(x93 - x95), 19: x93, 26: 1, 38: (-4*x71*x93 + x71*x95)/(x93 - x95), 40: (-x71*x93 - x71*x95)/(x93 - x95), 45: 7*x93 - 2*x95, 52: -2*x93 - x95, 62: -x93, 71: x71, 77: -2*x93 + x95, 82: -x95, 93: x93, 95: x95}",
    "11.0.1": "{12: (3*x71*x93 - x71*x95)/(x93 - x95), 19: -7*x93 + 2*x95, 26: 1, 40: (-x71*x93 - x71*x95)/(x93 - x95), 45: -x93, 52: -2*x93 - x95, 62: -x93, 71: x71, 77: -2*x93 + x95, 82: -x95, 93: x93, 95: x95}",
    "11.0.2": "{12: -x71*x93/(x93 - x95), 19: x93, 26: 1, 40: (3*x71*x93 - 2*x71*x95)/(x93 - x95), 45: -x93, 52: 6*x93 - 3*x95, 62: -x93, 71: x71, 77: -2*x93 + x95, 82: -x95, 93: x93, 95: x95}",
    "11.0.3": "{12: 2*x71*x93/(2*x93 + x95), 19: x93, 26: 1, 40: (2*x71*x93 + 2*x71*x95)/(2*x93 + x95), 45: -x93, 52: -2*x93 - x95, 62: -x93, 71: x71, 77: 2*x93, 82: -x95, 93: x93, 95: x95}",
    "12.10": "{17: -x82**2/(2*x84), 19: -x82/2, 61: -x82**2/x84, 62: -x82, 70: x70, 77: x82/2, 79: x84/2, 82: x82, 84: x84}",
    "12.11": "{17: x61/5, 19: x95/4, 25: -3*x61/5, 28: -3*x61/5, 30: 6*x61/5, 36: -4*x37*x61/(5*x95), 37: x37, 45: 3*x95/4, 52: x95/2, 61: x61, 62: -x95/4, 77: x95/2, 82: x95, 93: -3*x95/4, 95: x95}",
    "12.12": "{17: (x61*x93 + x61*x95)/(3*x93 - x95), 25: -2*x61*x93/(3*x93 - x95), 28: -2*x61*x93/(3*x93 - x95), 30: (3*x61*x93 - 3*x61*x95)/(3*x93 - x95), 36: x36, 45: -x93, 52: -3*x93/2 + x95/2, 61: x61, 77: -x93/2 - x95/2, 82: -3*x93/2 + x95/2, 93: x93, 95: x95}",
    "12.13": "{17: -3*x30/2 + 2*x61, 25: -x30/2, 28: -x30/2, 30: x30, 36: x36, 45: -x93, 52: -2*x61*x93/x30, 61: x61, 77: (3*x30*x93 - 4*x61*x93)/x30, 82: -2*x61*x93/x30, 93: x93, 95: (-2*x30*x93 + 2*x61*x93)/x30}",
    "12.22": "{17: x61/5, 19: x95/4, 25: -3*x61/5, 28: -3*x61/5, 30: 6*x61/5, 45: 3*x95/4, 52: x95/2, 61: x61, 62: -x95/4, 70: x70, 77: x95/2, 82: x95, 93: -3*x95/4, 95: x95}",
    "12.24": "{17: -x61, 19: x95/3, 30: 3*x61, 36: -3*x37*x61/x95, 37: x37, 52: x95, 61: x61, 62: -x95/3, 77: -x95/3, 79: x95**2/(9*x61), 82: x95/3, 84: -x95**2/(9*x61), 95: x95, 117: -x95**2/(3*x61)}",
    "12.5": "{17: -2*x82**2/x84, 19: -2*x82, 36: x36, 37: x36*x84/x82, 61: -x82**2/x84, 62: -x82, 77: 2*x82, 79: 2*x84, 82: x82, 84: x84}",
    "13.0.0": "{12: x40/2, 19: 2*x95/5, 38: x38, 40: x40, 45: x95/5, 52: -3*x95/5, 62: -2*x95/5, 77: x95/5, 82: x95/5, 93: (8*x38*x95 - x40*x95)/(5*x40), 95: x95, 114: 1}",
    "13.0.1": "{12: x40/2 + x71/2, 40: x40, 71: x71, 114: 1}",
    "13.1.0": "{1: 1, 12: x12, 22: x22, 40: x40}",
    "13.1.1": "{1: 1, 12: x40/2, 19: 2*x95/3, 22: x22, 40: x40, 45: -x95/3, 52: -5*x95/3, 62: -2*x95/3, 77: -x95/3, 82: -x95/3, 93: x95/3, 95: x95}",
    "13.1.10": "{1: 1, 12: x40, 19: 4*x22*x93 + 2*x93, 22: x22, 31: (4*x22**2*x93 + 8*x22*x93)/x40, 40: x40, 45: -x93, 52: -4*x22*x93 - 5*x93, 62: -4*x22*x93 - 6*x93, 69: (-16*x22**2*x93**2 - 32*x22*x93**2)/x40, 77: -x93, 82: -x93, 93: x93, 95: 4*x22*x93 + 3*x93, 107: (-16*x22**2*x93**2 - 32*x22*x93**2)/x40}",
    "13.1.11": "{1: 1, 19: -2*x95/(4*x22 + 9), 22: x22, 31: (4*x22**2*x95 + 24*x22*x95 + 32*x95)/(4*x22*x40 + 9*x40), 40: x40, 45: -3*x95/(4*x22 + 9), 52: (-4*x22*x95 - 15*x95)/(4*x22 + 9), 62: -2*x95/(4*x22 + 9), 77: -3*x95/(4*x22 + 9), 82: -3*x95/(4*x22 + 9), 93: 3*x95/(4*x22 + 9), 95: x95, 107: (-16*x22**2*x95**2 - 96*x22*x95**2 - 128*x95**2)/(16*x22**2*x40 + 72*x22*x40 + 81*x40)}",
    "13.1.2": "{1: 1, 12: x40/2 - x71/2, 38: 2*x71, 40: x40, 71: x71}",
    "13.1.3": "{1: 1, 12: (-3*x40*x62 + 2*x40*x95)/(8*x95), 19: 2*x95/3, 40: x40, 45: -x95/3, 52: -5*x95/3, 62: x62, 77: -x95/3, 82: -x95/3, 93: x95/3, 95: x95}",
    "13.1.4": "{1: 1, 12: (-4*x22**2*x95 - 12*x22*x95 - 8*x95)/x31, 19: -4*x22*x95 - 6*x95, 22: x22, 31: x31, 45: -3*x95, 52: x95, 62: 4*x22*x95 + 6*x95, 69: 4*x31*x95, 77: -3*x95, 82: -3*x95, 93: 3*x95, 95: x95}",
    "13.1.5": "{1: 1, 12: x40/4, 19: 2*x95/5, 22: x22, 31: (16*x22*x95 + 32*x95)/(5*x40), 40: x40, 45: x95/5, 52: -11*x95/5, 62: -2*x95/5, 77: x95/5, 82: x95/5, 93: -x95/5, 95: x95}",
    "13.1.6": "{1: 1, 12: (2*x40*x93 - 2*x40*x95)/(x93 - 3*x95), 19: -x93 + x95, 22: -1, 40: x40, 45: -x93, 52: x93 - 2*x95, 62: x93 - x95, 77: -x93, 82: -x93, 93: x93, 95: x95}",
    "13.1.7": "{1: 1, 12: x12, 19: x93/2 + x95/2, 22: -2, 40: (-x12*x93 + 3*x12*x95)/(x93 + x95), 45: -x93, 52: x93 - 2*x95, 62: -x93/2 - x95/2, 77: -x93, 82: -x93, 93: x93, 95: x95}",
    "13.1.8": "{1: 1, 12: (7*x40*x93 + 3*x40*x95)/(8*x93 + 8*x95), 19: x93/2 + x95/2, 22: -4, 40: x40, 45: -x93, 52: -2*x93 - x95, 62: -5*x93/4 - x95/4, 77: -x93, 82: -x93, 93: x93, 95: x95}",
    "13.1.9": "{1: 1, 12: x12, 19: -x93 + x95, 22: -2, 40: (-4*x12*x93 - 4*x12*x95)/(x93 - 3*x95), 45: -x93, 52: -2*x93 - x95, 62: -x93/2 - x95/2, 77: -x93, 82: -x93, 93: x93, 95: x95}",
    "13.2.0": "{12: x40/2 - x71/2, 22: 1, 38: -2*x71, 40: x40, 71: x71}",
    "13.2.1": "{12: x12, 19: 2*x93, 22: 1, 40: x40, 45: -x93, 52: -5*x93, 62: -2*x93, 77: -x93, 82: -x93, 93: x93, 95: (-5*x12*x93 + 4*x40*x93)/x12}",
    "14.0.0": "{32: x32, 67: x67, 70: 1}",
    "14.0.1": "{67: x67, 70: 1, 87: x87}",
    "14.0.2": "{19: x95/4, 45: 3*x95/4, 52: x95/2, 62: -x95/4, 70: 1, 77: x95/2, 82: x95, 93: -3*x95/4, 95: x95}",
    "14.0.3": "{70: 1, 80: -x98, 87: x87, 98: x98}",
    "14.0.4": "{70: 1, 80: x80, 98: x98}",
    "14.0.5": "{67: x67, 70: 1, 77: x67*x80, 80: x80}",
    "14.1.0": "{19: x95/5, 45: 2*x95/5, 52: -x95/5, 62: x62, 72: 1, 77: 3*x95/5, 82: x95/5, 93: -2*x95/5, 95: x95}",
    "14.2.0": "{14: -10*x91/7, 27: -x91/2, 35: 1, 42: -2*x91, 47: x91, 67: 2/7, 91: x91}",
    "14.2.1": "{14: -x91/4, 35: 1, 42: -x91/2, 47: -x91/2, 67: -2/3, 91: x91}",
    "14.2.10": "{19: x95/5, 35: 1, 45: x45, 52: -x95/5, 62: -x95/5, 77: 3*x95/5, 82: x95/5, 93: -2*x95/5, 95: x95}",
    "14.2.11": "{14: -x91/7, 19: x95/5, 27: x91/7, 35: 1, 42: -5*x91/7, 45: 2*x95/5, 47: -2*x91/7, 52: -x95/5, 62: -x95/5, 67: -1, 77: 3*x95/5, 82: x95/5, 91: x91, 93: -2*x95/5, 95: x95}",
    "14.2.12": "{19: -4*x93/3 - x95/3, 35: 1, 45: -x93, 52: 4*x93/3 + x95/3, 62: 4*x93/3 + x95/3, 67: 2, 77: -2*x93/3 + x95/3, 82: -4*x93/3 - x95/3, 93: x93, 95: x95}",
    "14.2.13": "{19: x93/3 + x95/3, 35: 1, 45: -x93/6 + x95/3, 52: -x93/3 - x95/3, 62: -x93/3 - x95/3, 67: 2, 77: -2*x93/3 + x95/3, 82: x93/3 + x95/3, 93: x93, 95: x95}",
    "14.2.2": "{14: -x91/4, 27: -2*x91, 35: 1, 42: -x91/2, 47: -x91/2, 67: 2, 91: x91}",
    "14.2.3": "{35: 1, 47: x47}",
    "14.2.4": "{14: -x91, 27: x91, 35: 1, 42: x91, 47: 8*x91/5, 67: 5, 91: x91}",
    "14.2.5": "{14: x91/2, 27: -x91/2, 35: 1, 42: x91, 47: x91, 67: 2, 91: x91}",
    "14.2.6": "{14: x47/2, 27: -x47/2, 35: 1, 42: 5*x47/2, 47: x47, 67: -1, 91: x91}",
    "14.2.7": "{19: x95/5, 35: 1, 45: 2*x95/5, 52: -x95/5, 62: -x95/5, 67: x67, 77: 3*x95/5, 82: x95/5, 93: -2*x95/5, 95: x95}",
    "14.2.8": "{19: 2*x93 + x95, 35: 1, 45: 3*x93/2 + x95, 52: -2*x93 - x95, 62: -2*x93 - x95, 67: 4, 77: -4*x93 - x95, 82: 2*x93 + x95, 93: x93, 95: x95}",
    "14.2.9": "{19: 2*x93 + x95, 35: 1, 45: -x93, 52: -2*x93 - x95, 62: -2*x93 - x95, 67: 1, 77: x93 + x95, 82: 2*x93 + x95, 93: x93, 95: x95}",
    "14.3.0": "{14: x14, 67: 1}",
    "14.3.1": "{67: 1, 87: x87}",
    "14.3.2": "{19: x95/5, 45: 2*x95/5, 52: -x95/5, 62: -x95/5, 67: 1, 77: x77, 82: x95/5, 93: -2*x95/5, 95: x95}",
    "14.4.0": "{14: x47/2, 27: -x47/2, 32: x32, 35: 1, 42: 5*x47/2, 47: x47, 67: -1, 91: x91}",
    "14.4.1": "{14: -x91/7, 19: x95/5, 27: x91/7, 35: 1, 42: -5*x91/7, 45: 2*x95/5, 47: -2*x91/7, 52: -x95/5, 62: -x95/5, 67: -1, 77: 3*x95/5, 82: x95/5, 91: x91, 93: -2*x95/5, 95: x95}",
    "14.5.0": "{14: 2*x42 - x47 + x91, 27: x42/2 + x91/2, 32: -5*x42**2/2 - 3*x42*x47/2 - 4*x42*x91 + x47**2 - x47*x91/2 - 3*x91**2/2, 37: 1, 42: x42, 47: x47, 91: x91}",
    "14.5.1": "{14: x47/2, 27: x27, 32: -7*x27*x47/4 - x27*x91/2 - 7*x47**2/8 - x47*x91/4, 37: 1, 42: 3*x47/4 - x91/2, 47: x47, 91: x91}",
    "14.5.2": "{14: -x91/7, 19: x95/4, 27: x91/7, 37: 1, 42: -5*x91/7, 45: 3*x95/4, 47: -2*x91/7, 52: x95/2, 62: -x95/4, 77: x95/2, 82: x95, 91: x91, 93: -3*x95/4, 95: x95}",
    "14.6.0": "{14: x47/2, 27: x27, 32: 1, 42: -x47 - x91, 47: x47, 91: x91}",
    "14.6.1": "{14: x14, 27: -x47/2, 32: 1, 42: -x47 - x91, 47: x47, 91: x91}",
    "14.6.2": "{14: -x42/2 - x91/2, 27: x42/2 + x91/2, 32: 1, 42: x42, 47: x47, 91: x91}",
    "14.6.3": "{14: x47/2, 27: -x47/2, 32: 1, 42: x42, 47: x47, 91: x91}",
    "14.6.4": "{14: (x82*x91 + x91*x95)/(11*x82 - x95), 19: x82/4 + x95/4, 27: (-x82*x91 - x91*x95)/(11*x82 - x95), 32: 1, 42: (-x82*x91 + 3*x91*x95)/(11*x82 - x95), 45: x82/4 + x95/4, 47: (2*x82*x91 + 2*x91*x95)/(11*x82 - x95), 52: x82/2 - x95/2, 62: -x82/4 - x95/4, 77: -x82/2 + x95/2, 82: x82, 91: x91, 93: 11*x82/4 + 3*x95/4, 95: x95}",
    "14.6.5": "{14: x47/2, 19: -x93, 27: 13*x47/2 + 2*x91, 32: 1, 42: -x47 - x91, 45: -x93, 47: x47, 52: (-3*x47*x93 - 2*x91*x93)/x47, 62: (-13*x47*x93 - 4*x91*x93)/x47, 77: (3*x47*x93 + 2*x91*x93)/x47, 82: (-5*x47*x93 - 2*x91*x93)/x47, 91: x91, 93: x93, 95: (x47*x93 + 2*x91*x93)/x47}",
    "14.6.6": "{14: -x91*x93/(x93 - x95), 19: -x93, 27: x91*x93/(x93 - x95), 32: 1, 42: (x91*x93 + x91*x95)/(x93 - x95), 45: -x93, 47: (4*x91*x93 + x91*x95)/(x93 - x95), 52: -2*x93 - x95, 62: x93, 77: 2*x93 + x95, 82: 2*x93, 91: x91, 93: x93, 95: x95}",
    "14.6.7": "{14: x47/2, 19: -x93, 27: -x47/2, 32: 1, 42: 4*x47/3 - x91/3, 45: -x93, 47: x47, 52: (5*x47*x93 - 2*x91*x93)/(3*x47), 62: x93, 77: (-5*x47*x93 + 2*x91*x93)/(3*x47), 82: (-x47*x93 - 2*x91*x93)/(3*x47), 91: x91, 93: x93, 95: (x47*x93 + 2*x91*x93)/x47}",
    "8.0": "{29: x29, 35: x29*x45/x39, 39: x39, 45: x45}",
    "8.3": "{19: x95, 29: x29, 35: x67/4, 39: 4*x29*x95/x67, 45: x95, 46: 16*x29*x95/x67, 52: -x95, 62: -x95, 67: x67, 77: -x95, 82: x95, 95: x95}",
    "8.4": "{19: x95, 29: x29, 35: x67/2, 39: -4*x29*x95/x67, 46: -8*x29*x95/x67, 52: -x95, 62: -x95, 67: x67, 77: -x95, 82: x95, 93: 2*x95, 95: x95}",
    "8.43": "{62: x62, 68: x62*x78/x72, 72: x72, 78: x78}",
    "9.28": "{5: x5, 19: x5*x90/x70, 70: x70, 90: x90}",
    "9.29": "{21: x21, 37: x114*x21/x93, 93: x93, 114: x114}",
}


def check_cover(gs):
    assert len(NN) == 21 and [len(indices(n)) for n in NN] == [
        10,
        11,
        11,
        12,
        12,
        12,
        13,
        13,
        16,
        16,
        17,
        18,
        19,
        22,
        22,
        26,
        30,
        30,
        36,
        45,
        60,
    ]
    assert [NN[j] for j in range(8, 15)] == [
        (2, 1, 0),
        (3, 1, 5),
        (1, 0, 3),
        (2, 0, 1),
        (3, 1, 3),
        (1, 0, 2),
        (3, 1, 1),
    ]
    for k, h in gs.items():
        j = int(k.split(".")[0])
        assert set(h) <= set(indices(NN[j]))
        assert {X[i] for i, x in h.items() if X[i] == x} == set().union(
            *(v.free_symbols for v in h.values())
        )
    rows = []
    cases = []
    result = []
    for j, n in enumerate(NN[:15]):
        I = indices(n)
        rec = dict(normal=n, indices=I)
        if j not in FIXES:
            ps = [h for k, h in gs.items() if k.startswith(f"{j}.")]
            rows.extend(((len(cases), i), p, "") for i, p in enumerate(ps))
            cases.append((0, None, I))
            rec["graphs"] = len(ps)
        else:
            cuts = []
            eq = jacobi(I)
            for k, q in enumerate(FIXES[j]):
                fix = {X[i]: S.sympify(v) for i, v in q.items()}
                vv = [X[i] for i in I if i not in q]
                js = [y for f in eq if (y := S.expand(f.xreplace(fix)))]
                ps = [h for key, h in gs.items() if key.startswith(f"{j}.{k}.")]
                assert all(h.get(i, 0) == v for h in ps for i, v in q.items())
                power = prove(
                    vv,
                    js,
                    [
                        {
                            X[i]: h.get(i, S.S.Zero)
                            for i in I
                            if i not in q and h.get(i) != X[i]
                        }
                        for h in ps
                    ],
                )
                cuts.append(dict(graphs=len(ps), power=power))
            rec["cuts"] = cuts
        result.append(rec)
    verify_cover(rows, cases)
    return result


def torus(j, h):
    I = indices(NN[j])
    z = S.Matrix([h.get(i, 0) for i in I])
    L = lie_actions(5)
    if j == 10:
        u, v = [L[k].extract(I, I) for k in [2, 12]]
        A = S.Matrix.hstack(u * z, v * z, (u * v - v * u) * z)
        assert rk(A) == 2
        y = A.xreplace({X[i]: S.Integer(7 + 11 * i) for i in I})
        ((a, b, c),) = y.nullspace()
        assert a * b + c * c
        return dict(status="torus", sl2=str(a * b + c * c))
    if j not in (11, 12, 13, 14):
        return
    t = {11: 12, 12: 3, 13: 12, 14: 4}[j]
    e = L[t].extract(I, I) * z
    r0 = int(any(e))
    r1 = rk(S.Matrix.hstack(z, e, *(L[k].extract(I, I) * z for k in (5, 9, 14))))
    if 4 + r0 - r1 >= 2:
        return dict(status="torus", ranks=[r0, r1])


LINES = {
    "8.0": {9: 1, 6: 1, 4: 1, 1: 1},
    "8.43": {9: 1, 6: -1, 1: -1, 4: 1},
    "9.28": {18: 1, 4: 1},
    "9.29": {43: 1, 24: -1},
    "14.0.1": {66: 1},
    "14.0.5": {10: 1, 5: 1},
    "14.4.0": {103: 1},
}


def vec(h):
    return S.SparseMatrix(126, 1, {(i, 0): x for i, x in h.items()})


def line(k, h):
    p = vec(h)
    A = vec(LINES[k])
    params = sorted(p.free_symbols, key=str)
    D = S.Matrix.hstack(*(L * p for L in lie_actions(5)), p, p.jacobian(params))
    d = rk(D)
    sub = {f: S.S.One for f in params}
    E = D.xreplace(sub)
    w = E.row_join(A)
    assert rk(E) == d and rk(w) == d + 1, (k, d, rk(E), rk(w))
    if k == "14.4.0":
        assert all(not bracket2({103: F(1)}, {i: F(1)}) for i in list(h) + [103])
    else:
        assert len(params) == 2 or k[0] in "89"
        assert rk(E[:, :16]) == d
        z = {i: F(str(x.xreplace(sub))) for i, x in h.items()}
        a = {i: F(v) for i, v in LINES[k].items()}
        assert not bracket2(z, a) and not bracket2(a, a), k
    return dict(status="line", rank=d)


def representative(k, h):
    if k[0] == "8":
        if k == "8.3":
            return {
                i: x.xreplace({X[29]: S.S.One, X[67]: S.Integer(4), X[95]: S.S.One})
                for i, x in h.items()
            }
        assert k == "8.4"
        g = S.eye(5)[[1, 0, 2, 4, 3], :]
        p = S.sympify(
            "{5:-16/25,29:-16,31:-32/25,45:4,50:200,52:4,62:8,77:4,82:4,93:-4,95:4,113:400}"
        )
        z = pullback(5, g, p)
        assert z == {
            i: x.xreplace({X[t]: y for t, y in z.items()}) for i, x in h.items()
        }
        return z
    q = {i: x.xreplace({v: S.S.One for v in x.free_symbols}) for i, x in h.items()}
    p = transform(q, 12, -q[22] / q[31])
    assert not p.get(22)
    p = {i: f / p[95] for i, f in p.items()}
    y = {}
    for i, x in p.items():
        a, b, c = W[i]
        if a == 2:
            assert abs(b) == 1
            y[i] = x / p[1 if b == 1 else 31]
        else:
            assert a == 0 and not b % 2
            y[i] = x * (p[31] / p[1]) ** (b // 2)
    return y


MAX = ["8.3", "13.1.5", "13.1.10", "13.1.11", "13.1.4", "8.4"]


def eval_alt(cols):
    out = []
    for row in cols:
        d = {}
        for (i, m), x in row.items():
            d[i] = d.get(i, 0) + x * S.prod(a**n for a, n in zip((2, 3, 5, 7, 11), m))
        out.append({k: x for k, x in d.items() if x})
    return out


def regular(k, h):
    p = representative(k, h)
    j = MAX.index(k)
    z = {i: F(str(x)) for i, x in p.items()}
    assert not bracket2(z, z)
    a = raw(z)
    J = span([bracket2(z, {i: F(1)}) for i in range(126)])
    assert (len(span(a)), len(span(a + [z])), len(J)) == (14, 15, 111)
    ev = len(span((eval_alt if j == 4 else evaluate)(orbit(at(z)))))
    assert ev == [10, 10, 9, 9, 9, 8][j], (k, ev)
    if j == 0:
        g = S.Matrix(
            [
                [0, 0, 0, 1, 0],
                [0, 0, 0, 0, 1],
                [0, 0, 1, 0, 0],
                [-1, 0, 0, 0, 0],
                [0, -1, 0, 0, 0],
            ]
        )
        assert pullback(5, g, p) == {
            i: (-x if not any(W[i]) or i in [35, 67] else x) for i, x in p.items()
        }
        assert (g * S.diag(S.I, 1, S.I, -S.I, 1)) ** 2 == -S.eye(5)
    if j in (1, 2, 3, 4):
        assert p[1] == p[31] == p[95] == 1 and 5 not in p and 22 not in p
    if j in (2, 3, 4):
        M = tensor_matrix(p)
        d, t, r, n, v = forms([convert(chart, f) for f in coefficients(M)])
        assert d and not [r, t, 3 * v + 9 * t * t - n * t][j - 2]
    return dict(
        status="component" if j < 5 else "Lprime",
        point={int(i): str(x) for i, x in p.items()},
        index=j,
        ev=ev,
    )


def values():
    ctx = flint.fmpq_mpoly_ctx.get(tuple("ABCDEFGHIJ"))
    d, t, r, n, v = forms(ctx.gens())
    f = 3 * v + 9 * t * t - n * t
    assert len(f) == 327 and f.total_degree() == 10 and f % d
    assert f(0, 1, 0, 0, 0, 0, 0, 0, 0, 1) == 0 and f(0, 1, 0, 0, 0, 1, 1, 0, 0, 0) == 8
    _, b, _, x, _, y, z, _, w, h = ctx.gens()
    assert f.compose(0 * b, b, 0 * b, x, 0 * b, y, z, 0 * b, w, h) == b**6 * (
        3 * (x * z**3 + w * y**3) + 8 * y * y * z * z + x * w * y * z - b * h * y * z
    )
    return dict(terms=len(f), degree=10, Q000=8, qstar=0)


def fibers():
    from verify_fivefold_plane_values import normal

    out = {}
    a, b, c, d, e = chart
    U, V, T = S.symbols("U V T")

    def nz(f):
        return S.cancel(f) != 0

    for idx in [2, 3, 4]:
        k = MAX[idx]
        p = representative(k, S.sympify(GRAPHS[k]))
        M = tensor_matrix(p).subs(b, 1)
        if idx == 2:
            g = S.Matrix([[-c - S.Rational(1, 2), 1], [0, 1]])
        elif idx == 3:
            g = S.Matrix([[-1 / a, 1], [-c - S.Rational(1, 4), 1]])
        else:
            a0 = S.cancel(2 + 2 * (2 * c + 1) / T + (c + 1) * (2 * c + 1) / T**2)
            M = M.subs(a, a0).applyfunc(S.factor)
            g = S.Matrix([[T, 1], [-T * (c + 1) / (2 * T + c + 1), 1]])
        B, x, y, z, w, h = normal(M, g)
        check = {}
        if idx == 2:
            assert not x and w and y and z
            E = S.factor(S.solve(z - T * w, e)[0])
            D = S.factor(S.solve((y - U * T * T * w).subs(e, E), d)[0])
            f = S.cancel((B * h / y / z - V).subs(d, D).subs(e, E)).as_numer_denom()[0]
            assert S.degree(f, a) == 2
            disc = S.cancel(S.discriminant(f, a) / (2 * c + 1) ** 2)
            assert S.degree(disc, c) == 2
            d2 = S.factor(S.discriminant(disc, c))
            assert d2
            check = dict(e=str(E), d=str(D), discriminant=str(d2))
        elif idx == 3:
            assert x and not y and z and w
            R = B * h / x - w + 3 * a * z / (2 * (2 * a * c + a - 2))
            assert not nz(R)
            Q = [x, z, w]
            assert all(S.Poly(f, d, e).total_degree() <= 1 for f in Q)
            E = S.factor(
                S.Matrix(
                    [[f.diff(d), f.diff(e), f.subs({d: 0, e: 0})] for f in Q]
                ).det()
            )
            assert E
            check = dict(det=str(E))
        else:
            assert x and y and z and w
            assert not nz(
                z / y
                - (2 * T * c + 2 * c**2 + 3 * c + 1)
                / ((2 * T + 2 * c + 1) * (2 * T + c + 1))
            )
            Q = [x, y, w]
            assert all(S.Poly(f, d, e).total_degree() <= 1 for f in Q)
            E = S.factor(
                S.Matrix([[f.diff(d), f.diff(e), f.subs({d: 0, e: 0})] for f in Q])
                .subs({T: 1, c: 1})
                .det()
            )
            assert E
            check = dict(det=str(E))
        out[idx] = check
    return out


def compute():
    gs = {k: S.sympify(v) for k, v in GRAPHS.items()}
    cover = check_cover(gs)
    data = {}
    for k, h in gs.items():
        j = int(k.split(".")[0])
        if not spans_plane(h):
            data[k] = dict(status="line_support")
        elif u := torus(j, h):
            data[k] = u
        elif k in LINES:
            data[k] = line(k, h)
        else:
            data[k] = regular(k, h)
    totals = Counter(v["status"] for v in data.values())
    assert {
        k for k, v in data.items() if v["status"] in ["component", "Lprime"]
    } == set(MAX)
    assert {k for k, v in data.items() if v["status"] == "line"} == set(LINES)
    return dict(
        cases=cover,
        remaining=NN[15:],
        data=data,
        totals=totals,
        values=values(),
        fibers=fibers(),
    )


if __name__ == "__main__":
    cli = ArgumentParser()
    cli.add_argument("--write", action="store_true")
    cli.add_argument("--certificate", type=Path, default=DEST)
    args = cli.parse_args()
    assert __debug__
    body = json.dumps(compute(), sort_keys=True, indent=2) + "\n"
    if args.write:
        args.certificate.write_text(body)
    assert args.certificate.read_text() == body
    print("PASS plane through zero, 15 cases")
