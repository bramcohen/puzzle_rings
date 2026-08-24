#!/usr/bin/env python3
"""Geometry helpers for bending a flat woven band onto a ring.

Used by genfull.py. The flat band lies in x-y with z as thickness (0..4);
bend_verts maps it onto the ring:
    u = (x+y)/2  -> angle around the ring (the weave spans WEAVE_DEG at the
                    front; each band's tails wrap the rest of the way)
    w = (x-y)/2  -> axial position, one W(theta)-wide lane per band
    z (0..4)     -> radial position (H(theta) mm thick, back->front bulge)
Also provides ball() (Minkowski ball), halfspace_u() (u-plane cut) and
crossing_zones() (per-band over/under rects read from the weave diagram).
All lengths in mm. Needs numpy, scipy, manifold3d.
"""
import math, os, sys

import numpy as np
import manifold3d

# ---------------- parameters ----------------
# Ring dimensions, mm (real as-printed sizes). Clearance is handled entirely
# by genfull -- its GAP knob plus the puff -- so there is no erosion
# compensation here.
R_IN      = 43.85            # inner radius for 6 bands; genfull scales it per band count
H_BACK    = 8.3              # radial band thickness at the back
H_FRONT   = 11.3             # radial band thickness at the front
W_BACK    = 4.3              # axial band width (= lane pitch) at the back
W_FRONT   = 7.0              # axial band width at the front
BULGE_POW = 3
WEAVE_DEG = 104.5             # arc the weave subtends at the front
U_MIN, U_MAX = 9.5, 48.5      # fallback weave span; genfull derives per diagram
W_CENTER = 0.0                # axial midline of the weave; genfull sets per diagram

# Minkowski ball: a level-2 icosphere (162 vertices), ~2% support error.
def _unit_ball_points():
    p = (1 + math.sqrt(5)) / 2
    v = []
    for a_ in (-1.0, 1.0):
        for b_ in (-p, p):
            v += [(0, a_, b_), (a_, b_, 0), (b_, 0, a_)]
    v = np.array(v)
    v /= np.linalg.norm(v[0])
    # two subdivision rounds: normalised edge midpoints of the hull -> 162 verts
    from scipy.spatial import ConvexHull
    for _ in range(2):
        hull = ConvexHull(v)
        edges = set()
        for tri in hull.simplices:
            for a, b in ((0,1),(1,2),(2,0)):
                e = (min(tri[a],tri[b]), max(tri[a],tri[b]))
                edges.add(e)
        mids = np.array([(v[i]+v[j])/2 for i, j in edges])
        mids /= np.linalg.norm(mids, axis=1, keepdims=True)
        v = np.vstack([v, mids])
    return v

_BALL_PTS = _unit_ball_points()

def ball(r):
    return manifold3d.Manifold.hull_points((_BALL_PTS * r).astype(np.float32))
# --------------------------------------------

def h_of(th):  return H_BACK + (H_FRONT-H_BACK)*(1+np.cos(th))/2
def w_of(th):  return W_BACK + (W_FRONT-W_BACK)*((1+np.cos(th))/2)**BULGE_POW

def bend_verts(v, u_center):
    """map refined flat vertices to the ring (see module docstring)"""
    u = (v[:,0] + v[:,1]) / 2.0
    w = W_CENTER - (v[:,0] - v[:,1]) / 2.0   # centre the axial coord (bands
                                             # straddle the midline) and un-mirror
                                             # the ascii->ring map
    z = 4.0 - v[:,2]                          # z=0 face -> outside of the ring
    k = math.radians(WEAVE_DEG) / (U_MAX - U_MIN)
    th = (u - u_center) * k
    # piecewise-linear w -> axial: each 3-cube lane maps to W(theta) mm;
    # bands span [lane-1.5, lane+1.5] and touch, so the map is simply
    # continuous lane-pitch scaling with knots at the band boundaries
    Wd = w_of(th)
    n = np.floor(w/3 + 0.5)           # index of the nearest band boundary
    d = w - 3*n
    a = (n + d/3.0) * Wd
    s_r = z/4.0 * h_of(th)            # radial thickness displacement, mm
    r = R_IN + s_r
    return np.column_stack([r*np.cos(th), r*np.sin(th), a]).astype(np.float32)

def halfspace_u(u_lim, keep_below):
    """solid covering u = (x+y)/2 <= u_lim (or >=) for cutting the flat mesh"""
    big = 2000.0
    c = manifold3d.Manifold.cube([big, big, big], True)
    c = c.rotate([0.0, 0.0, 45.0])
    # after the rotation the cube's +-u faces are big/2 from its centre;
    # slide the centre along (1,1)/sqrt(2) so the cutting face lands on
    # the plane x+y = 2*u_lim
    t = (u_lim*2)/math.sqrt(2) + (-big/2 if keep_below else big/2)
    return c.translate([t/math.sqrt(2), t/math.sqrt(2), 0.0])


def crossing_zones(here, diagram='marriage-and-engagement.txt'):
    """per band (in export order): list of (rect_mesh_xy, 'b'|'t') for its
       crossings, from the weave diagram, in world coordinates
       (canvas shift, 2 mesh units per cube)"""
    sys.path.insert(0, here)
    import weave_to_puzzle as wp
    w = wp.Weave(os.path.join(here, diagram))
    # canvas shift derived from THIS weave's span (U_MIN/U_MAX, set by the
    # caller) so the crossing rects match genfull's outline placement for any
    # pattern -- not hardcoded to the 6-band marriage values.
    span = (U_MAX - U_MIN) * 360.0 / WEAVE_DEG
    shift = int(-((U_MIN + U_MAX)/2 - span/2 - 0.75)) + 2
    out = []
    for path in w.paths:
        zs = []
        for (p, en, ex) in path:
            if w.sym[p] in '-|':
                cx, cy = int(p[0]-0.5), int(p[1]-0.5)
                rect = ((cx+shift)*2.0, (cy+shift)*2.0,
                        (cx+2+shift)*2.0, (cy+2+shift)*2.0)
                along_x = en in ((1, 0), (-1, 0))
                zs.append((rect, wp.crossing_layer_of(w, p, en), along_x))
        out.append(zs)
    return out
