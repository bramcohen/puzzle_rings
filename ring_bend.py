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
# Print stand (genfull sets these). The ring prints standing on its back, so
# the outer bound of the band there is replaced by a flat tangent to the very
# bottom plus, on each side, a plane tangent to the ring where its surface is
# already STAND_DEG steep -- the section becomes part of an octagon and
# nothing on the bottom is shallower than STAND_DEG. It is done entirely in
# the radial map: the band's outer face (at OUTER_FRAC of the thickness) is
# sent onto those planes, the inner face stays put. None = plain ring.
STAND_DEG  = None
OUTER_FRAC = 1.0   # the band's outer face sits at this fraction of the nominal thickness (genfull: 1-GAP/8)
INNER_FRAC = 0.0   # ... and its inner face at this one (genfull: GAP/8); the stand stretches only between them
# The band's two tails overlap at the back and are unioned there. With the
# stand both carry the same planes, and a union of nearly-coplanar faces from
# two triangulations pinches. So the outer bound gets a V of depth SEAM_MM
# across the overlap (+-SEAM_DEG of the back): each tail's outer face is
# pushed out where the other tail ends and pulled in where it ends itself, so
# the two cross once, transversally, and each tail's end is buried in the other.
SEAM_MM, SEAM_DEG = 0.0, 3.0   # off: genfull now closes the ring with a plug instead of overlapping tails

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

_stand = {}
def stand_planes():
    """(Ro, d, phi0, tp_tangent, tp_crease) of the stand for the current
    parameters: the base plane is at distance Ro (the outer face's radius at
    the back), the side planes have normal phi0 = STAND_DEG from straight down
    and distance d, tangent to the outer face where its normal is phi0."""
    key = (R_IN, H_BACK, H_FRONT, STAND_DEG, OUTER_FRAC)
    if key in _stand: return _stand[key]
    ra = lambda tp: R_IN + OUTER_FRAC*h_of(math.pi+tp)     # outer face, tp = angle from the bottom
    def nang(tp, eps=1e-5):                                # angle of its outward normal from straight down
        r = ra(tp); rp = (ra(tp+eps)-ra(tp-eps))/(2*eps)
        return math.atan2(-(rp*math.cos(tp)-r*math.sin(tp)), rp*math.sin(tp)+r*math.cos(tp))
    def bisect(f, a, b):
        for _ in range(80):
            m = (a+b)/2
            if f(a)*f(m) <= 0: b = m
            else: a = m
        return (a+b)/2
    phi0 = math.radians(STAND_DEG)
    tp0 = bisect(lambda t: nang(t)-phi0, 1e-6, math.pi/2-1e-6)
    Ro = ra(0.0); d = ra(tp0)*math.cos(phi0-tp0)
    tpc = bisect(lambda t: Ro/math.cos(t) - d/math.cos(phi0-t), 1e-6, tp0)
    _stand[key] = (Ro, d, phi0, tp0, tpc)
    return _stand[key]

def stand_r(th):
    """radius of the stand surface at ring angle th: the base plane out to the
    crease, the side plane from there to its tangency, 0 beyond (a tangent
    plane of a convex profile lies outside it on BOTH sides of the tangent
    point, so the planes must stop exactly there)"""
    Ro, d, phi0, tp0, tpc = stand_planes()
    a = np.abs((np.asarray(th, float) % (2*math.pi)) - math.pi)   # |angle from the bottom|
    return np.where(a <= tpc, Ro/np.cos(np.minimum(a, tpc)),
                    np.where(a <= tp0, d/np.cos(phi0-np.minimum(a, tp0)), 0.0))

def h_eff(th):
    """radial thickness map: h_of, pushed out at the back so the outer face
    lands on the stand, plus the seam V (see SEAM_MM)"""
    h = h_of(th)
    if STAND_DEG is None: return h
    th = np.asarray(th, float)
    x = (math.pi - np.abs(th))/math.radians(SEAM_DEG)   # unwrapped: the tail past the back has x<0
    v = SEAM_MM*np.clip(x, -1.0, 1.0)*np.clip(3.0-x, 0.0, 1.0)
    return np.maximum(h, (stand_r(th) - R_IN)/OUTER_FRAC) + v/OUTER_FRAC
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
    # radial displacement, mm: z/4*h_of, except that at the back the outer face
    # is pushed out onto the stand (h_eff) with the inner face held fixed --
    # the thickness between the two faces is stretched linearly
    h = h_of(th); H = h_eff(th); zi = 4.0*INNER_FRAC; zo = 4.0*OUTER_FRAC
    s_r = zi/4.0*h + (z-zi)/(zo-zi)*(zo/4.0*H - zi/4.0*h)
    r = R_IN + s_r
    return np.column_stack([r*np.cos(th), r*np.sin(th), a])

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
