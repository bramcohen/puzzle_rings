import os,sys,math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, trimesh, manifold3d
from shapely.geometry import LineString, Polygon
import ring_bend as R, weave_to_puzzle as wp
def av(x): return abs(x.volume())
def mf(tm): return manifold3d.Manifold(mesh=manifold3d.Mesh(vert_properties=np.asarray(tm.vertices,np.float32),tri_verts=np.asarray(tm.faces,np.uint32)))
def mf2tm(m):
    mm=m.to_mesh(); return trimesh.Trimesh(np.array(mm.vert_properties,np.float64),np.array(mm.tri_verts),process=False)
def flat_uc(m):
    v=np.array(m.to_mesh().vert_properties,np.float64); u=(v[:,0]+v[:,1])/2; return (u.min()+u.max())/2
def imprint_u(V,F,u_c):
    """split the triangles of the closed mesh (V,F) that straddle the plane
    u=(x+y)/2=u_c so that it gets vertices exactly on that line; the mesh stays
    watertight (each crossing edge gets one shared vertex). Used to put the
    stand's crease -- a kink of the bend map -- exactly on mesh edges, otherwise
    triangles straddling it would chamfer it."""
    V=list(map(tuple,V)); d=np.array([(v[0]+v[1])/2-u_c for v in V]); cache={}; out=[]
    def cut(i,j):
        key=(min(i,j),max(i,j))
        if key not in cache:
            t=d[i]/(d[i]-d[j]); V.append(tuple(np.array(V[i])+t*(np.array(V[j])-np.array(V[i])))); cache[key]=len(V)-1
        return cache[key]
    for tri in F:
        a,b,c=tri; cross=[(i,j) for (i,j) in ((a,b),(b,c),(c,a)) if d[i]*d[j]<0]
        if not cross: out.append(list(tri)); continue
        if len(cross)==1:                       # third vertex lies on the plane
            i,j=cross[0]; k=({a,b,c}-{i,j}).pop(); p=cut(i,j); out+=[[i,p,k],[p,j,k]]
        else:                                   # one vertex alone on its side
            alone=[v for v in (a,b,c) if sum(v in e for e in cross)==2][0]
            k=(a,b,c).index(alone); A,B,C=[(a,b,c)[(k+n)%3] for n in range(3)]
            p=cut(A,B); q=cut(A,C); out+=[[A,p,q],[p,B,C],[p,C,q]]
    return np.array(V),np.array(out)
def _bend(piece,uc,creases):
    """bend one flat solid onto the ring: refine, imprint the stand creases,
    map the vertices. Rebuilt as float64 (Mesh64): as float32, manifold merges
    vertices of the refined mesh that lie within its float32 tolerance and the
    piece goes non-manifold before it is even bent -- at real ring sizes the
    triangles are small enough for that to happen."""
    hm=piece.refine_to_length(0.6).to_mesh(); hv=np.array(hm.vert_properties,np.float64); hf=np.array(hm.tri_verts)
    for u_c in creases: hv,hf=imprint_u(hv,hf,u_c)
    return manifold3d.Manifold(mesh=manifold3d.Mesh64(vert_properties=R.bend_verts(hv,uc),tri_verts=hf[:,::-1].astype(np.uint64)))
def bend_mf(m,uc):
    """bend the flat band and close it into a ring. The band's two tails would
    overlap at the back, and the union of two copies of the same surface (be
    it the overlapping tails, or two halves sharing identical triangles) is
    left to manifold's symbolic perturbation, which pinches the seam now and
    then. So instead: the tails are trimmed to leave a small gap at the back
    (SEAM_GAP flat units), so the whole band bends in one go into a valid
    C-shape; then the gap is bridged by a plug -- a short piece of the same
    tail, eroded by SEAM_EPS (a few microns as printed) so it sits strictly
    inside both tail ends. Every intersection of the union is then transversal
    (the tail ends protrude from the plug as two microscopic steps), and the
    ring comes out with genus 1 by construction."""
    k=math.radians(R.WEAVE_DEG)/(UMAX-UMIN); want=m.genus()+1
    creases=[uc+(s*math.pi+t*R.stand_planes()[4])/k for s in (1,-1) for t in (1,-1)] if STAND else []
    half=math.pi/k                               # u from the front centre to the back
    band=m ^ R.halfspace_u(uc+half-SEAM_GAP/2,True) ^ R.halfspace_u(uc-half+SEAM_GAP/2,False)
    L=SEAM_OVERLAP+SEAM_GAP/2                    # the plug reaches L into each tail
    plug=(m ^ R.halfspace_u(uc+half+L,True) ^ R.halfspace_u(uc+half-L,False)).minkowski_difference(R.ball(SEAM_EPS))
    out=max((_bend(band,uc,creases)+_bend(plug,uc,creases)).decompose(),key=av)
    if out.genus()!=want:
        print(f"warning: bent band has genus {out.genus()}, expected {want}: the seam pinched",file=sys.stderr)
    return out
SEAM_GAP, SEAM_OVERLAP, SEAM_EPS = 0.1, 0.6, 0.03   # flat units; the tails extend 0.75 past the back, so SEAM_OVERLAP+SEAM_GAP/2 <= 0.75

# ---- the knobs -----------------------------------------------------------
# Three environment variables tune the clearances; the defaults are the
# locked-in values. Override them per build, e.g.
#     PUFF=0.6 FOOT=0.3 ./build.sh marriage-and-engagement.txt
#
#   GAP  (0.3 mm)   final clearance between neighbouring bands.
#   PUFF (0.8 mm)   edge-rounding radius. MUST be < 1 - GAP/2 (~0.85 mm): a
#                   larger puff erases the over/under bridges, which are only
#                   ~2 units thick.
#   FOOT (0.38 mm)  chamfer-foot extension; holds the binding flat pairs at the
#                   ~0.2 mm flat clearance.
GAP  = float(os.environ.get('GAP','0.3'))
PUFF = float(os.environ.get('PUFF','0.8'))
FOOT = float(os.environ.get('FOOT','0.38'))
FOURWAY = os.environ.get('FOURWAY','0')=='1' # four-way outer-corner fix (abandoned; keep off)
# Print stand. The ring prints standing on its back, which is a cylinder
# resting on a line, so the whole bottom is an overhang. STAND=1 replaces the
# back's outer bound with a flat face tangent to the very bottom and, on each
# side, a plane tangent to the ring where its surface is already STAND_DEG
# steep, meeting the flat at that angle (an octagon-like section); nothing on
# the bottom is then shallower than STAND_DEG, so it prints without support.
# It is done inside the bend map (ring_bend.h_eff), so every band gets it in
# its own lane with the gap and its rounded edges intact. STAND=0 turns it off.
STAND     = os.environ.get('STAND','1')=='1'
STAND_DEG = float(os.environ.get('STAND_DEG','45'))
DELTA = GAP/2.0 + PUFF                        # every flat face inset by DELTA; one puff restores it
HW = 2.0 - DELTA
BT, BB = 4.0-DELTA, DELTA
DBEND=(3-HW*math.sqrt(2))*math.sqrt(2)
DIAGRAM = os.environ.get('DIAGRAM','marriage-and-engagement.txt')  # which weave to build
w=wp.Weave(DIAGRAM)
# weave span in x+y ("u") units, derived from THIS diagram (no hardcoded
# values). The wrap arc follows the drawn weave; centering is controlled by
# drawing the diagram symmetric. (UMIN/UMAX env vars can override if needed.)
_cl=[pt for p in w.paths for pt in w.centerline(p)]
_us=[x+y for (x,y) in _cl]; _ws=[x-y for (x,y) in _cl]
UMIN=float(os.environ.get('UMIN', min(_us))); UMAX=float(os.environ.get('UMAX', max(_us)))
R.U_MIN, R.U_MAX = UMIN, UMAX
R.STAND_DEG = STAND_DEG if STAND else None
R.OUTER_FRAC = 1.0-GAP/8.0   # the puffed outer face sits at flat z=GAP/2 ...
R.INNER_FRAC = GAP/8.0       # ... and the inner face at flat z=4-GAP/2
R.W_CENTER = (min(_ws)+max(_ws))/2   # axial midline, so bands straddle w=0 when bent
# Each over/under subtends a fixed arc, so crossings keep the same shape on
# every pattern. Over/unders sit CROSSING_PITCH apart in u; the weave subtends
# (its over/under count) * DEG_PER_OVERUNDER.
CROSSING_PITCH    = 3.0             # u (x+y) between adjacent over/unders
R.R_IN = 43.85/6.0 * len(w.paths)   # inner radius scales with band count (6 -> 43.85)
# square crossings: the arc one over/under subtends equals the band width.
DEG_PER_OVERUNDER = math.degrees(R.W_FRONT / (R.R_IN + R.H_FRONT/2.0))
R.WEAVE_DEG = float(os.environ.get('WEAVE_DEG',
                                   (UMAX-UMIN)/CROSSING_PITCH * DEG_PER_OVERUNDER))
_uc=(UMIN+UMAX)/2
span=(UMAX-UMIN)*360.0/R.WEAVE_DEG
shift=int(-(_uc-span/2-0.75))+2
U_LO=_uc-span/2-0.75; U_HI=_uc+span/2+0.75
NBANDS=len(w.paths)
zonesets=R.crossing_zones(os.path.dirname(os.path.abspath(__file__)), DIAGRAM)
def Wf(x,y): return ((x+shift)*2.0,(y+shift)*2.0)

def _zone_piece2(rect, lvl, along_x, shift_lo, shift_hi, rz_lo=2.0, rxy_lo=2.0, rz_hi=2.0, rxy_hi=2.0, lat=2.0):
    x0,y0,x1,y1=rect
    sl_lo=rz_lo/rxy_lo; nn_lo=math.hypot(sl_lo,1.0)
    sl_hi=rz_hi/rxy_hi; nn_hi=math.hypot(sl_hi,1.0)
    m_lo=rxy_lo+1.6; m_hi=rxy_hi+1.6
    nx,ny=(1.0,0.0) if along_x else (0.0,1.0)
    if along_x:
        a0,a1=x0+shift_lo,x1+shift_hi; pa0,pa1=a0-m_lo,a1+m_hi
        bcx,bcy=(pa0+pa1)/2,(y0+y1)/2; bdx,bdy=pa1-pa0,(y1-y0)+2*lat
    else:
        a0,a1=y0+shift_lo,y1+shift_hi; pa0,pa1=a0-m_lo,a1+m_hi
        bcx,bcy=(x0+x1)/2,(pa0+pa1)/2; bdx,bdy=(x1-x0)+2*lat,pa1-pa0
    if lvl=='b':
        floor_lo=(BT+0.002)-rz_lo; floor_hi=(BT+0.002)-rz_hi
        floor=min(floor_lo,floor_hi); cap=BT+0.8
        piece=manifold3d.Manifold.cube([bdx,bdy,cap-floor],True).translate([bcx,bcy,(floor+cap)/2])
        piece=piece.trim_by_plane([-sl_hi*nx/nn_hi,-sl_hi*ny/nn_hi,1/nn_hi],(floor_hi-sl_hi*a1)/nn_hi)
        piece=piece.trim_by_plane([ sl_lo*nx/nn_lo, sl_lo*ny/nn_lo,1/nn_lo],(floor_lo+sl_lo*a0)/nn_lo)
    else:
        ceil_lo=(BB-0.002)+rz_lo; ceil_hi=(BB-0.002)+rz_hi
        ceilm=max(ceil_lo,ceil_hi); cap=BB-0.8
        piece=manifold3d.Manifold.cube([bdx,bdy,ceilm-cap],True).translate([bcx,bcy,(ceilm+cap)/2])
        piece=piece.trim_by_plane([-sl_hi*nx/nn_hi,-sl_hi*ny/nn_hi,-1/nn_hi],(-ceil_hi-sl_hi*a1)/nn_hi)
        piece=piece.trim_by_plane([ sl_lo*nx/nn_lo, sl_lo*ny/nn_lo,-1/nn_lo],(-ceil_lo+sl_lo*a0)/nn_lo)
    return piece

def puff(m,RF):
    # close (dilate 2RF, erode RF): net +RF, but concave/interior corners round too.
    fat=m.minkowski_sum(R.ball(2.0*RF)); fat=max(fat.simplify(0.002).decompose(),key=av)
    close=fat.minkowski_difference(R.ball(RF))
    for eps in (0.001,0.005,0.02,0.03):
        c=max(close.simplify(eps).decompose(),key=av); t=mf2tm(c)
        if trimesh.Trimesh(t.vertices,t.faces,process=True).euler_number==0: return c
    return c

def _extend(p_out,p_in):
    dx,dy=p_out[0]-p_in[0],p_out[1]-p_in[1]; L=math.hypot(dx,dy) or 1; dx,dy=dx/L,dy/L
    u_here=p_out[0]+p_out[1]; u_want=U_HI if dx+dy>0 else U_LO
    t=(u_want-u_here)/(dx+dy)
    return (p_out[0]+dx*t,p_out[1]+dy*t)
def outline(i):
    cl=w.centerline(w.paths[i])
    if os.environ.get('NOTAILS')!='1':
        cl=[_extend(cl[0],cl[1])]+cl+[_extend(cl[-1],cl[-2])]   # wrap tails around the back
    clw=[Wf(x,y) for (x,y) in cl]
    V=[list(v) for v in list(LineString(clw).buffer(HW,cap_style='square',join_style='mitre',mitre_limit=10.0).exterior.coords)[:-1]]; n=len(V)
    for (p,en,ex) in w.paths[i]:
        if w.sym[p] not in '/': continue
        cx,cy=Wf(p[0]+0.5,p[1]+0.5); ox,oy=-(en[0]+ex[0]),-(en[1]+ex[1]); L=math.hypot(ox,oy) or 1; ox,oy=ox/L,oy/L
        target=(cx+ox*HW,cy+oy*HW); best=None;bd=1e9
        for k in range(n):
            a=V[k];b=V[(k+1)%n]; mx,my=(a[0]+b[0])/2,(a[1]+b[1])/2; dx,dy=b[0]-a[0],b[1]-a[1]; ln=math.hypot(dx,dy)
            if ln<0.5 or abs(abs(dx)-abs(dy))>0.3*ln: continue
            dd=math.hypot(mx-target[0],my-target[1])
            if dd<bd: bd=dd;best=k
        if FOURWAY and best is not None and bd<3.0:
            for idx in (best,(best+1)%n): V[idx][0]+=ox*DBEND; V[idx][1]+=oy*DBEND
    return Polygon(V)
def gen(i,do_puff=True):
    m=mf(trimesh.creation.extrude_polygon(outline(i),height=BT-BB)).translate([0,0,BB])
    Z=zonesets[i]; cen=[((r[0]+r[2])/2,(r[1]+r[3])/2) for (r,l,a) in Z]; pieces=[]
    # One carving pass: group consecutive same-level crossings that lie in a
    # straight adjacent line into a run, and chamfer each run over its whole
    # extent in a single cut. A run of one is an ordinary crossing (chamfer
    # both sides); a longer run has ramps only at its ends, so the flat middle
    # -- the "knot" two same-level crossings would otherwise leave -- is carved
    # away by the very same cut. No separate tooth pass.
    k=0
    while k<len(Z):
        j=k
        while j+1<len(Z) and Z[j+1][1]==Z[k][1]:
            dx=cen[j+1][0]-cen[j][0]; dy=cen[j+1][1]-cen[j][1]
            if min(abs(dx),abs(dy))>1.0 or max(abs(dx),abs(dy))>9.0: break  # not straight-adjacent
            j+=1
        rects=[Z[t][0] for t in range(k,j+1)]
        x0=min(r[0] for r in rects); y0=min(r[1] for r in rects)
        x1=max(r[2] for r in rects); y1=max(r[3] for r in rects)
        lvl=Z[k][1]; ax=Z[k][2]
        r2=(x0,y0+DELTA,x1,y1-DELTA) if ax else (x0+DELTA,y0,x1-DELTA,y1)
        pieces.append(_zone_piece2(r2,lvl,ax,FOOT,-FOOT,rz_lo=2.0,rxy_lo=2.0+FOOT,rz_hi=2.0,rxy_hi=2.0+FOOT))
        k=j+1
    o=pieces[0]
    for p in pieces[1:]: o=o+p
    c=max((m-o).decompose(),key=av)
    return puff(c,PUFF) if do_puff else c
def separate_selfcontacts(tm, eps=1e-4, push=2e-3):
    """The morphological close (puff) can seal a narrow concave gap into a
    zero-thickness self-contact: two topologically-distinct surface sheets at the
    same coordinates. That is a valid watertight 2-manifold, but STL float
    precision collapses the coincident vertices and a slicer then merges the two
    sheets into a non-manifold edge. Welding them shut only works when the sheets
    are triangulated identically (they usually aren't), so instead we keep them
    distinct: nudge ONLY the coincident-but-distinct vertices apart by `push`
    (a few microns, invisible). Shared vertices are single array entries, so every
    real welded edge is untouched."""
    from scipy.spatial import cKDTree
    v=tm.vertices.copy()
    inv=sorted({x for pr in cKDTree(v).query_pairs(r=eps) for x in pr})
    if inv:
        v[inv]+=np.random.default_rng(len(inv)).normal(0.0, push, (len(inv),3))
        tm=tm.copy(); tm.vertices=v
    return tm

if __name__=="__main__":
    i=int(sys.argv[1]); out=sys.argv[2]
    c=gen(i); bent=bend_mf(c,flat_uc(c)).rotate([0.0,-90.0,0.0])  # stand the ring up
    separate_selfcontacts(mf2tm(bent)).export(out,file_type='stl_ascii')
    print(f"band{i} vol={av(bent):.0f} GAP={GAP} PUFF={PUFF} FOOT={FOOT} STAND={int(STAND)}/{STAND_DEG} -> {out}")
