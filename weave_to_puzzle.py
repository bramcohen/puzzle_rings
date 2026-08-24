#!/usr/bin/env python3
"""Weave diagram -> BurrTools rhombic .xmpuzzle.

  weave_to_puzzle.py <diagram.txt> <out.xmpuzzle>

(This is a standalone side-tool. The ring pipeline uses only the Weave
parser and crossing_layer_of from this file, via genfull.py / ring_bend.py.)

Diagram language:
  Symbols sit on a lattice with pitch 3 voxels; bands are 2 voxels wide and
  2 layers thick. Text row r / column c -> x = 3c.., y = 3*(rows-1-r).. (the
  text is vertically mirrored).
  '/' : the two strands kiss and turn (bottom-right pair connect; top-left pair connect)
  '-' : crossing, the left-right band passes on top
  '|' : crossing, the top-bottom band passes on top

The puzzle is the rhombic-grid weave: each band centerline rasterized at 5x
scale with a Euclidean brush of radius 5 (true band width, un-jags the
45-degree staircases), z-split per the over/under.
"""
import gzip, math, sys

N, S, E, W = (0,-1), (0,1), (1,0), (-1,0)
OPP = {N:S, S:N, E:W, W:E}
CHAMFER = 1.5
BRUSH = 0.9          # Chebyshev radius for the square raster
FULL_BRUSH = 5.0     # Euclidean radius for the rhombic raster (sub-voxels)

def parse_diagram(path):
    rows = [l.rstrip('\n') for l in open(path)]
    rows = [r for r in rows if r.strip()]
    pts = {}
    for r, line in enumerate(rows):
        for c, ch in enumerate(line):
            if ch in '/-|':
                pts[(c, r)] = ch
    return pts, len(rows)

class Weave:
    def __init__(self, diagram_path):
        pts, nrows = parse_diagram(diagram_path)
        self.sym = {}
        maxc = max(c for c, r in pts)
        self.X = 3*maxc + 2
        self.Y = 3*(nrows-1) + 2
        for (c, r), ch in pts.items():
            self.sym[(3*c+0.5, 3*(nrows-1-r)+0.5)] = ch
        self.paths = self._trace()

    def _neighbour(self, p, side):
        q = (p[0] + 3*side[0], p[1] + 3*side[1])
        return q if q in self.sym else None

    def _trace(self):
        conn = {}
        for p, ch in self.sym.items():
            conn[p] = {N:S, S:N, E:W, W:E} if ch in '-|' else {N:E, E:N, S:W, W:S}
        openends = [(p, side) for p in self.sym for side in (N,S,E,W)
                    if self._neighbour(p, side) is None]
        used = set()
        paths = []
        for p0, side0 in openends:
            if (p0, side0) in used: continue
            p, enter = p0, side0
            path = []
            while True:
                exit_ = conn[p][enter]
                path.append((p, enter, exit_))
                used.add((p, enter)); used.add((p, exit_))
                q = self._neighbour(p, exit_)
                if q is None: break
                p, enter = q, OPP[exit_]
            paths.append(path)
        return [pth for pth in paths if len(pth) > 1]

    def centerline(self, path, scale=1.0):
        pl = []
        for (p, en, ex) in path:
            x0, y0 = p[0]+0.5, p[1]+0.5
            if self.sym[p] in '-|':
                pl.append((x0*scale, y0*scale))
            else:
                pl.append(((x0 + en[0]*CHAMFER)*scale, (y0 + en[1]*CHAMFER)*scale))
                pl.append(((x0 + ex[0]*CHAMFER)*scale, (y0 + ex[1]*CHAMFER)*scale))
        out = [pl[0]]
        for q in pl[1:]:
            if q != out[-1]: out.append(q)
        return out

    def layer_map(self, path):
        """cube-cell -> 'b'|'t'|'B' for one band"""
        pl = self.centerline(path)
        cells = set()
        for i in range(len(pl)-1):
            ax, ay = pl[i]; bx, by = pl[i+1]
            n = max(1, int(math.hypot(bx-ax, by-ay)/0.05))
            for k in range(n+1):
                t = k/n
                sx, sy = ax+(bx-ax)*t, ay+(by-ay)*t
                for xx in range(int(sx-2), int(sx+3)):
                    for yy in range(int(sy-2), int(sy+3)):
                        if 0 <= xx < self.X and 0 <= yy < self.Y and \
                           max(abs(xx+0.5-sx), abs(yy+0.5-sy)) <= BRUSH:
                            cells.add((xx,yy))
        lay = {c: 'B' for c in cells}
        def crossing_layer(p, en):
            horiz = en in (E, W)
            return 'b' if (self.sym[p] == '-') == horiz else 't'
        cr = {}
        for (p, en, ex) in path:
            if self.sym[p] in '-|':
                L = crossing_layer(p, en)
                x0, y0 = p
                for c in ((int(x0-0.5),int(y0-0.5)),(int(x0+0.5),int(y0-0.5)),
                          (int(x0-0.5),int(y0+0.5)),(int(x0+0.5),int(y0+0.5))):
                    lay[c] = L
                cr[p] = L
        for i in range(len(path)-1):
            (p, _, ex) = path[i]
            (q, _, _) = path[i+1]
            if p in cr and q in cr and cr[p] == cr[q]:
                L = cr[p]
                x0, y0 = p; x1, y1 = q
                if ex in (N, S):
                    ym = int((y0+y1)/2)
                    for xx in (int(x0-0.5), int(x0+0.5)): lay[(xx,ym)] = L
                else:
                    xm = int((x0+x1)/2)
                    for yy in (int(y0-0.5), int(y0+0.5)): lay[(xm,yy)] = L
        return lay

def valid_rhombic(x, y, z):
    a,b,c = x%5, y%5, z%5
    a = 4-a if a>2 else a
    b = 4-b if b>2 else b
    c = 4-c if c>2 else c
    return sorted((a,b,c)) == [0,1,2]

def crossing_layer_of(weave, p, en):
    horiz = en in (E, W)
    return 'b' if (weave.sym[p] == '-') == horiz else 't'

def full_band(weave, path, lay, tail_to=None, shift=0):
    """tail_to=(u_lo, u_hi) in cube units: extend both tail chamfers
       colinearly (diagonally, constant w) until they reach those u
       values. shift: add this many cube units to x and y (canvas room)"""
    pl = weave.centerline(path, scale=5.0)
    if tail_to is not None:
        u_lo, u_hi = tail_to
        def extend(p_out, p_in):
            dx, dy = p_out[0]-p_in[0], p_out[1]-p_in[1]
            L = math.hypot(dx, dy)
            dx, dy = dx/L, dy/L
            u_here = (p_out[0]+p_out[1])/5
            u_want = u_hi if dx+dy > 0 else u_lo
            t = (u_want - u_here) * 5 / (dx+dy)
            return (p_out[0]+dx*t, p_out[1]+dy*t)
        pl = [extend(pl[0], pl[1])] + pl + [extend(pl[-1], pl[-2])]
    if shift:
        pl = [(px+shift*5, py+shift*5) for (px, py) in pl]
    X5, Y5 = (weave.X + 2*shift)*5, (weave.Y + 2*shift)*5
    def segdist(px, py, ax, ay, bx, by):
        vx, vy = bx-ax, by-ay
        L2 = vx*vx+vy*vy
        t = 0 if L2 == 0 else max(0, min(1, ((px-ax)*vx+(py-ay)*vy)/L2))
        return math.hypot(px-ax-t*vx, py-ay-t*vy)
    cells = set()
    for i in range(len(pl)-1):
        ax, ay = pl[i]; bx, by = pl[i+1]
        for xx in range(max(0,int(min(ax,bx)-6)), min(X5,int(max(ax,bx)+7))):
            for yy in range(max(0,int(min(ay,by)-6)), min(Y5,int(max(ay,by)+7))):
                if segdist(xx+0.5, yy+0.5, ax, ay, bx, by) <= FULL_BRUSH:
                    cells.add((xx,yy))
    out = set()
    sh = shift*5
    for (xx, yy) in cells:
        L = lay.get(((xx-sh)//5, (yy-sh)//5), 'B')
        zr = range(10) if L == 'B' else range(5) if L == 'b' else range(5,10)
        for zz in zr:
            if valid_rhombic(xx, yy, zz):
                out.add((xx,yy,zz))
    return out

def write_puzzle(shapes, dims, gridtype, outpath, variable_result=False):
    X, Y, Z = dims
    def text(cells, char='#'):
        buf = ['_'] * (X*Y*Z)
        for (x,y,z) in cells:
            buf[(z*Y+y)*X+x] = char
        return ''.join(buf)
    union = set().union(*shapes)
    xml = [f'<?xml version="1.0"?>\n<puzzle version="2">\n <gridType type="{gridtype}"/>\n <colors/>\n <shapes>\n']
    xml.append(f'  <voxel x="{X}" y="{Y}" z="{Z}" type="0">{text(union, "+" if variable_result else "#")}</voxel>\n')
    for s in shapes:
        xml.append(f'  <voxel x="{X}" y="{Y}" z="{Z}" type="0">{text(s)}</voxel>\n')
    xml.append(' </shapes>\n <problems>\n  <problem state="0">\n   <shapes>\n')
    for i in range(1, len(shapes)+1):
        xml.append(f'    <shape id="{i}" count="1"/>\n')
    xml.append('   </shapes>\n   <result id="0"/>\n   <bitmap/>\n   <solutions/>\n  </problem>\n </problems>\n <comment/>\n</puzzle>\n')
    with gzip.open(outpath, 'wb') as f:
        f.write(''.join(xml).encode())

def full_shapes(w, tail_to=None, shift=0):
    return [full_band(w, p, w.layer_map(p), tail_to, shift) for p in w.paths]

def main():
    # usage: weave_to_puzzle.py <diagram.txt> <out.xmpuzzle>
    diagram, out = sys.argv[1], sys.argv[2]
    w = Weave(diagram)
    print(f"canvas {w.X}x{w.Y}, {len(w.paths)} bands")
    write_puzzle(full_shapes(w), (w.X*5, w.Y*5, 10), 3, out, variable_result=True)
    print("wrote", out)

if __name__ == '__main__':
    main()
