import sys
import math
import random
import matplotlib.pyplot as plt

# ==========================================
# triangulate.h & interface.h Equivalents
# ==========================================
sys.setrecursionlimit(2000000)
class point_t:
    def __init__(self):
        self.x = 0.0
        self.y = 0.0

    def copy_from(self, other):
        self.x = other.x
        self.y = other.y

class segment_t:
    def __init__(self):
        self.v0 = point_t()
        self.v1 = point_t()
        self.is_inserted = False
        self.root0 = 0
        self.root1 = 0
        self.next = 0
        self.prev = 0

    def copy_from(self, other):
        self.v0.copy_from(other.v0)
        self.v1.copy_from(other.v1)
        self.is_inserted = other.is_inserted
        self.root0 = other.root0
        self.root1 = other.root1
        self.next = other.next
        self.prev = other.prev

class trap_t:
    def __init__(self):
        self.lseg = 0
        self.rseg = 0
        self.hi = point_t()
        self.lo = point_t()
        self.u0 = 0
        self.u1 = 0
        self.d0 = 0
        self.d1 = 0
        self.sink = 0
        self.usave = 0
        self.uside = 0
        self.state = 0

    def copy_from(self, other):
        self.lseg = other.lseg
        self.rseg = other.rseg
        self.hi.copy_from(other.hi)
        self.lo.copy_from(other.lo)
        self.u0 = other.u0
        self.u1 = other.u1
        self.d0 = other.d0
        self.d1 = other.d1
        self.sink = other.sink
        self.usave = other.usave
        self.uside = other.uside
        self.state = other.state

class node_t:
    def __init__(self):
        self.nodetype = 0
        self.segnum = 0
        self.yval = point_t()
        self.trnum = 0
        self.parent = 0
        self.left = 0
        self.right = 0

class monchain_t:
    def __init__(self):
        self.vnum = 0
        self.next = 0
        self.prev = 0
        self.marked = False

class vertexchain_t:
    def __init__(self):
        self.pt = point_t()
        self.vnext = [0, 0, 0, 0]
        self.vpos = [0, 0, 0, 0]
        self.nextfree = 0

# Node types
T_X = 1
T_Y = 2
T_SINK = 3

SEGSIZE = 50000
QSIZE = 8 * SEGSIZE
TRSIZE = 4 * SEGSIZE

TRUE = 1
FALSE = 0

FIRSTPT = 1
LASTPT = 2

INFINITY = 1 << 30
C_EPS = 1.0e-7

S_LEFT = 1
S_RIGHT = 2

ST_VALID = 1
ST_INVALID = 2

SP_SIMPLE_LRUP = 1
SP_SIMPLE_LRDN = 2
SP_2UP_2DN = 3
SP_2UP_LEFT = 4
SP_2UP_RIGHT = 5
SP_2DN_LEFT = 6
SP_2DN_RIGHT = 7
SP_NOSPLIT = -1

TR_FROM_UP = 1
TR_FROM_DN = 2

TRI_LHS = 1
TRI_RHS = 2

def CROSS(v0, v1, v2):
    return ((v1.x - v0.x) * (v2.y - v0.y) - (v1.y - v0.y) * (v2.x - v0.x))

def DOT(v0, v1):
    return (v0.x * v1.x + v0.y * v1.y)

def FP_EQUAL(s, t):
    return abs(s - t) <= C_EPS

def CROSS_SINE(v0, v1):
    return (v0.x * v1.y - v1.x * v0.y)

def LENGTH(v0):
    return math.sqrt(v0.x * v0.x + v0.y * v0.y)


# Global structures
qs = [node_t() for _ in range(QSIZE)]
tr = [trap_t() for _ in range(TRSIZE)]
seg = [segment_t() for _ in range(SEGSIZE)]
mchain = [monchain_t() for _ in range(TRSIZE)]
vert = [vertexchain_t() for _ in range(SEGSIZE)]
mon = [0] * SEGSIZE
visited = [False] * TRSIZE
permute = [0] * SEGSIZE

q_idx = 1
tr_idx = 1
choose_idx = 1
chain_idx = 0
mon_idx = 0
op_idx = 0


# ==========================================
# misc.c Equivalents
# ==========================================

def generate_random_ordering(n):
    global choose_idx, permute
    choose_idx = 1
    
    # Proper Fisher-Yates shuffle replacing the C pointer logic
    temp = list(range(1, n + 1))
    random.shuffle(temp)
    
    for i in range(1, n + 1):
        permute[i] = temp[i - 1]
        
    return 0
def choose_segment():
    global choose_idx, permute
    idx = choose_idx
    choose_idx += 1
    return permute[idx]

def math_logstar_n(n):
    i = 0
    v = float(n)
    while v >= 1:
        try:
            v = math.log2(v)
        except ValueError:
            pass
        i += 1
    return max(0, i - 1)

def math_N(n, h):
    v = float(n)
    for _ in range(h):
        try:
            v = math.log2(v)
        except ValueError:
            v = 1.0 
    return int(math.ceil(1.0 * n / v))

# ==========================================
# construct.c Equivalents
# ==========================================

def newnode():
    global q_idx
    if q_idx < QSIZE:
        res = q_idx
        q_idx += 1
        return res
    else:
        sys.stderr.write("newnode: Query-table overflow\n")
        return -1

def newtrap():
    global tr_idx
    if tr_idx < TRSIZE:
        tr[tr_idx].lseg = -1
        tr[tr_idx].rseg = -1
        tr[tr_idx].state = ST_VALID
        res = tr_idx
        tr_idx += 1
        return res
    else:
        sys.stderr.write("newtrap: Trapezoid-table overflow\n")
        return -1

def _max(yval, v0, v1):
    if v0.y > v1.y + C_EPS:
        yval.copy_from(v0)
    elif FP_EQUAL(v0.y, v1.y):
        if v0.x > v1.x + C_EPS:
            yval.copy_from(v0)
        else:
            yval.copy_from(v1)
    else:
        yval.copy_from(v1)
    return 0

def _min(yval, v0, v1):
    if v0.y < v1.y - C_EPS:
        yval.copy_from(v0)
    elif FP_EQUAL(v0.y, v1.y):
        if v0.x < v1.x:
            yval.copy_from(v0)
        else:
            yval.copy_from(v1)
    else:
        yval.copy_from(v1)
    return 0

def _greater_than(v0, v1):
    if v0.y > v1.y + C_EPS:
        return TRUE
    elif v0.y < v1.y - C_EPS:
        return FALSE
    else:
        return v0.x > v1.x

def _equal_to(v0, v1):
    return FP_EQUAL(v0.y, v1.y) and FP_EQUAL(v0.x, v1.x)

def _greater_than_equal_to(v0, v1):
    if v0.y > v1.y + C_EPS:
        return TRUE
    elif v0.y < v1.y - C_EPS:
        return FALSE
    else:
        return v0.x >= v1.x

def _less_than(v0, v1):
    if v0.y < v1.y - C_EPS:
        return TRUE
    elif v0.y > v1.y + C_EPS:
        return FALSE
    else:
        return v0.x < v1.x

def init_query_structure(segnum):
    global q_idx, tr_idx, tr, qs
    s = seg[segnum]

    q_idx = 1
    tr_idx = 1
    tr = [trap_t() for _ in range(TRSIZE)]
    qs = [node_t() for _ in range(QSIZE)]

    i1 = newnode()
    qs[i1].nodetype = T_Y
    _max(qs[i1].yval, s.v0, s.v1)
    root = i1

    i2 = newnode()
    qs[i1].right = i2
    qs[i2].nodetype = T_SINK
    qs[i2].parent = i1

    i3 = newnode()
    qs[i1].left = i3
    qs[i3].nodetype = T_Y
    _min(qs[i3].yval, s.v0, s.v1)
    qs[i3].parent = i1

    i4 = newnode()
    qs[i3].left = i4
    qs[i4].nodetype = T_SINK
    qs[i4].parent = i3

    i5 = newnode()
    qs[i3].right = i5
    qs[i5].nodetype = T_X
    qs[i5].segnum = segnum
    qs[i5].parent = i3

    i6 = newnode()
    qs[i5].left = i6
    qs[i6].nodetype = T_SINK
    qs[i6].parent = i5

    i7 = newnode()
    qs[i5].right = i7
    qs[i7].nodetype = T_SINK
    qs[i7].parent = i5

    t1 = newtrap() 
    t2 = newtrap() 
    t3 = newtrap() 
    t4 = newtrap() 

    tr[t1].hi.copy_from(qs[i1].yval)
    tr[t2].hi.copy_from(qs[i1].yval)
    tr[t4].lo.copy_from(qs[i1].yval)
    
    tr[t1].lo.copy_from(qs[i3].yval)
    tr[t2].lo.copy_from(qs[i3].yval)
    tr[t3].hi.copy_from(qs[i3].yval)
    
    tr[t4].hi.y = float(INFINITY)
    tr[t4].hi.x = float(INFINITY)
    tr[t3].lo.y = float(-INFINITY)
    tr[t3].lo.x = float(-INFINITY)
    
    tr[t1].rseg = segnum
    tr[t2].lseg = segnum
    tr[t1].u0 = t4
    tr[t2].u0 = t4
    tr[t1].d0 = t3
    tr[t2].d0 = t3
    tr[t4].d0 = t1
    tr[t3].u0 = t1
    tr[t4].d1 = t2
    tr[t3].u1 = t2

    tr[t1].sink = i6
    tr[t2].sink = i7
    tr[t3].sink = i4
    tr[t4].sink = i2

    tr[t1].state = ST_VALID
    tr[t2].state = ST_VALID
    tr[t3].state = ST_VALID
    tr[t4].state = ST_VALID

    qs[i2].trnum = t4
    qs[i4].trnum = t3
    qs[i6].trnum = t1
    qs[i7].trnum = t2

    s.is_inserted = True
    return root

def is_left_of(segnum, v):
    s = seg[segnum]
    area = 0.0

    if _greater_than(s.v1, s.v0): 
        if FP_EQUAL(s.v1.y, v.y):
            if v.x < s.v1.x: area = 1.0
            else: area = -1.0
        elif FP_EQUAL(s.v0.y, v.y):
            if v.x < s.v0.x: area = 1.0
            else: area = -1.0
        else:
            area = CROSS(s.v0, s.v1, v)
    else: 
        if FP_EQUAL(s.v1.y, v.y):
            if v.x < s.v1.x: area = 1.0
            else: area = -1.0
        elif FP_EQUAL(s.v0.y, v.y):
            if v.x < s.v0.x: area = 1.0
            else: area = -1.0
        else:
            area = CROSS(s.v1, s.v0, v)

    if area > 0.0: return TRUE
    else: return FALSE

def inserted(segnum, whichpt):
    if whichpt == FIRSTPT:
        return seg[seg[segnum].prev].is_inserted
    else:
        return seg[seg[segnum].next].is_inserted

def locate_endpoint(v, vo, r):
    rptr = qs[r]

    if rptr.nodetype == T_SINK:
        return rptr.trnum
    elif rptr.nodetype == T_Y:
        if _greater_than(v, rptr.yval): 
            return locate_endpoint(v, vo, rptr.right)
        elif _equal_to(v, rptr.yval): 
            if _greater_than(vo, rptr.yval):
                return locate_endpoint(v, vo, rptr.right)
            else:
                return locate_endpoint(v, vo, rptr.left)
        else:
            return locate_endpoint(v, vo, rptr.left)
    elif rptr.nodetype == T_X:
        if _equal_to(v, seg[rptr.segnum].v0) or _equal_to(v, seg[rptr.segnum].v1):
            if FP_EQUAL(v.y, vo.y): 
                if vo.x < v.x: return locate_endpoint(v, vo, rptr.left)
                else: return locate_endpoint(v, vo, rptr.right)
            elif is_left_of(rptr.segnum, vo):
                return locate_endpoint(v, vo, rptr.left)
            else:
                return locate_endpoint(v, vo, rptr.right)
        elif is_left_of(rptr.segnum, v):
            return locate_endpoint(v, vo, rptr.left)
        else:
            return locate_endpoint(v, vo, rptr.right)
    else:
        sys.stderr.write("Haggu !!!!!\n")
        return -1

def merge_trapezoids(segnum, tfirst, tlast, side):
    t = tfirst
    while t > 0 and _greater_than_equal_to(tr[t].lo, tr[tlast].lo):
        if side == S_LEFT:
            tnext0 = tr[t].d0
            tnext1 = tr[t].d1
            cond = ((tnext0 > 0 and tr[tnext0].rseg == segnum) or
                    (tnext1 > 0 and tr[tnext1].rseg == segnum))
            if tnext0 > 0 and tr[tnext0].rseg == segnum: tnext = tnext0
            else: tnext = tnext1
        else:
            tnext0 = tr[t].d0
            tnext1 = tr[t].d1
            cond = ((tnext0 > 0 and tr[tnext0].lseg == segnum) or
                    (tnext1 > 0 and tr[tnext1].lseg == segnum))
            if tnext0 > 0 and tr[tnext0].lseg == segnum: tnext = tnext0
            else: tnext = tnext1

        if cond:
            if tr[t].lseg == tr[tnext].lseg and tr[t].rseg == tr[tnext].rseg: 
                ptnext = qs[tr[tnext].sink].parent

                if qs[ptnext].left == tr[tnext].sink:
                    qs[ptnext].left = tr[t].sink
                else:
                    qs[ptnext].right = tr[t].sink 
                
                tr[t].d0 = tr[tnext].d0
                if tr[t].d0 > 0:
                    if tr[tr[t].d0].u0 == tnext: tr[tr[t].d0].u0 = t
                    elif tr[tr[t].d0].u1 == tnext: tr[tr[t].d0].u1 = t
                
                tr[t].d1 = tr[tnext].d1
                if tr[t].d1 > 0:
                    if tr[tr[t].d1].u0 == tnext: tr[tr[t].d1].u0 = t
                    elif tr[tr[t].d1].u1 == tnext: tr[tr[t].d1].u1 = t
                
                tr[t].lo.copy_from(tr[tnext].lo)
                tr[tnext].state = ST_INVALID 
            else:
                t = tnext
        else:
            t = tnext
    return 0

def add_segment(segnum):
    so = seg[segnum]
    tfirstr = tlastr = tfirstl = tlastl = 0
    tpt = point_t()
    tritop = 0
    tribot = 0
    is_swapped = 0
    tmptriseg = 0

    s = segment_t()
    s.copy_from(seg[segnum])

    if _greater_than(s.v1, s.v0): 
        tpt.copy_from(s.v0)
        s.v0.copy_from(s.v1)
        s.v1.copy_from(tpt)
        tmp = s.root0
        s.root0 = s.root1
        s.root1 = tmp
        is_swapped = True

    cnd0 = not inserted(segnum, LASTPT) if is_swapped else not inserted(segnum, FIRSTPT)
    if cnd0:
        tu = locate_endpoint(s.v0, s.v1, s.root0)
        tl = newtrap() 
        tr[tl].state = ST_VALID
        tr[tl].copy_from(tr[tu])
        
        tr[tu].lo.y = s.v0.y
        tr[tl].hi.y = s.v0.y
        tr[tu].lo.x = s.v0.x
        tr[tl].hi.x = s.v0.x
        
        tr[tu].d0 = tl
        tr[tu].d1 = 0
        tr[tl].u0 = tu
        tr[tl].u1 = 0

        tmp_d = tr[tl].d0
        if tmp_d > 0 and tr[tmp_d].u0 == tu: tr[tmp_d].u0 = tl
        if tmp_d > 0 and tr[tmp_d].u1 == tu: tr[tmp_d].u1 = tl

        tmp_d = tr[tl].d1
        if tmp_d > 0 and tr[tmp_d].u0 == tu: tr[tmp_d].u0 = tl
        if tmp_d > 0 and tr[tmp_d].u1 == tu: tr[tmp_d].u1 = tl

        i1 = newnode() 
        i2 = newnode() 
        sk = tr[tu].sink
        
        qs[sk].nodetype = T_Y
        qs[sk].yval.copy_from(s.v0)
        qs[sk].segnum = segnum 
        qs[sk].left = i2
        qs[sk].right = i1

        qs[i1].nodetype = T_SINK
        qs[i1].trnum = tu
        qs[i1].parent = sk

        qs[i2].nodetype = T_SINK
        qs[i2].trnum = tl
        qs[i2].parent = sk

        tr[tu].sink = i1
        tr[tl].sink = i2
        tfirst = tl
    else:
        tfirst = locate_endpoint(s.v0, s.v1, s.root0)
        tritop = 1

    cnd1 = not inserted(segnum, FIRSTPT) if is_swapped else not inserted(segnum, LASTPT)
    if cnd1:
        tu = locate_endpoint(s.v1, s.v0, s.root1)
        tl = newtrap() 
        tr[tl].state = ST_VALID
        tr[tl].copy_from(tr[tu])
        
        tr[tu].lo.y = s.v1.y
        tr[tl].hi.y = s.v1.y
        tr[tu].lo.x = s.v1.x
        tr[tl].hi.x = s.v1.x
        
        tr[tu].d0 = tl
        tr[tu].d1 = 0
        tr[tl].u0 = tu
        tr[tl].u1 = 0

        tmp_d = tr[tl].d0
        if tmp_d > 0 and tr[tmp_d].u0 == tu: tr[tmp_d].u0 = tl
        if tmp_d > 0 and tr[tmp_d].u1 == tu: tr[tmp_d].u1 = tl

        tmp_d = tr[tl].d1
        if tmp_d > 0 and tr[tmp_d].u0 == tu: tr[tmp_d].u0 = tl
        if tmp_d > 0 and tr[tmp_d].u1 == tu: tr[tmp_d].u1 = tl
        
        i1 = newnode() 
        i2 = newnode() 
        sk = tr[tu].sink
        
        qs[sk].nodetype = T_Y
        qs[sk].yval.copy_from(s.v1)
        qs[sk].segnum = segnum 
        qs[sk].left = i2
        qs[sk].right = i1

        qs[i1].nodetype = T_SINK
        qs[i1].trnum = tu
        qs[i1].parent = sk

        qs[i2].nodetype = T_SINK
        qs[i2].trnum = tl
        qs[i2].parent = sk

        tr[tu].sink = i1
        tr[tl].sink = i2
        tlast = tu
    else:
        tlast = locate_endpoint(s.v1, s.v0, s.root1)
        tribot = 1

    t = tfirst
    
    while t > 0 and _greater_than_equal_to(tr[t].lo, tr[tlast].lo):
        sk = tr[t].sink
        i1 = newnode() 
        i2 = newnode() 
        
        qs[sk].nodetype = T_X
        qs[sk].segnum = segnum
        qs[sk].left = i1
        qs[sk].right = i2

        qs[i1].nodetype = T_SINK 
        qs[i1].trnum = t
        qs[i1].parent = sk

        qs[i2].nodetype = T_SINK 
        tn = newtrap()
        qs[i2].trnum = tn
        tr[tn].state = ST_VALID
        qs[i2].parent = sk

        if t == tfirst:
            tfirstr = tn
        if _equal_to(tr[t].lo, tr[tlast].lo):
            tlastr = tn

        tr[tn].copy_from(tr[t])
        tr[t].sink = i1
        tr[tn].sink = i2
        t_sav = t
        tn_sav = tn

        if tr[t].d0 <= 0 and tr[t].d1 <= 0:
            sys.stderr.write("add_segment: error\n")
            break
        elif tr[t].d0 > 0 and tr[t].d1 <= 0:
            if tr[t].u0 > 0 and tr[t].u1 > 0:
                if tr[t].usave > 0:
                    if tr[t].uside == S_LEFT:
                        tr[tn].u0 = tr[t].u1
                        tr[t].u1 = -1
                        tr[tn].u1 = tr[t].usave
                        tr[tr[t].u0].d0 = t
                        tr[tr[tn].u0].d0 = tn
                        tr[tr[tn].u1].d0 = tn
                    else:
                        tr[tn].u1 = -1
                        tr[tn].u0 = tr[t].u1
                        tr[t].u1 = tr[t].u0
                        tr[t].u0 = tr[t].usave
                        tr[tr[t].u0].d0 = t
                        tr[tr[t].u1].d0 = t
                        tr[tr[tn].u0].d0 = tn
                    tr[t].usave = tr[tn].usave = 0
                else:
                    tr[tn].u0 = tr[t].u1
                    tr[t].u1 = tr[tn].u1 = -1
                    tr[tr[tn].u0].d0 = tn
            else:
                tmp_u = tr[t].u0
                td0 = tr[tmp_u].d0
                td1 = tr[tmp_u].d1
                if td0 > 0 and td1 > 0:
                    if tr[td0].rseg > 0 and not is_left_of(tr[td0].rseg, s.v1):
                        tr[t].u0 = tr[t].u1 = tr[tn].u1 = -1
                        tr[tr[tn].u0].d1 = tn
                    else:
                        tr[tn].u0 = tr[tn].u1 = tr[t].u1 = -1
                        tr[tr[t].u0].d0 = t
                else:
                    tr[tr[t].u0].d0 = t
                    tr[tr[t].u0].d1 = tn
            
            if FP_EQUAL(tr[t].lo.y, tr[tlast].lo.y) and FP_EQUAL(tr[t].lo.x, tr[tlast].lo.x) and tribot:
                if is_swapped: tmptriseg = seg[segnum].prev
                else: tmptriseg = seg[segnum].next
                
                if tmptriseg > 0 and is_left_of(tmptriseg, s.v0):
                    tr[tr[t].d0].u0 = t
                    tr[tn].d0 = tr[tn].d1 = -1
                else:
                    tr[tr[tn].d0].u1 = tn
                    tr[t].d0 = tr[t].d1 = -1
            else:
                if tr[tr[t].d0].u0 > 0 and tr[tr[t].d0].u1 > 0:
                    if tr[tr[t].d0].u0 == t:
                        tr[tr[t].d0].usave = tr[tr[t].d0].u1
                        tr[tr[t].d0].uside = S_LEFT
                    else:
                        tr[tr[t].d0].usave = tr[tr[t].d0].u0
                        tr[tr[t].d0].uside = S_RIGHT
                tr[tr[t].d0].u0 = t
                tr[tr[t].d0].u1 = tn
            t = tr[t].d0

        elif tr[t].d0 <= 0 and tr[t].d1 > 0:
            if tr[t].u0 > 0 and tr[t].u1 > 0:
                if tr[t].usave > 0:
                    if tr[t].uside == S_LEFT:
                        tr[tn].u0 = tr[t].u1
                        tr[t].u1 = -1
                        tr[tn].u1 = tr[t].usave
                        tr[tr[t].u0].d0 = t
                        tr[tr[tn].u0].d0 = tn
                        tr[tr[tn].u1].d0 = tn
                    else:
                        tr[tn].u1 = -1
                        tr[tn].u0 = tr[t].u1
                        tr[t].u1 = tr[t].u0
                        tr[t].u0 = tr[t].usave
                        tr[tr[t].u0].d0 = t
                        tr[tr[t].u1].d0 = t
                        tr[tr[tn].u0].d0 = tn
                    tr[t].usave = tr[tn].usave = 0
                else:
                    tr[tn].u0 = tr[t].u1
                    tr[t].u1 = tr[tn].u1 = -1
                    tr[tr[tn].u0].d0 = tn
            else:
                tmp_u = tr[t].u0
                td0 = tr[tmp_u].d0
                td1 = tr[tmp_u].d1
                if td0 > 0 and td1 > 0:
                    if tr[td0].rseg > 0 and not is_left_of(tr[td0].rseg, s.v1):
                        tr[t].u0 = tr[t].u1 = tr[tn].u1 = -1
                        tr[tr[tn].u0].d1 = tn
                    else:
                        tr[tn].u0 = tr[tn].u1 = tr[t].u1 = -1
                        tr[tr[t].u0].d0 = t
                else:
                    tr[tr[t].u0].d0 = t
                    tr[tr[t].u0].d1 = tn
            
            if FP_EQUAL(tr[t].lo.y, tr[tlast].lo.y) and FP_EQUAL(tr[t].lo.x, tr[tlast].lo.x) and tribot:
                if is_swapped: tmptriseg = seg[segnum].prev
                else: tmptriseg = seg[segnum].next

                if tmptriseg > 0 and is_left_of(tmptriseg, s.v0):
                    tr[tr[t].d1].u0 = t
                    tr[tn].d0 = tr[tn].d1 = -1
                else:
                    tr[tr[tn].d1].u1 = tn
                    tr[t].d0 = tr[t].d1 = -1
            else:
                if tr[tr[t].d1].u0 > 0 and tr[tr[t].d1].u1 > 0:
                    if tr[tr[t].d1].u0 == t:
                        tr[tr[t].d1].usave = tr[tr[t].d1].u1
                        tr[tr[t].d1].uside = S_LEFT
                    else:
                        tr[tr[t].d1].usave = tr[tr[t].d1].u0
                        tr[tr[t].d1].uside = S_RIGHT
                tr[tr[t].d1].u0 = t
                tr[tr[t].d1].u1 = tn
            t = tr[t].d1
        else:
            tmpseg = tr[tr[t].d0].rseg
            tmppt = point_t()
            i_d0 = False
            i_d1 = False
            
            if FP_EQUAL(tr[t].lo.y, s.v0.y):
                if tr[t].lo.x > s.v0.x: i_d0 = True
                else: i_d1 = True
            else:
                y0 = tr[t].lo.y
                tmppt.y = y0
                yt = (y0 - s.v0.y) / (s.v1.y - s.v0.y)
                tmppt.x = s.v0.x + yt * (s.v1.x - s.v0.x)
                if _less_than(tmppt, tr[t].lo): i_d0 = True
                else: i_d1 = True

            if tr[t].u0 > 0 and tr[t].u1 > 0:
                if tr[t].usave > 0:
                    if tr[t].uside == S_LEFT:
                        tr[tn].u0 = tr[t].u1
                        tr[t].u1 = -1
                        tr[tn].u1 = tr[t].usave
                        tr[tr[t].u0].d0 = t
                        tr[tr[tn].u0].d0 = tn
                        tr[tr[tn].u1].d0 = tn
                    else:
                        tr[tn].u1 = -1
                        tr[tn].u0 = tr[t].u1
                        tr[t].u1 = tr[t].u0
                        tr[t].u0 = tr[t].usave
                        tr[tr[t].u0].d0 = t
                        tr[tr[t].u1].d0 = t
                        tr[tr[tn].u0].d0 = tn
                    tr[t].usave = tr[tn].usave = 0
                else:
                    tr[tn].u0 = tr[t].u1
                    tr[tn].u1 = -1
                    tr[t].u1 = -1
                    tr[tr[tn].u0].d0 = tn
            else:
                tmp_u = tr[t].u0
                td0 = tr[tmp_u].d0
                td1 = tr[tmp_u].d1
                if td0 > 0 and td1 > 0:
                    if tr[td0].rseg > 0 and not is_left_of(tr[td0].rseg, s.v1):
                        tr[t].u0 = tr[t].u1 = tr[tn].u1 = -1
                        tr[tr[tn].u0].d1 = tn
                    else:
                        tr[tn].u0 = tr[tn].u1 = tr[t].u1 = -1
                        tr[tr[t].u0].d0 = t
                else:
                    tr[tr[t].u0].d0 = t
                    tr[tr[t].u0].d1 = tn
            
            if FP_EQUAL(tr[t].lo.y, tr[tlast].lo.y) and FP_EQUAL(tr[t].lo.x, tr[tlast].lo.x) and tribot:
                tr[tr[t].d0].u0 = t
                tr[tr[t].d0].u1 = -1
                tr[tr[t].d1].u0 = tn
                tr[tr[t].d1].u1 = -1

                tr[tn].d0 = tr[t].d1
                tr[t].d1 = tr[tn].d1 = -1
                tnext = tr[t].d1
            elif i_d0:
                tr[tr[t].d0].u0 = t
                tr[tr[t].d0].u1 = tn
                tr[tr[t].d1].u0 = tn
                tr[tr[t].d1].u1 = -1
                tr[t].d1 = -1
                tnext = tr[t].d0
            else:
                tr[tr[t].d0].u0 = t
                tr[tr[t].d0].u1 = -1
                tr[tr[t].d1].u0 = t
                tr[tr[t].d1].u1 = tn
                tr[tn].d0 = tr[t].d1
                tr[tn].d1 = -1
                tnext = tr[t].d1
            t = tnext
      
        tr[t_sav].rseg = segnum
        tr[tn_sav].lseg = segnum

    tfirstl = tfirst
    tlastl = tlast
    merge_trapezoids(segnum, tfirstl, tlastl, S_LEFT)
    merge_trapezoids(segnum, tfirstr, tlastr, S_RIGHT)

    seg[segnum].is_inserted = True
    return 0

def find_new_roots(segnum):
    s = seg[segnum]
    if s.is_inserted: return 0
    s.root0 = locate_endpoint(s.v0, s.v1, s.root0)
    s.root0 = tr[s.root0].sink
    s.root1 = locate_endpoint(s.v1, s.v0, s.root1)
    s.root1 = tr[s.root1].sink  
    return 0

def construct_trapezoids(nseg):
    root = init_query_structure(choose_segment())
    for i in range(1, nseg + 1):
        seg[i].root0 = root
        seg[i].root1 = root
  
    for h in range(1, math_logstar_n(nseg) + 1):
        for i in range(math_N(nseg, h - 1) + 1, math_N(nseg, h) + 1):
            add_segment(choose_segment())
        for i in range(1, nseg + 1):
            find_new_roots(i)
  
    for i in range(math_N(nseg, math_logstar_n(nseg)) + 1, nseg + 1):
        add_segment(choose_segment())

    return 0

# ==========================================
# monotone.c Equivalents
# ==========================================

def inside_polygon(t):
    rseg = t.rseg
    if t.state == ST_INVALID: return 0
    if t.lseg <= 0 or t.rseg <= 0: return 0
    if (t.u0 <= 0 and t.u1 <= 0) or (t.d0 <= 0 and t.d1 <= 0):
        return _greater_than(seg[rseg].v1, seg[rseg].v0)
    return 0

def newmon():
    global mon_idx
    mon_idx += 1
    return mon_idx

def new_chain_element():
    global chain_idx
    chain_idx += 1
    return chain_idx

def get_angle(vp0, vpnext, vp1):
    v0 = point_t()
    v1 = point_t()
    v0.x = vpnext.x - vp0.x
    v0.y = vpnext.y - vp0.y
    v1.x = vp1.x - vp0.x
    v1.y = vp1.y - vp0.y

    if CROSS_SINE(v0, v1) >= 0:
        return DOT(v0, v1) / LENGTH(v0) / LENGTH(v1)
    else:
        return (-1.0 * DOT(v0, v1) / LENGTH(v0) / LENGTH(v1) - 2)

def get_vertex_positions(v0, v1):
    vp0 = vert[v0]
    vp1 = vert[v1]
    
    angle = -4.0
    tp = 0
    for i in range(4):
        if vp0.vnext[i] <= 0: continue
        temp = get_angle(vp0.pt, vert[vp0.vnext[i]].pt, vp1.pt)
        if temp > angle:
            angle = temp
            tp = i

    angle = -4.0
    tq = 0
    for i in range(4):
        if vp1.vnext[i] <= 0: continue      
        temp = get_angle(vp1.pt, vert[vp1.vnext[i]].pt, vp0.pt)
        if temp > angle:
            angle = temp
            tq = i

    return tp, tq

def make_new_monotone_poly(mcur, v0, v1):
    vp0 = vert[v0]
    vp1 = vert[v1]

    ip, iq = get_vertex_positions(v0, v1)
    p = vp0.vpos[ip]
    q = vp1.vpos[iq]

    mnew = newmon()
    i = new_chain_element()
    j = new_chain_element()

    mchain[i].vnum = v0
    mchain[j].vnum = v1

    mchain[i].next = mchain[p].next
    mchain[mchain[p].next].prev = i
    mchain[i].prev = j
    mchain[j].next = i
    mchain[j].prev = mchain[q].prev
    mchain[mchain[q].prev].next = j

    mchain[p].next = q
    mchain[q].prev = p

    nf0 = vp0.nextfree
    nf1 = vp1.nextfree

    vp0.vnext[ip] = v1

    vp0.vpos[nf0] = i
    vp0.vnext[nf0] = mchain[mchain[i].next].vnum
    vp1.vpos[nf1] = j
    vp1.vnext[nf1] = v0

    vp0.nextfree += 1
    vp1.nextfree += 1

    mon[mcur] = p
    mon[mnew] = i
    return mnew

def monotonate_trapezoids(n):
    global vert, visited, mchain, mon, chain_idx, mon_idx
    vert = [vertexchain_t() for _ in range(SEGSIZE)]
    visited = [False] * TRSIZE
    mchain = [monchain_t() for _ in range(TRSIZE)]
    mon = [0] * SEGSIZE
    
    tr_start = 0
    for i in range(TRSIZE):
        if inside_polygon(tr[i]):
            tr_start = i
            break
            
    for i in range(1, n + 1):
        mchain[i].prev = seg[i].prev
        mchain[i].next = seg[i].next
        mchain[i].vnum = i
        vert[i].pt.copy_from(seg[i].v0)
        vert[i].vnext[0] = seg[i].next
        vert[i].vpos[0] = i
        vert[i].nextfree = 1

    chain_idx = n
    mon_idx = 0
    mon[0] = 1

    if tr[tr_start].u0 > 0:
        traverse_polygon(0, tr_start, tr[tr_start].u0, TR_FROM_UP)
    elif tr[tr_start].d0 > 0:
        traverse_polygon(0, tr_start, tr[tr_start].d0, TR_FROM_DN)
  
    return newmon()

def traverse_polygon(mcur, trnum, from_tr, dir):
    t = tr[trnum]
    retval = 0
    do_switch = False

    if trnum <= 0 or visited[trnum]:
        return 0

    visited[trnum] = True

    if t.u0 <= 0 and t.u1 <= 0:
        if t.d0 > 0 and t.d1 > 0: 
            v0 = tr[t.d1].lseg
            v1 = t.lseg
            if from_tr == t.d1:
                do_switch = True
                mnew = make_new_monotone_poly(mcur, v1, v0)
                traverse_polygon(mcur, t.d1, trnum, TR_FROM_UP)
                traverse_polygon(mnew, t.d0, trnum, TR_FROM_UP)
            else:
                mnew = make_new_monotone_poly(mcur, v0, v1)
                traverse_polygon(mcur, t.d0, trnum, TR_FROM_UP)
                traverse_polygon(mnew, t.d1, trnum, TR_FROM_UP)
        else:
            retval = SP_NOSPLIT
            traverse_polygon(mcur, t.u0, trnum, TR_FROM_DN)
            traverse_polygon(mcur, t.u1, trnum, TR_FROM_DN)
            traverse_polygon(mcur, t.d0, trnum, TR_FROM_UP)
            traverse_polygon(mcur, t.d1, trnum, TR_FROM_UP)
  
    elif t.d0 <= 0 and t.d1 <= 0:
        if t.u0 > 0 and t.u1 > 0: 
            v0 = t.rseg
            v1 = tr[t.u0].rseg
            if from_tr == t.u1:
                do_switch = True
                mnew = make_new_monotone_poly(mcur, v1, v0)
                traverse_polygon(mcur, t.u1, trnum, TR_FROM_DN)
                traverse_polygon(mnew, t.u0, trnum, TR_FROM_DN)	    
            else:
                mnew = make_new_monotone_poly(mcur, v0, v1)
                traverse_polygon(mcur, t.u0, trnum, TR_FROM_DN)
                traverse_polygon(mnew, t.u1, trnum, TR_FROM_DN)
        else:
            retval = SP_NOSPLIT
            traverse_polygon(mcur, t.u0, trnum, TR_FROM_DN)
            traverse_polygon(mcur, t.u1, trnum, TR_FROM_DN)
            traverse_polygon(mcur, t.d0, trnum, TR_FROM_UP)
            traverse_polygon(mcur, t.d1, trnum, TR_FROM_UP)
            
    elif t.u0 > 0 and t.u1 > 0: 
        if t.d0 > 0 and t.d1 > 0: 
            v0 = tr[t.d1].lseg
            v1 = tr[t.u0].rseg
            retval = SP_2UP_2DN
            if (dir == TR_FROM_DN and t.d1 == from_tr) or (dir == TR_FROM_UP and t.u1 == from_tr):
                do_switch = True
                mnew = make_new_monotone_poly(mcur, v1, v0)
                traverse_polygon(mcur, t.u1, trnum, TR_FROM_DN)
                traverse_polygon(mcur, t.d1, trnum, TR_FROM_UP)
                traverse_polygon(mnew, t.u0, trnum, TR_FROM_DN)
                traverse_polygon(mnew, t.d0, trnum, TR_FROM_UP)
            else:
                mnew = make_new_monotone_poly(mcur, v0, v1)
                traverse_polygon(mcur, t.u0, trnum, TR_FROM_DN)
                traverse_polygon(mcur, t.d0, trnum, TR_FROM_UP)
                traverse_polygon(mnew, t.u1, trnum, TR_FROM_DN)
                traverse_polygon(mnew, t.d1, trnum, TR_FROM_UP)	      
        else: 
            if _equal_to(t.lo, seg[t.lseg].v1):
                v0 = tr[t.u0].rseg
                v1 = seg[t.lseg].next
                retval = SP_2UP_LEFT
                if dir == TR_FROM_UP and t.u0 == from_tr:
                    do_switch = True
                    mnew = make_new_monotone_poly(mcur, v1, v0)
                    traverse_polygon(mcur, t.u0, trnum, TR_FROM_DN)
                    traverse_polygon(mnew, t.d0, trnum, TR_FROM_UP)
                    traverse_polygon(mnew, t.u1, trnum, TR_FROM_DN)
                    traverse_polygon(mnew, t.d1, trnum, TR_FROM_UP)
                else:
                    mnew = make_new_monotone_poly(mcur, v0, v1)
                    traverse_polygon(mcur, t.u1, trnum, TR_FROM_DN)
                    traverse_polygon(mcur, t.d0, trnum, TR_FROM_UP)
                    traverse_polygon(mcur, t.d1, trnum, TR_FROM_UP)
                    traverse_polygon(mnew, t.u0, trnum, TR_FROM_DN)
            else:
                v0 = t.rseg
                v1 = tr[t.u0].rseg	
                retval = SP_2UP_RIGHT
                if dir == TR_FROM_UP and t.u1 == from_tr:
                    do_switch = True
                    mnew = make_new_monotone_poly(mcur, v1, v0)
                    traverse_polygon(mcur, t.u1, trnum, TR_FROM_DN)
                    traverse_polygon(mnew, t.d1, trnum, TR_FROM_UP)
                    traverse_polygon(mnew, t.d0, trnum, TR_FROM_UP)
                    traverse_polygon(mnew, t.u0, trnum, TR_FROM_DN)
                else:
                    mnew = make_new_monotone_poly(mcur, v0, v1)
                    traverse_polygon(mcur, t.u0, trnum, TR_FROM_DN)
                    traverse_polygon(mcur, t.d0, trnum, TR_FROM_UP)
                    traverse_polygon(mcur, t.d1, trnum, TR_FROM_UP)
                    traverse_polygon(mnew, t.u1, trnum, TR_FROM_DN)

    elif t.u0 > 0 or t.u1 > 0: 
        if t.d0 > 0 and t.d1 > 0: 
            if _equal_to(t.hi, seg[t.lseg].v0):
                v0 = tr[t.d1].lseg
                v1 = t.lseg
                retval = SP_2DN_LEFT
                if not (dir == TR_FROM_DN and t.d0 == from_tr):
                    do_switch = True
                    mnew = make_new_monotone_poly(mcur, v1, v0)
                    traverse_polygon(mcur, t.u1, trnum, TR_FROM_DN)
                    traverse_polygon(mcur, t.d1, trnum, TR_FROM_UP)
                    traverse_polygon(mcur, t.u0, trnum, TR_FROM_DN)
                    traverse_polygon(mnew, t.d0, trnum, TR_FROM_UP)
                else:
                    mnew = make_new_monotone_poly(mcur, v0, v1)
                    traverse_polygon(mcur, t.d0, trnum, TR_FROM_UP)
                    traverse_polygon(mnew, t.u0, trnum, TR_FROM_DN)
                    traverse_polygon(mnew, t.u1, trnum, TR_FROM_DN)
                    traverse_polygon(mnew, t.d1, trnum, TR_FROM_UP)	      
            else:
                v0 = tr[t.d1].lseg
                v1 = seg[t.rseg].next
                retval = SP_2DN_RIGHT	    
                if dir == TR_FROM_DN and t.d1 == from_tr:
                    do_switch = True
                    mnew = make_new_monotone_poly(mcur, v1, v0)
                    traverse_polygon(mcur, t.d1, trnum, TR_FROM_UP)
                    traverse_polygon(mnew, t.u1, trnum, TR_FROM_DN)
                    traverse_polygon(mnew, t.u0, trnum, TR_FROM_DN)
                    traverse_polygon(mnew, t.d0, trnum, TR_FROM_UP)
                else:
                    mnew = make_new_monotone_poly(mcur, v0, v1)
                    traverse_polygon(mcur, t.u0, trnum, TR_FROM_DN)
                    traverse_polygon(mcur, t.d0, trnum, TR_FROM_UP)
                    traverse_polygon(mcur, t.u1, trnum, TR_FROM_DN)
                    traverse_polygon(mnew, t.d1, trnum, TR_FROM_UP)
        else: 
            if _equal_to(t.hi, seg[t.lseg].v0) and _equal_to(t.lo, seg[t.rseg].v0):
                v0 = t.rseg
                v1 = t.lseg
                retval = SP_SIMPLE_LRDN
                if dir == TR_FROM_UP:
                    do_switch = True
                    mnew = make_new_monotone_poly(mcur, v1, v0)
                    traverse_polygon(mcur, t.u0, trnum, TR_FROM_DN)
                    traverse_polygon(mcur, t.u1, trnum, TR_FROM_DN)
                    traverse_polygon(mnew, t.d1, trnum, TR_FROM_UP)
                    traverse_polygon(mnew, t.d0, trnum, TR_FROM_UP)
                else:
                    mnew = make_new_monotone_poly(mcur, v0, v1)
                    traverse_polygon(mcur, t.d1, trnum, TR_FROM_UP)
                    traverse_polygon(mcur, t.d0, trnum, TR_FROM_UP)
                    traverse_polygon(mnew, t.u0, trnum, TR_FROM_DN)
                    traverse_polygon(mnew, t.u1, trnum, TR_FROM_DN)
            elif _equal_to(t.hi, seg[t.rseg].v1) and _equal_to(t.lo, seg[t.lseg].v1):
                v0 = seg[t.rseg].next
                v1 = seg[t.lseg].next
                retval = SP_SIMPLE_LRUP
                if dir == TR_FROM_UP:
                    do_switch = True
                    mnew = make_new_monotone_poly(mcur, v1, v0)
                    traverse_polygon(mcur, t.u0, trnum, TR_FROM_DN)
                    traverse_polygon(mcur, t.u1, trnum, TR_FROM_DN)
                    traverse_polygon(mnew, t.d1, trnum, TR_FROM_UP)
                    traverse_polygon(mnew, t.d0, trnum, TR_FROM_UP)
                else:
                    mnew = make_new_monotone_poly(mcur, v0, v1)
                    traverse_polygon(mcur, t.d1, trnum, TR_FROM_UP)
                    traverse_polygon(mcur, t.d0, trnum, TR_FROM_UP)
                    traverse_polygon(mnew, t.u0, trnum, TR_FROM_DN)
                    traverse_polygon(mnew, t.u1, trnum, TR_FROM_DN)
            else:
                retval = SP_NOSPLIT
                traverse_polygon(mcur, t.u0, trnum, TR_FROM_DN)
                traverse_polygon(mcur, t.d0, trnum, TR_FROM_UP)
                traverse_polygon(mcur, t.u1, trnum, TR_FROM_DN)
                traverse_polygon(mcur, t.d1, trnum, TR_FROM_UP)	      	      

    return retval

def triangulate_single_polygon(nvert, posmax, side, op):
    global op_idx
    rc = [0] * SEGSIZE
    ri = 0
    
    if side == TRI_RHS:
        rc[0] = mchain[posmax].vnum
        tmp = mchain[posmax].next
        rc[1] = mchain[tmp].vnum
        ri = 1
        vpos = mchain[tmp].next
        v = mchain[vpos].vnum
        endv = mchain[mchain[posmax].prev].vnum
        if endv == 0: endv = nvert
    else:
        tmp = mchain[posmax].next
        rc[0] = mchain[tmp].vnum
        tmp = mchain[tmp].next
        rc[1] = mchain[tmp].vnum
        ri = 1
        vpos = mchain[tmp].next
        v = mchain[vpos].vnum
        endv = mchain[posmax].vnum
  
    while v != endv or ri > 1:
        if ri > 0:
            if CROSS(vert[v].pt, vert[rc[ri - 1]].pt, vert[rc[ri]].pt) > 0:
                op[op_idx][0] = rc[ri - 1]
                op[op_idx][1] = rc[ri]
                op[op_idx][2] = v
                op_idx += 1
                ri -= 1
            else:
                ri += 1
                rc[ri] = v
                vpos = mchain[vpos].next
                v = mchain[vpos].vnum
        else:
            ri += 1
            rc[ri] = v
            vpos = mchain[vpos].next
            v = mchain[vpos].vnum
            
    op[op_idx][0] = rc[ri - 1]
    op[op_idx][1] = rc[ri]
    op[op_idx][2] = v
    op_idx += 1
    ri -= 1
    return 0

def triangulate_monotone_polygons(nvert, nmonpoly, op):
    global op_idx
    op_idx = 0
    for i in range(nmonpoly):
        vcount = 1
        processed = False
        vfirst = mchain[mon[i]].vnum
        
        ymax = point_t()
        ymin = point_t()
        ymax.copy_from(vert[vfirst].pt)
        ymin.copy_from(vert[vfirst].pt)
        
        posmax = posmin = mon[i]
        mchain[mon[i]].marked = True
        p = mchain[mon[i]].next
        
        while True:
            v = mchain[p].vnum
            if v == vfirst: break
            
            if mchain[p].marked:
                processed = True
                break
            else:
                mchain[p].marked = True

            if _greater_than(vert[v].pt, ymax):
                ymax.copy_from(vert[v].pt)
                posmax = p
            if _less_than(vert[v].pt, ymin):
                ymin.copy_from(vert[v].pt)
                posmin = p
                
            p = mchain[p].next
            vcount += 1

        if processed: continue
      
        if vcount == 3:
            op[op_idx][0] = mchain[p].vnum
            op[op_idx][1] = mchain[mchain[p].next].vnum
            op[op_idx][2] = mchain[mchain[p].prev].vnum
            op_idx += 1
        else:
            v = mchain[mchain[posmax].next].vnum
            if _equal_to(vert[v].pt, ymin):
                triangulate_single_polygon(nvert, posmax, TRI_LHS, op)
            else:
                triangulate_single_polygon(nvert, posmax, TRI_RHS, op)
  
    return op_idx


# ==========================================
# tri.c Equivalents
# ==========================================

def initialise(n):
    for i in range(1, n + 1):
        seg[i].is_inserted = False
    generate_random_ordering(n)
    return 0

def triangulate_polygon(ncontours, cntr, vertices, triangles):
    global seg
    seg = [segment_t() for _ in range(SEGSIZE)]
    ccount = 0
    i = 1
  
    while ccount < ncontours:
        npoints = cntr[ccount]
        first = i
        last = first + npoints - 1
        for j in range(npoints):
            seg[i].v0.x = vertices[i][0]
            seg[i].v0.y = vertices[i][1]

            if i == last:
                seg[i].next = first
                seg[i].prev = i - 1
                seg[i-1].v1.copy_from(seg[i].v0)
            elif i == first:
                seg[i].next = i + 1
                seg[i].prev = last
                seg[last].v1.copy_from(seg[i].v0)
            else:
                seg[i].prev = i - 1
                seg[i].next = i + 1
                seg[i-1].v1.copy_from(seg[i].v0)
            seg[i].is_inserted = False
            i += 1
        ccount += 1
  
    n = i - 1
    initialise(n)
    construct_trapezoids(n)
    nmonpoly = monotonate_trapezoids(n)
    triangulate_monotone_polygons(n, nmonpoly, triangles)
    return 0

def is_point_inside_polygon(vertex):
    v = point_t()
    v.x = vertex[0]
    v.y = vertex[1]
    
    trnum = locate_endpoint(v, v, 1)
    t = tr[trnum]
    
    if t.state == ST_INVALID: return False
    if t.lseg <= 0 or t.rseg <= 0: return False
    rseg = t.rseg
    return _greater_than_equal_to(seg[rseg].v1, seg[rseg].v0)

# ==========================================
# driver.c Equivalents
# ==========================================

def poly_area(v, n):
    a = 0.0
    for i in range(n):
        a += v[i][0] * v[(i + 1) % n][1] - v[(i + 1) % n][0] * v[i][1]
    return a / 2.0

def reverse_poly(v, n):
    for i in range(n // 2):
        tx, ty = v[i][0], v[i][1]
        v[i][0], v[i][1] = v[n - 1 - i][0], v[n - 1 - i][1]
        v[n - 1 - i][0], v[n - 1 - i][1] = tx, ty

def swap_heap(i, j, heap, pos):
    heap[i], heap[j] = heap[j], heap[i]
    pos[heap[i]] = i     
    pos[heap[j]] = j

def sift_down(idx, size, heap, pos, active_degree):
    max_idx = idx
    left = 2 * idx
    right = 2 * idx + 1

    if left <= size and active_degree[heap[left]] > active_degree[heap[max_idx]]:
        max_idx = left
    if right <= size and active_degree[heap[right]] > active_degree[heap[max_idx]]:
        max_idx = right

    if max_idx != idx:
        swap_heap(idx, max_idx, heap, pos)
        sift_down(max_idx, size, heap, pos, active_degree)

# ==========================================
# visualize.py Equivalents
# ==========================================

def plot_gallery(filename="output.txt"):
    try:
        with open(filename, 'r') as f:
            lines = f.read().splitlines()
    except FileNotFoundError:
        return
        
    triangles = []
    guards = []
    test_case = 1
    mode = None
    
    for line in lines:
        line = line.strip()
        if not line: continue
            
        if line == "TRIANGLES":
            mode = "triangles"
            triangles = []
            continue
        elif line.startswith("GUARDS"):
            mode = "guards"
            guards = []
            continue
        elif line == "END":
            fig, ax = plt.subplots(figsize=(10, 10))
            for tri in triangles:
                x = [tri[0], tri[2], tri[4], tri[0]]
                y = [tri[1], tri[3], tri[5], tri[1]]
                ax.plot(x, y, 'b-', linewidth=0.5, alpha=0.6)
                ax.fill(x, y, 'skyblue', alpha=0.3)
                
            if guards:
                gx, gy = zip(*guards)
                ax.scatter(gx, gy, color='green', s=70, zorder=5, label=f'Guards (k={len(guards)})')
                
            ax.set_aspect('equal')
            ax.set_title(f"Test Case {test_case}: Art Gallery Guard Placement")
            plt.tight_layout()
            plt.savefig(f"fig_{test_case}.png")
            plt.close() # Close to avoid memory leak with multiple figures
            
            test_case += 1
            mode = None
            continue
        
        if mode == "triangles":
            parts = list(map(float, line.split()))
            if len(parts) == 6: triangles.append(parts)
        elif mode == "guards":
            parts = list(map(float, line.split()))
            if len(parts) == 2: guards.append(parts)

# ==========================================
# Main Integration / Entry Point
# ==========================================

def main():
    input_data = sys.stdin.read().split()
    if not input_data:
        return
    
    tokens = iter(input_data)
    try:
        T_str = next(tokens)
        T = int(T_str)
    except StopIteration:
        return

    N = T
    output_lines = []

    while T > 0:
        T -= 1
        v0 = int(next(tokens))
        outer = []
        for _ in range(v0):
            outer.append([float(next(tokens)), float(next(tokens))])
            
        if poly_area(outer, v0) < 0:
            reverse_poly(outer, v0)

        h = int(next(tokens))
        hole_counts = [0] * h
        holes = []
        
        for i in range(h):
            hole_counts[i] = int(next(tokens))
            temp = []
            for _ in range(hole_counts[i]):
                temp.append([float(next(tokens)), float(next(tokens))])
            
            if poly_area(temp, hole_counts[i]) > 0:
                reverse_poly(temp, hole_counts[i])
            holes.append(temp)

        total_pts = v0
        for count in hole_counts:
            total_pts += count

        cntr = [0] * (h + 1)
        vertices = [[0.0, 0.0] for _ in range(total_pts + 1)]
        
        max_tris = 3 * total_pts + 10
        triangles = [[0, 0, 0] for _ in range(max_tris)]

        idx = 1
        cntr[0] = v0
        for i in range(v0):
            vertices[idx][0] = outer[i][0]
            vertices[idx][1] = outer[i][1]
            idx += 1
            
        for i in range(h):
            cntr[i + 1] = hole_counts[i]
            for j in range(hole_counts[i]):
                vertices[idx][0] = holes[i][j][0]
                vertices[idx][1] = holes[i][j][1]
                idx += 1

        triangulate_polygon(h + 1, cntr, vertices, triangles)
        
        actual_tris = 0
        while actual_tris < max_tris and triangles[actual_tris][0] > 0:
            actual_tris += 1

        # ==========================================
        # GUARD PLACEMENT ALGORITHM 
        # ==========================================
        math_bound = (total_pts + h) // 3

        degree = [0] * (total_pts + 1)
        active_degree = [0] * (total_pts + 1)
        adj_tris = [[] for _ in range(total_pts + 1)]
        covered = [0] * actual_tris

        for t in range(actual_tris):
            for k in range(3):
                degree[triangles[t][k]] += 1

        for v in range(1, total_pts + 1):
            active_degree[v] = degree[v]

        for t in range(actual_tris):
            for k in range(3):
                v = triangles[t][k]
                adj_tris[v].append(t)

        heap_size = total_pts
        heap = [0] * (heap_size + 1)
        pos = [0] * (total_pts + 1)

        for v in range(1, total_pts + 1):
            heap[v] = v
            pos[v] = v
            
        for i in range(heap_size // 2, 0, -1):
            sift_down(i, heap_size, heap, pos, active_degree)

        uncovered_count = actual_tris
        guards_idx = [0] * total_pts
        g_cnt = 0

        while uncovered_count > 0 and g_cnt < math_bound and heap_size > 0:
            best_v = heap[1]
            max_covers = active_degree[best_v]

            if max_covers == 0: break

            guards_idx[g_cnt] = best_v
            g_cnt += 1
            active_degree[best_v] = 0

            swap_heap(1, heap_size, heap, pos)
            heap_size -= 1
            sift_down(1, heap_size, heap, pos, active_degree)

            for t in adj_tris[best_v]:
                if not covered[t]:
                    covered[t] = 1
                    uncovered_count -= 1
                    
                    for k in range(3):
                        u = triangles[t][k]
                        if active_degree[u] > 0:
                            active_degree[u] -= 1
                            sift_down(pos[u], heap_size, heap, pos, active_degree)

        # ==========================================
        # STDOUT FORMATTING
        # ==========================================
        output_lines.append(f"TEST-CASE {N - T}")
        output_lines.append("TRIANGLES")
        for i in range(actual_tris):
            v1, v2, v3 = triangles[i][0], triangles[i][1], triangles[i][2]
            line = f"{vertices[v1][0]:f} {vertices[v1][1]:f} {vertices[v2][0]:f} {vertices[v2][1]:f} {vertices[v3][0]:f} {vertices[v3][1]:f}"
            output_lines.append(line)
        
        output_lines.append(f"GUARDS {math_bound}")
        for i in range(math_bound):
            pt_idx = guards_idx[i] if i < g_cnt else (guards_idx[0] if g_cnt > 0 else 1)
            output_lines.append(f"{vertices[pt_idx][0]:f} {vertices[pt_idx][1]:f}")
            
        output_lines.append("END")

    # Write strictly to file and standard output
    output_text = "\n".join(output_lines) + "\n"
    sys.stdout.write(output_text)
    
    with open("output.txt", "w") as f:
        f.write(output_text)

    # Plot the result
    plot_gallery("output.txt")

if __name__ == "__main__":
    main()