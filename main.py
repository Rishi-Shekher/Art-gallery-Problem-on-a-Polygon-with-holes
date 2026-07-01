import sys
import math
import random
import heapq
import matplotlib.pyplot as plt

sys.setrecursionlimit(2000000)

T_X = 1
T_Y = 2
T_end = 3

SEGS = 50000
QSIZE = 8 * SEGS
TRSIZE = 4 * SEGS

TRUE = 1
FALSE = 0

FIRST = 1
SECOND = 2

INF = 1 << 30
EPS = 1.0e-7


class Point:
    __slots__ = ['x', 'y']
    def __init__(self):
        self.x = 0.0
        self.y = 0.0

    def set_eq(self, other):
        self.x = other.x
        self.y = other.y

class Seg:
    __slots__ = ['o1', 'o2', 'exists', 'x0', 'x1', 'next', 'prev']
    def __init__(self):
        self.o1 = Point()
        self.o2 = Point()
        self.exists = False
        self.x0 = 0
        self.x1 = 0
        self.next = 0
        self.prev = 0

    def set_eq(self, other):
        self.o1.set_eq(other.o1)
        self.o2.set_eq(other.o2)
        self.exists = other.exists
        self.x0 = other.x0
        self.x1 = other.x1
        self.next = other.next
        self.prev = other.prev

class Trap:
    __slots__ = ['ll', 'rr', 'mx', 'mn', 'r0', 'r1', 'd0', 'd1', 'end', 'sve', 'sde', 'state']
    def __init__(self):
        self.ll = 0
        self.rr = 0
        self.mx = Point()
        self.mn = Point()
        self.r0 = 0
        self.r1 = 0
        self.d0 = 0
        self.d1 = 0
        self.end = 0
        self.sve = 0
        self.sde = 0
        self.state = 0

    def set_eq(self, other):
        self.ll = other.ll
        self.rr = other.rr
        self.mx.set_eq(other.mx)
        self.mn.set_eq(other.mn)
        self.r0 = other.r0
        self.r1 = other.r1
        self.d0 = other.d0
        self.d1 = other.d1
        self.end = other.end
        self.sve = other.sve
        self.sde = other.sde
        self.state = other.state

class Node:
    __slots__ = ['type', 'num', 'val', 'tid', 'fa', 'l', 'r']
    def __init__(self):
        self.type = 0
        self.num = 0
        self.val = Point()
        self.tid = 0
        self.fa = 0
        self.l = 0
        self.r = 0

class MMC:
    __slots__ = ['num', 'next', 'prev', 'ma']
    def __init__(self):
        self.num = 0
        self.next = 0
        self.prev = 0
        self.ma = False

class VCH:
    __slots__ = ['pt', 'nxt', 'pos', 'nnf']
    def __init__(self):
        self.pt = Point()
        self.nxt = [0, 0, 0, 0]
        self.pos = [0, 0, 0, 0]
        self.nnf = 0



l = 1
r = 2

VALID = 1
INVALID = 2

LLUP = 1
LLDOWN = 2
UP_DOWN = 3
UP_LEFT = 4



def DOT(o1, o2):
    return (o1.x * o2.x + o1.y * o2.y)

def EQ(s, ii):
    return abs(s - ii) <= EPS

def DET(o1, o2):
    return (o1.x * o2.y - o2.x * o1.y)

def LEN(o1):
    return math.sqrt(o1.x * o1.x + o1.y * o1.y)

def CROSS(o1, o2, v2):
    return ((o2.x - o1.x) * (v2.y - o1.y) - (o2.y - o1.y) * (v2.x - o1.x))


qs = [None] * QSIZE
tng = [None] * TRSIZE
seg = [None] * SEGS
chain = [None] * TRSIZE
vertices = [None] * SEGS
poly = [0] * SEGS
vis = [False] * TRSIZE
perm = [0] * SEGS

qid = 1
trid = 1
cid = 1
chid = 0
mid = 0
oid = 0


UP_RIGHT = 5
DOWN_LEFT = 6
DOWN_RIGHT = 7
NOSP = -1

TU = 1
TD = 2

TRL = 1
TRR = 2


def GEN(n):
    global cid, perm
    cid = 1
    ff = list(range(1, n + 1))
    random.shuffle(ff)
    for i in range(1, n + 1):
        perm[i] = ff[i - 1]
    return 0

def SELECT():
    global cid, perm
    idx = cid
    cid += 1
    return perm[idx]

def LGG(n):
    i = 0
    v = float(n)
    while v >= 1:
        try:
            v = math.log2(v)
        except ValueError:
            pass
        i += 1
    return max(0, i - 1)

def LLV(n, h):
    v = float(n)
    for _ in range(h):
        try:
            v = math.log2(v)
        except ValueError:
            v = 1.0 
    return int(math.ceil(1.0 * n / v))



def NN():
    global qid
    res = qid
    if qs[res] is None:
        qs[res] = Node()
    else:
        n = qs[res]
        n.type = 0; n.num = 0; n.tid = 0
        n.fa = 0; n.l = 0; n.r = 0
    qid += 1
    return res

def NNT():
    global trid
    res = trid
    if tng[res] is None:
        tng[res] = Trap()
    ii = tng[res]
    ii.ll = -1; ii.rr = -1; ii.state = VALID
    ii.r0 = 0; ii.r1 = 0; ii.d0 = 0; ii.d1 = 0
    ii.end = 0; ii.sve = 0; ii.sde = 0
    trid += 1
    return res

def MAX(val, o1, o2):
    if o1.y > o2.y + EPS:
        val.set_eq(o1)
    elif EQ(o1.y, o2.y):
        if o1.x > o2.x + EPS:
            val.set_eq(o1)
        else:
            val.set_eq(o2)
    else:
        val.set_eq(o2)
    return 0

def MIN(val, o1, o2):
    if o1.y < o2.y - EPS:
        val.set_eq(o1)
    elif EQ(o1.y, o2.y):
        if o1.x < o2.x:
            val.set_eq(o1)
        else:
            val.set_eq(o2)
    else:
        val.set_eq(o2)
    return 0

def GT(o1, o2):
    if o1.y > o2.y + EPS: return TRUE
    elif o1.y < o2.y - EPS: return FALSE
    else: return o1.x > o2.x

def ETO(o1, o2):
    return EQ(o1.y, o2.y) and EQ(o1.x, o2.x)

def GTE(o1, o2):
    if o1.y > o2.y + EPS: return TRUE
    elif o1.y < o2.y - EPS: return FALSE
    else: return o1.x >= o2.x

def LT(o1, o2):
    if o1.y < o2.y - EPS: return TRUE
    elif o1.y > o2.y + EPS: return FALSE
    else: return o1.x < o2.x

def INIT(num):
    global qid, trid, tng, qs
    s = seg[num]

    qid = 1
    trid = 1

    n1 = NN()
    qs[n1].type = T_Y
    MAX(qs[n1].val, s.o1, s.o2)
    root = n1

    n2 = NN()
    qs[n1].r = n2
    qs[n2].type = T_end
    qs[n2].fa = n1

    n3 = NN()
    qs[n1].l = n3
    qs[n3].type = T_Y
    MIN(qs[n3].val, s.o1, s.o2)
    qs[n3].fa = n1

    n4 = NN()
    qs[n3].l = n4
    qs[n4].type = T_end
    qs[n4].fa = n3

    n5 = NN()
    qs[n3].r = n5
    qs[n5].type = T_X
    qs[n5].num = num
    qs[n5].fa = n3

    n6 = NN()
    qs[n5].l = n6
    qs[n6].type = T_end
    qs[n6].fa = n5

    n7 = NN()
    qs[n5].r = n7
    qs[n7].type = T_end
    qs[n7].fa = n5

    t1 = NNT() 
    t2 = NNT() 
    t3 = NNT() 
    t4 = NNT() 

    tng[t1].mx.set_eq(qs[n1].val)
    tng[t2].mx.set_eq(qs[n1].val)
    tng[t4].mn.set_eq(qs[n1].val)
    
    tng[t1].mn.set_eq(qs[n3].val)
    tng[t2].mn.set_eq(qs[n3].val)
    tng[t3].mx.set_eq(qs[n3].val)
    
    tng[t4].mx.y = float(INF)
    tng[t4].mx.x = float(INF)
    tng[t3].mn.y = float(-INF)
    tng[t3].mn.x = float(-INF)
    
    tng[t1].rr = num
    tng[t2].ll = num
    tng[t1].r0 = t4
    tng[t2].r0 = t4
    tng[t1].d0 = t3
    tng[t2].d0 = t3
    tng[t4].d0 = t1
    tng[t3].r0 = t1
    tng[t4].d1 = t2
    tng[t3].r1 = t2

    tng[t1].end = n6
    tng[t2].end = n7
    tng[t3].end = n4
    tng[t4].end = n2

    tng[t1].state = VALID
    tng[t2].state = VALID
    tng[t3].state = VALID
    tng[t4].state = VALID

    qs[n2].tid = t4
    qs[n4].tid = t3
    qs[n6].tid = t1
    qs[n7].tid = t2

    s.exists = True
    return root

def left(num, v):
    s = seg[num]
    ans = 0.0

    if GT(s.o2, s.o1): 
        if EQ(s.o2.y, v.y):
            if v.x < s.o2.x: ans = 1.0
            else: ans = -1.0
        elif EQ(s.o1.y, v.y):
            if v.x < s.o1.x: ans = 1.0
            else: ans = -1.0
        else:
            ans = CROSS(s.o1, s.o2, v)
    else: 
        if EQ(s.o2.y, v.y):
            if v.x < s.o2.x: ans = 1.0
            else: ans = -1.0
        elif EQ(s.o1.y, v.y):
            if v.x < s.o1.x: ans = 1.0
            else: ans = -1.0
        else:
            ans = CROSS(s.o2, s.o1, v)

    return TRUE if ans > 0.0 else FALSE

def EXISTS(num, whichpt):
    if whichpt == FIRST:
        return seg[seg[num].prev].exists
    else:
        return seg[seg[num].next].exists

def FIND(v, vo, r):
    oo = qs[r]

    if oo.type == T_end:
        return oo.tid
    elif oo.type == T_Y:
        if GT(v, oo.val): 
            return FIND(v, vo, oo.r)
        elif ETO(v, oo.val): 
            if GT(vo, oo.val):
                return FIND(v, vo, oo.r)
            else:
                return FIND(v, vo, oo.l)
        else:
            return FIND(v, vo, oo.l)
    elif oo.type == T_X:
        if ETO(v, seg[oo.num].o1) or ETO(v, seg[oo.num].o2):
            if EQ(v.y, vo.y): 
                if vo.x < v.x: return FIND(v, vo, oo.l)
                else: return FIND(v, vo, oo.r)
            elif left(oo.num, vo):
                return FIND(v, vo, oo.l)
            else:
                return FIND(v, vo, oo.r)
        elif left(oo.num, v):
            return FIND(v, vo, oo.l)
        else:
            return FIND(v, vo, oo.r)
    return -1

def MERGE(num, st, lst, sde):
    ii = st
    while ii > 0 and GTE(tng[ii].mn, tng[lst].mn):
        if sde == l:
            k0 = tng[ii].d0
            k1 = tng[ii].d1
            chk = ((k0 > 0 and tng[k0].rr == num) or
                    (k1 > 0 and tng[k1].rr == num))
            kk = k0 if (k0 > 0 and tng[k0].rr == num) else k1
        else:
            k0 = tng[ii].d0
            k1 = tng[ii].d1
            chk = ((k0 > 0 and tng[k0].ll == num) or
                    (k1 > 0 and tng[k1].ll == num))
            kk = k0 if (k0 > 0 and tng[k0].ll == num) else k1

        if chk:
            if tng[ii].ll == tng[kk].ll and tng[ii].rr == tng[kk].rr: 
                pp = qs[tng[kk].end].fa

                if qs[pp].l == tng[kk].end: qs[pp].l = tng[ii].end
                else: qs[pp].r = tng[ii].end 
                
                tng[ii].d0 = tng[kk].d0
                if tng[ii].d0 > 0:
                    if tng[tng[ii].d0].r0 == kk: tng[tng[ii].d0].r0 = ii
                    elif tng[tng[ii].d0].r1 == kk: tng[tng[ii].d0].r1 = ii
                
                tng[ii].d1 = tng[kk].d1
                if tng[ii].d1 > 0:
                    if tng[tng[ii].d1].r0 == kk: tng[tng[ii].d1].r0 = ii
                    elif tng[tng[ii].d1].r1 == kk: tng[tng[ii].d1].r1 = ii
                
                tng[ii].mn.set_eq(tng[kk].mn)
                tng[kk].state = INVALID 
            else:
                ii = kk
        else:
            ii = kk
    return 0

def ADD(num):
    fr = lr = fl = ll = 0
    tpt = Point()
    tt = 0
    bb = 0
    ss = 0
    t2 = 0

    s = Seg()
    s.set_eq(seg[num])

    if GT(s.o2, s.o1): 
        tpt.set_eq(s.o1)
        s.o1.set_eq(s.o2)
        s.o2.set_eq(tpt)
        aa = s.x0; s.x0 = s.x1; s.x1 = aa
        ss = True

    chk0 = not EXISTS(num, SECOND) if ss else not EXISTS(num, FIRST)
    if chk0:
        tu = FIND(s.o1, s.o2, s.x0)
        tl = NNT() 
        tng[tl].state = VALID
        tng[tl].set_eq(tng[tu])
        
        tng[tu].mn.y = s.o1.y; tng[tl].mx.y = s.o1.y
        tng[tu].mn.x = s.o1.x; tng[tl].mx.x = s.o1.x
        
        tng[tu].d0 = tl; tng[tu].d1 = 0
        tng[tl].r0 = tu; tng[tl].r1 = 0

        dd = tng[tl].d0
        if dd > 0 and tng[dd].r0 == tu: tng[dd].r0 = tl
        if dd > 0 and tng[dd].r1 == tu: tng[dd].r1 = tl

        dd = tng[tl].d1
        if dd > 0 and tng[dd].r0 == tu: tng[dd].r0 = tl
        if dd > 0 and tng[dd].r1 == tu: tng[dd].r1 = tl

        n1 = NN(); n2 = NN() 
        sk = tng[tu].end
        
        qs[sk].type = T_Y
        qs[sk].val.set_eq(s.o1)
        qs[sk].num = num 
        qs[sk].l = n2
        qs[sk].r = n1

        qs[n1].type = T_end
        qs[n1].tid = tu; qs[n1].fa = sk

        qs[n2].type = T_end
        qs[n2].tid = tl; qs[n2].fa = sk

        tng[tu].end = n1; tng[tl].end = n2
        st = tl
    else:
        st = FIND(s.o1, s.o2, s.x0)
        tt = 1

    chk1 = not EXISTS(num, FIRST) if ss else not EXISTS(num, SECOND)
    if chk1:
        tu = FIND(s.o2, s.o1, s.x1)
        tl = NNT() 
        tng[tl].state = VALID
        tng[tl].set_eq(tng[tu])
        
        tng[tu].mn.y = s.o2.y; tng[tl].mx.y = s.o2.y
        tng[tu].mn.x = s.o2.x; tng[tl].mx.x = s.o2.x
        
        tng[tu].d0 = tl; tng[tu].d1 = 0
        tng[tl].r0 = tu; tng[tl].r1 = 0

        dd = tng[tl].d0
        if dd > 0 and tng[dd].r0 == tu: tng[dd].r0 = tl
        if dd > 0 and tng[dd].r1 == tu: tng[dd].r1 = tl

        dd = tng[tl].d1
        if dd > 0 and tng[dd].r0 == tu: tng[dd].r0 = tl
        if dd > 0 and tng[dd].r1 == tu: tng[dd].r1 = tl
        
        n1 = NN(); n2 = NN() 
        sk = tng[tu].end
        
        qs[sk].type = T_Y
        qs[sk].val.set_eq(s.o2)
        qs[sk].num = num 
        qs[sk].l = n2
        qs[sk].r = n1

        qs[n1].type = T_end
        qs[n1].tid = tu; qs[n1].fa = sk

        qs[n2].type = T_end
        qs[n2].tid = tl; qs[n2].fa = sk

        tng[tu].end = n1; tng[tl].end = n2
        lst = tu
    else:
        lst = FIND(s.o2, s.o1, s.x1)
        bb = 1

    ii = st
    
    while ii > 0 and GTE(tng[ii].mn, tng[lst].mn):
        sk = tng[ii].end
        n1 = NN(); n2 = NN() 
        
        qs[sk].type = T_X
        qs[sk].num = num
        qs[sk].l = n1; qs[sk].r = n2

        qs[n1].type = T_end 
        qs[n1].tid = ii
        qs[n1].fa = sk

        qs[n2].type = T_end 
        tn = NNT()
        qs[n2].tid = tn
        tng[tn].state = VALID
        qs[n2].fa = sk

        if ii == st: fr = tn
        if ETO(tng[ii].mn, tng[lst].mn): lr = tn

        tng[tn].set_eq(tng[ii])
        tng[ii].end = n1; tng[tn].end = n2
        t_sav = ii; tn_sav = tn

        if tng[ii].d0 <= 0 and tng[ii].d1 <= 0: break
        elif tng[ii].d0 > 0 and tng[ii].d1 <= 0:
            if tng[ii].r0 > 0 and tng[ii].r1 > 0:
                if tng[ii].sve > 0:
                    if tng[ii].sde == l:
                        tng[tn].r0 = tng[ii].r1; tng[ii].r1 = -1; tng[tn].r1 = tng[ii].sve
                        tng[tng[ii].r0].d0 = ii; tng[tng[tn].r0].d0 = tn; tng[tng[tn].r1].d0 = tn
                    else:
                        tng[tn].r1 = -1; tng[tn].r0 = tng[ii].r1; tng[ii].r1 = tng[ii].r0; tng[ii].r0 = tng[ii].sve
                        tng[tng[ii].r0].d0 = ii; tng[tng[ii].r1].d0 = ii; tng[tng[tn].r0].d0 = tn
                    tng[ii].sve = tng[tn].sve = 0
                else:
                    tng[tn].r0 = tng[ii].r1; tng[ii].r1 = tng[tn].r1 = -1; tng[tng[tn].r0].d0 = tn
            else:
                tpp = tng[ii].r0; k0 = tng[tpp].d0; k1 = tng[tpp].d1
                if k0 > 0 and k1 > 0:
                    if tng[k0].rr > 0 and not left(tng[k0].rr, s.o2):
                        tng[ii].r0 = tng[ii].r1 = tng[tn].r1 = -1; tng[tng[tn].r0].d1 = tn
                    else:
                        tng[tn].r0 = tng[tn].r1 = tng[ii].r1 = -1; tng[tng[ii].r0].d0 = ii
                else:
                    tng[tng[ii].r0].d0 = ii; tng[tng[ii].r0].d1 = tn
            
            if EQ(tng[ii].mn.y, tng[lst].mn.y) and EQ(tng[ii].mn.x, tng[lst].mn.x) and bb:
                t2 = seg[num].prev if ss else seg[num].next
                if t2 > 0 and left(t2, s.o1):
                    tng[tng[ii].d0].r0 = ii; tng[tn].d0 = tng[tn].d1 = -1
                else:
                    tng[tng[tn].d0].r1 = tn; tng[ii].d0 = tng[ii].d1 = -1
            else:
                if tng[tng[ii].d0].r0 > 0 and tng[tng[ii].d0].r1 > 0:
                    if tng[tng[ii].d0].r0 == ii:
                        tng[tng[ii].d0].sve = tng[tng[ii].d0].r1; tng[tng[ii].d0].sde = l
                    else:
                        tng[tng[ii].d0].sve = tng[tng[ii].d0].r0; tng[tng[ii].d0].sde = r
                tng[tng[ii].d0].r0 = ii; tng[tng[ii].d0].r1 = tn
            ii = tng[ii].d0

        elif tng[ii].d0 <= 0 and tng[ii].d1 > 0:
            if tng[ii].r0 > 0 and tng[ii].r1 > 0:
                if tng[ii].sve > 0:
                    if tng[ii].sde == l:
                        tng[tn].r0 = tng[ii].r1; tng[ii].r1 = -1; tng[tn].r1 = tng[ii].sve
                        tng[tng[ii].r0].d0 = ii; tng[tng[tn].r0].d0 = tn; tng[tng[tn].r1].d0 = tn
                    else:
                        tng[tn].r1 = -1; tng[tn].r0 = tng[ii].r1; tng[ii].r1 = tng[ii].r0; tng[ii].r0 = tng[ii].sve
                        tng[tng[ii].r0].d0 = ii; tng[tng[ii].r1].d0 = ii; tng[tng[tn].r0].d0 = tn
                    tng[ii].sve = tng[tn].sve = 0
                else:
                    tng[tn].r0 = tng[ii].r1; tng[ii].r1 = tng[tn].r1 = -1; tng[tng[tn].r0].d0 = tn
            else:
                tpp = tng[ii].r0; k0 = tng[tpp].d0; k1 = tng[tpp].d1
                if k0 > 0 and k1 > 0:
                    if tng[k0].rr > 0 and not left(tng[k0].rr, s.o2):
                        tng[ii].r0 = tng[ii].r1 = tng[tn].r1 = -1; tng[tng[tn].r0].d1 = tn
                    else:
                        tng[tn].r0 = tng[tn].r1 = tng[ii].r1 = -1; tng[tng[ii].r0].d0 = ii
                else:
                    tng[tng[ii].r0].d0 = ii; tng[tng[ii].r0].d1 = tn
            
            if EQ(tng[ii].mn.y, tng[lst].mn.y) and EQ(tng[ii].mn.x, tng[lst].mn.x) and bb:
                t2 = seg[num].prev if ss else seg[num].next
                if t2 > 0 and left(t2, s.o1):
                    tng[tng[ii].d1].r0 = ii; tng[tn].d0 = tng[tn].d1 = -1
                else:
                    tng[tng[tn].d1].r1 = tn; tng[ii].d0 = tng[ii].d1 = -1
            else:
                if tng[tng[ii].d1].r0 > 0 and tng[tng[ii].d1].r1 > 0:
                    if tng[tng[ii].d1].r0 == ii:
                        tng[tng[ii].d1].sve = tng[tng[ii].d1].r1; tng[tng[ii].d1].sde = l
                    else:
                        tng[tng[ii].d1].sve = tng[tng[ii].d1].r0; tng[tng[ii].d1].sde = r
                tng[tng[ii].d1].r0 = ii; tng[tng[ii].d1].r1 = tn
            ii = tng[ii].d1
        else:
            tmpseg = tng[tng[ii].d0].rr
            pp = Point()
            id1 = False; id2 = False
            
            if EQ(tng[ii].mn.y, s.o1.y):
                if tng[ii].mn.x > s.o1.x: id1 = True
                else: id2 = True
            else:
                y0 = tng[ii].mn.y; pp.y = y0
                yt = (y0 - s.o1.y) / (s.o2.y - s.o1.y)
                pp.x = s.o1.x + yt * (s.o2.x - s.o1.x)
                if LT(pp, tng[ii].mn): id1 = True
                else: id2 = True

            if tng[ii].r0 > 0 and tng[ii].r1 > 0:
                if tng[ii].sve > 0:
                    if tng[ii].sde == l:
                        tng[tn].r0 = tng[ii].r1; tng[ii].r1 = -1; tng[tn].r1 = tng[ii].sve
                        tng[tng[ii].r0].d0 = ii; tng[tng[tn].r0].d0 = tn; tng[tng[tn].r1].d0 = tn
                    else:
                        tng[tn].r1 = -1; tng[tn].r0 = tng[ii].r1; tng[ii].r1 = tng[ii].r0; tng[ii].r0 = tng[ii].sve
                        tng[tng[ii].r0].d0 = ii; tng[tng[ii].r1].d0 = ii; tng[tng[tn].r0].d0 = tn
                    tng[ii].sve = tng[tn].sve = 0
                else:
                    tng[tn].r0 = tng[ii].r1; tng[tn].r1 = -1; tng[ii].r1 = -1; tng[tng[tn].r0].d0 = tn
            else:
                tpp = tng[ii].r0; k0 = tng[tpp].d0; k1 = tng[tpp].d1
                if k0 > 0 and k1 > 0:
                    if tng[k0].rr > 0 and not left(tng[k0].rr, s.o2):
                        tng[ii].r0 = tng[ii].r1 = tng[tn].r1 = -1; tng[tng[tn].r0].d1 = tn
                    else:
                        tng[tn].r0 = tng[tn].r1 = tng[ii].r1 = -1; tng[tng[ii].r0].d0 = ii
                else:
                    tng[tng[ii].r0].d0 = ii; tng[tng[ii].r0].d1 = tn
            
            if EQ(tng[ii].mn.y, tng[lst].mn.y) and EQ(tng[ii].mn.x, tng[lst].mn.x) and bb:
                tng[tng[ii].d0].r0 = ii; tng[tng[ii].d0].r1 = -1
                tng[tng[ii].d1].r0 = tn; tng[tng[ii].d1].r1 = -1
                tng[tn].d0 = tng[ii].d1; tng[ii].d1 = tng[tn].d1 = -1
                kk = tng[ii].d1
            elif id1:
                tng[tng[ii].d0].r0 = ii; tng[tng[ii].d0].r1 = tn
                tng[tng[ii].d1].r0 = tn; tng[tng[ii].d1].r1 = -1
                tng[ii].d1 = -1; kk = tng[ii].d0
            else:
                tng[tng[ii].d0].r0 = ii; tng[tng[ii].d0].r1 = -1
                tng[tng[ii].d1].r0 = ii; tng[tng[ii].d1].r1 = tn
                tng[tn].d0 = tng[ii].d1; tng[tn].d1 = -1; kk = tng[ii].d1
            ii = kk
      
        tng[t_sav].rr = num
        tng[tn_sav].ll = num

    MERGE(num, st, lst, l)
    MERGE(num, fr, lr, r)

    seg[num].exists = True
    return 0

def FIND_NEXT(num):
    s = seg[num]
    if s.exists: return 0
    s.x0 = FIND(s.o1, s.o2, s.x0)
    s.x0 = tng[s.x0].end
    s.x1 = FIND(s.o2, s.o1, s.x1)
    s.x1 = tng[s.x1].end  
    return 0

def CREATE(nseg):
    root = INIT(SELECT())
    for i in range(1, nseg + 1):
        seg[i].x0 = root
        seg[i].x1 = root
  
    for h in range(1, LGG(nseg) + 1):
        for i in range(LLV(nseg, h - 1) + 1, LLV(nseg, h) + 1):
            ADD(SELECT())
        for i in range(1, nseg + 1):
            FIND_NEXT(i)
  
    for i in range(LLV(nseg, LGG(nseg)) + 1, nseg + 1):
        ADD(SELECT())

    return 0

def IN(ii):
    rr = ii.rr
    if ii.state == INVALID: return 0
    if ii.ll <= 0 or ii.rr <= 0: return 0
    if (ii.r0 <= 0 and ii.r1 <= 0) or (ii.d0 <= 0 and ii.d1 <= 0):
        return GT(seg[rr].o2, seg[rr].o1)
    return 0

def NMN():
    global mid
    mid += 1
    return mid

def NCE():
    global chid
    chid += 1
    if chain[chid] is None:
        chain[chid] = MMC()
    chain[chid].ma = False
    return chid

def ANGLE(v1, vpnext, v2):
    o1 = Point(); o2 = Point()
    o1.x = vpnext.x - v1.x; o1.y = vpnext.y - v1.y
    o2.x = v2.x - v1.x; o2.y = v2.y - v1.y

    if DET(o1, o2) >= 0:
        return DOT(o1, o2) / LEN(o1) / LEN(o2)
    else:
        return (-1.0 * DOT(o1, o2) / LEN(o1) / LEN(o2) - 2)

def POS(o1, o2):
    v1 = vertices[o1]; v2 = vertices[o2]
    
    theta = -4.0; tp = 0
    for i in range(4):
        if v1.nxt[i] <= 0: continue
        ff = ANGLE(v1.pt, vertices[v1.nxt[i]].pt, v2.pt)
        if ff > theta:
            theta = ff; tp = i

    theta = -4.0; tq = 0
    for i in range(4):
        if v2.nxt[i] <= 0: continue      
        ff = ANGLE(v2.pt, vertices[v2.nxt[i]].pt, v1.pt)
        if ff > theta:
            theta = ff; tq = i

    return tp, tq

def NEW_POLY(lst, o1, o2):
    v1 = vertices[o1]; v2 = vertices[o2]

    pp, qq = POS(o1, o2)
    p = v1.pos[pp]; q = v2.pos[qq]

    mm = NMN()
    i = NCE()
    j = NCE()

    chain[i].num = o1; chain[j].num = o2
    chain[i].next = chain[p].next
    chain[chain[p].next].prev = i
    chain[i].prev = j
    chain[j].next = i
    chain[j].prev = chain[q].prev
    chain[chain[q].prev].next = j

    chain[p].next = q; chain[q].prev = p

    f1 = v1.nnf; f2 = v2.nnf
    v1.nxt[pp] = o2
    v1.pos[f1] = i; v1.nxt[f1] = chain[chain[i].next].num
    v2.pos[f2] = j; v2.nxt[f2] = o1

    v1.nnf += 1; v2.nnf += 1
    poly[lst] = p; poly[mm] = i
    return mm

def MONO(n):
    global vertices, vis, chain, poly, chid, mid
    
    for i in range(1, trid): 
        vis[i] = False
        
    for i in range(1, n + 1):
        if chain[i] is None: chain[i] = MMC()
        if vertices[i] is None: vertices[i] = VCH()
        
        chain[i].prev = seg[i].prev
        chain[i].next = seg[i].next
        chain[i].num = i
        chain[i].ma = False
        
        vertices[i].pt.set_eq(seg[i].o1)
        vertices[i].nxt[0] = seg[i].next
        vertices[i].nxt[1] = 0; vertices[i].nxt[2] = 0; vertices[i].nxt[3] = 0
        vertices[i].pos[0] = i
        vertices[i].nnf = 1

    chid = n; mid = 0; poly[0] = 1
    
    st = 0
    for i in range(1, trid):
        if IN(tng[i]):
            st = i
            break

    if st > 0:
        if tng[st].r0 > 0:
            go(0, st, tng[st].r0, TU)
        elif tng[st].d0 > 0:
            go(0, st, tng[st].d0, TD)
  
    return NMN()

def go(lst, tid, st, dir):
    ii = tng[tid]
    ans = 0

    if tid <= 0 or vis[tid]: return 0
    vis[tid] = True

    if ii.r0 <= 0 and ii.r1 <= 0:
        if ii.d0 > 0 and ii.d1 > 0: 
            o1 = tng[ii.d1].ll
            o2 = ii.ll
            if st == ii.d1:
                curr = NEW_POLY(lst, o2, o1)
                go(lst, ii.d1, tid, TU)
                go(curr, ii.d0, tid, TU)
            else:
                curr = NEW_POLY(lst, o1, o2)
                go(lst, ii.d0, tid, TU)
                go(curr, ii.d1, tid, TU)
        else:
            ans = NOSP
            go(lst, ii.r0, tid, TD)
            go(lst, ii.r1, tid, TD)
            go(lst, ii.d0, tid, TU)
            go(lst, ii.d1, tid, TU)
  
    elif ii.d0 <= 0 and ii.d1 <= 0:
        if ii.r0 > 0 and ii.r1 > 0: 
            o1 = ii.rr
            o2 = tng[ii.r0].rr
            if st == ii.r1:
                curr = NEW_POLY(lst, o2, o1)
                go(lst, ii.r1, tid, TD)
                go(curr, ii.r0, tid, TD)	    
            else:
                curr = NEW_POLY(lst, o1, o2)
                go(lst, ii.r0, tid, TD)
                go(curr, ii.r1, tid, TD)
        else:
            ans = NOSP
            go(lst, ii.r0, tid, TD)
            go(lst, ii.r1, tid, TD)
            go(lst, ii.d0, tid, TU)
            go(lst, ii.d1, tid, TU)
            
    elif ii.r0 > 0 and ii.r1 > 0: 
        if ii.d0 > 0 and ii.d1 > 0: 
            o1 = tng[ii.d1].ll
            o2 = tng[ii.r0].rr
            ans = UP_DOWN
            if (dir == TD and ii.d1 == st) or (dir == TU and ii.r1 == st):
                curr = NEW_POLY(lst, o2, o1)
                go(lst, ii.r1, tid, TD)
                go(lst, ii.d1, tid, TU)
                go(curr, ii.r0, tid, TD)
                go(curr, ii.d0, tid, TU)
            else:
                curr = NEW_POLY(lst, o1, o2)
                go(lst, ii.r0, tid, TD)
                go(lst, ii.d0, tid, TU)
                go(curr, ii.r1, tid, TD)
                go(curr, ii.d1, tid, TU)	      
        else: 
            if ETO(ii.mn, seg[ii.ll].o2):
                o1 = tng[ii.r0].rr
                o2 = seg[ii.ll].next
                ans = UP_LEFT
                if dir == TU and ii.r0 == st:
                    curr = NEW_POLY(lst, o2, o1)
                    go(lst, ii.r0, tid, TD)
                    go(curr, ii.d0, tid, TU)
                    go(curr, ii.r1, tid, TD)
                    go(curr, ii.d1, tid, TU)
                else:
                    curr = NEW_POLY(lst, o1, o2)
                    go(lst, ii.r1, tid, TD)
                    go(lst, ii.d0, tid, TU)
                    go(lst, ii.d1, tid, TU)
                    go(curr, ii.r0, tid, TD)
            else:
                o1 = ii.rr
                o2 = tng[ii.r0].rr	
                ans = UP_RIGHT
                if dir == TU and ii.r1 == st:
                    curr = NEW_POLY(lst, o2, o1)
                    go(lst, ii.r1, tid, TD)
                    go(curr, ii.d1, tid, TU)
                    go(curr, ii.d0, tid, TU)
                    go(curr, ii.r0, tid, TD)
                else:
                    curr = NEW_POLY(lst, o1, o2)
                    go(lst, ii.r0, tid, TD)
                    go(lst, ii.d0, tid, TU)
                    go(lst, ii.d1, tid, TU)
                    go(curr, ii.r1, tid, TD)

    elif ii.r0 > 0 or ii.r1 > 0: 
        if ii.d0 > 0 and ii.d1 > 0: 
            if ETO(ii.mx, seg[ii.ll].o1):
                o1 = tng[ii.d1].ll
                o2 = ii.ll
                ans = DOWN_LEFT
                if not (dir == TD and ii.d0 == st):
                    curr = NEW_POLY(lst, o2, o1)
                    go(lst, ii.r1, tid, TD)
                    go(lst, ii.d1, tid, TU)
                    go(lst, ii.r0, tid, TD)
                    go(curr, ii.d0, tid, TU)
                else:
                    curr = NEW_POLY(lst, o1, o2)
                    go(lst, ii.d0, tid, TU)
                    go(curr, ii.r0, tid, TD)
                    go(curr, ii.r1, tid, TD)
                    go(curr, ii.d1, tid, TU)	      
            else:
                o1 = tng[ii.d1].ll
                o2 = seg[ii.rr].next
                ans = DOWN_RIGHT	    
                if dir == TD and ii.d1 == st:
                    curr = NEW_POLY(lst, o2, o1)
                    go(lst, ii.d1, tid, TU)
                    go(curr, ii.r1, tid, TD)
                    go(curr, ii.r0, tid, TD)
                    go(curr, ii.d0, tid, TU)
                else:
                    curr = NEW_POLY(lst, o1, o2)
                    go(lst, ii.r0, tid, TD)
                    go(lst, ii.d0, tid, TU)
                    go(lst, ii.r1, tid, TD)
                    go(curr, ii.d1, tid, TU)
        else: 
            if ETO(ii.mx, seg[ii.ll].o1) and ETO(ii.mn, seg[ii.rr].o1):
                o1 = ii.rr
                o2 = ii.ll
                ans = LLDOWN
                if dir == TU:
                    curr = NEW_POLY(lst, o2, o1)
                    go(lst, ii.r0, tid, TD)
                    go(lst, ii.r1, tid, TD)
                    go(curr, ii.d1, tid, TU)
                    go(curr, ii.d0, tid, TU)
                else:
                    curr = NEW_POLY(lst, o1, o2)
                    go(lst, ii.d1, tid, TU)
                    go(lst, ii.d0, tid, TU)
                    go(curr, ii.r0, tid, TD)
                    go(curr, ii.r1, tid, TD)
            elif ETO(ii.mx, seg[ii.rr].o2) and ETO(ii.mn, seg[ii.ll].o2):
                o1 = seg[ii.rr].next
                o2 = seg[ii.ll].next
                ans = LLUP
                if dir == TU:
                    curr = NEW_POLY(lst, o2, o1)
                    go(lst, ii.r0, tid, TD)
                    go(lst, ii.r1, tid, TD)
                    go(curr, ii.d1, tid, TU)
                    go(curr, ii.d0, tid, TU)
                else:
                    curr = NEW_POLY(lst, o1, o2)
                    go(lst, ii.d1, tid, TU)
                    go(lst, ii.d0, tid, TU)
                    go(curr, ii.r0, tid, TD)
                    go(curr, ii.r1, tid, TD)
            else:
                ans = NOSP
                go(lst, ii.r0, tid, TD)
                go(lst, ii.d0, tid, TU)
                go(lst, ii.r1, tid, TD)
                go(lst, ii.d1, tid, TU)	      	      

    return ans

def triangulate(chk, mx, sde, op):
    global oid
    rc = [0] * SEGS
    ri = 0
    
    if sde == TRR:
        rc[0] = chain[mx].num
        aa = chain[mx].next
        rc[1] = chain[aa].num
        ri = 1
        pos = chain[aa].next
        v = chain[pos].num
        endv = chain[chain[mx].prev].num
        if endv == 0: endv = chk
    else:
        aa = chain[mx].next
        rc[0] = chain[aa].num
        aa = chain[aa].next
        rc[1] = chain[aa].num
        ri = 1
        pos = chain[aa].next
        v = chain[pos].num
        endv = chain[mx].num
  
    while v != endv or ri > 1:
        if ri > 0:
            if CROSS(vertices[v].pt, vertices[rc[ri - 1]].pt, vertices[rc[ri]].pt) > 0:
                op[oid][0] = rc[ri - 1]
                op[oid][1] = rc[ri]
                op[oid][2] = v
                oid += 1
                ri -= 1
            else:
                ri += 1
                rc[ri] = v
                pos = chain[pos].next
                v = chain[pos].num
        else:
            ri += 1
            rc[ri] = v
            pos = chain[pos].next
            v = chain[pos].num
            
    op[oid][0] = rc[ri - 1]
    op[oid][1] = rc[ri]
    op[oid][2] = v
    oid += 1
    ri -= 1
    return 0

def MONO_T(chk, nxt, op):
    global oid
    oid = 0
    for i in range(nxt):
        cnt = 1
        done = False
        st = chain[poly[i]].num
        
        top = Point()
        bot = Point()
        top.set_eq(vertices[st].pt)
        bot.set_eq(vertices[st].pt)
        
        mx = mn = poly[i]
        chain[poly[i]].ma = True
        p = chain[poly[i]].next
        
        while True:
            v = chain[p].num
            if v == st: break
            
            if chain[p].ma:
                done = True
                break
            else:
                chain[p].ma = True

            if GT(vertices[v].pt, top):
                top.set_eq(vertices[v].pt)
                mx = p
            if LT(vertices[v].pt, bot):
                bot.set_eq(vertices[v].pt)
                mn = p
                
            p = chain[p].next
            cnt += 1

        if done: continue
      
        if cnt == 3:
            op[oid][0] = chain[p].num
            op[oid][1] = chain[chain[p].next].num
            op[oid][2] = chain[chain[p].prev].num
            oid += 1
        else:
            v = chain[chain[mx].next].num
            if ETO(vertices[v].pt, bot):
                triangulate(chk, mx, TRL, op)
            else:
                triangulate(chk, mx, TRR, op)
  
    return oid


def INIT_2(n):
    for i in range(1, n + 1):
        seg[i].exists = False
    GEN(n)
    return 0

def TRI(nn, count, vertices, triangles):
    global seg
    cc = 0; i = 1
  
    while cc < nn:
        pp = count[cc]
        st = i
        en = st + pp - 1
        for j in range(pp):
            if seg[i] is None: seg[i] = Seg()
            seg[i].o1.x = vertices[i][0]
            seg[i].o1.y = vertices[i][1]

            if i == en:
                seg[i].next = st
                seg[i].prev = i - 1
                seg[i-1].o2.set_eq(seg[i].o1)
            elif i == st:
                seg[i].next = i + 1
                seg[i].prev = en
                if seg[en] is None: seg[en] = Seg()
                seg[en].o2.set_eq(seg[i].o1)
            else:
                seg[i].prev = i - 1
                seg[i].next = i + 1
                seg[i-1].o2.set_eq(seg[i].o1)
            seg[i].exists = False
            i += 1
        cc += 1
  
    n = i - 1
    INIT_2(n)
    CREATE(n)
    curr = MONO(n)
    MONO_T(n, curr, triangles)
    return 0

def INSIDE(vertex):
    v = Point()
    v.x = vertex[0]; v.y = vertex[1]
    
    tid = FIND(v, v, 1)
    ii = tng[tid]
    
    if ii.state == INVALID: return False
    if ii.ll <= 0 or ii.rr <= 0: return False
    rr = ii.rr
    return GTE(seg[rr].o2, seg[rr].o1)



def AREA(v, n):
    ans = 0.0
    for i in range(n):
        ans += v[i][0] * v[(i + 1) % n][1] - v[(i + 1) % n][0] * v[i][1]
    return ans / 2.0

def REV(v, n):
    for i in range(n // 2):
        px, py = v[i][0], v[i][1]
        v[i][0], v[i][1] = v[n - 1 - i][0], v[n - 1 - i][1]
        v[n - 1 - i][0], v[n - 1 - i][1] = px, py



def PLOT(filename="output.txt"):
    try:
        with open(filename, 'r') as f:
            lines = f.read().splitlines()
    except FileNotFoundError:
        return
        
    triangles = []
    guards = []
    test_case = 1
    mode = None
    
    for ll in lines:
        ll = ll.strip()
        if not ll: continue
            
        if ll == "TRIANGLES":
            mode = "triangles"
            triangles = []
            continue
        elif ll.startswith("GUARDS"):
            mode = "guards"
            guards = []
            continue
        elif ll == "END":
            fig, ax = plt.subplots(figsize=(10, 10))
            for tt in triangles:
                x = [tt[0], tt[2], tt[4], tt[0]]
                y = [tt[1], tt[3], tt[5], tt[1]]
                ax.plot(x, y, 'b-', linewidth=0.5, alpha=0.6)
                ax.fill(x, y, 'skyblue', alpha=0.3)
                
            if guards:
                gx, gy = zip(*guards)
                ax.scatter(gx, gy, color='green', s=70, zorder=5, label=f'Guards (k={len(guards)})')
                
            ax.set_aspect('equal')
            ax.set_title(f"Test Case {test_case}: Art Gallery Guard Placement")
            plt.tight_layout()
            plt.savefig(f"fig_{test_case}.png")
            plt.close() 
            
            test_case += 1
            mode = None
            continue
        
        if mode == "triangles":
            parts = list(map(float, ll.split()))
            if len(parts) == 6: triangles.append(parts)
        elif mode == "guards":
            parts = list(map(float, ll.split()))
            if len(parts) == 2: guards.append(parts)

def main():
    input = sys.stdin.read().split()
    if not input:
        return
    
    tests = iter(input)
    try:
        T_str = next(tests)
        T = int(T_str)
    except StopIteration:
        return

    N = T
    output = []

    while T > 0:
        T -= 1
        o1 = int(next(tests))
        outer = []
        for _ in range(o1):
            outer.append([float(next(tests)), float(next(tests))])
            
        if AREA(outer, o1) < 0:
            REV(outer, o1)

        h = int(next(tests))
        hh = [0] * h
        holes = []
        
        for i in range(h):
            hh[i] = int(next(tests))
            ff = []
            for _ in range(hh[i]):
                ff.append([float(next(tests)), float(next(tests))])
            
            if AREA(ff, hh[i]) > 0:
                REV(ff, hh[i])
            holes.append(ff)

        nn = o1
        for cnt in hh:
            nn += cnt

        fr = [0] * (h + 1)
        vertices = [[0.0, 0.0] for _ in range(nn + 1)]
        
        mxt = 3 * nn + 10
        triangles = [[0, 0, 0] for _ in range(mxt)]

        id = 1
        fr[0] = o1
        for i in range(o1):
            vertices[id][0] = outer[i][0]
            vertices[id][1] = outer[i][1]
            id += 1
            
        for i in range(h):
            fr[i + 1] = hh[i]
            for j in range(hh[i]):
                vertices[id][0] = holes[i][j][0]
                vertices[id][1] = holes[i][j][1]
                id += 1

        TRI(h + 1, fr, vertices, triangles)
        
        cnt_tri = 0
        while cnt_tri < mxt and triangles[cnt_tri][0] > 0:
            cnt_tri += 1

        
        bound = (nn + 2*h) // 3

        deg = [0] * (nn + 1)
        act = [0] * (nn + 1)
        adj = [[] for _ in range(nn + 1)]
        cov = [0] * cnt_tri

        for ii in range(cnt_tri):
            for k in range(3):
                deg[triangles[ii][k]] += 1

        for v in range(1, nn + 1):
            act[v] = deg[v]

        for ii in range(cnt_tri):
            for k in range(3):
                v = triangles[ii][k]
                adj[v].append(ii)

        pq = []
        for v in range(1, nn + 1):
            if act[v] > 0:
                pq.append((-act[v], v))
        heapq.heapify(pq)

        uc = cnt_tri
        gid = [0] * nn
        gcnt = 0

        while uc > 0 and gcnt < bound and pq:
            dd, best = heapq.heappop(pq)
            mx = -dd

            if mx != act[best]:
                continue
                
            if mx == 0:
                break

            gid[gcnt] = best
            gcnt += 1
            act[best] = 0

            for ii in adj[best]:
                if not cov[ii]:
                    cov[ii] = 1
                    uc -= 1
                    
                    for k in range(3):
                        u = triangles[ii][k]
                        if act[u] > 0:
                            act[u] -= 1
                            heapq.heappush(pq, (-act[u], u))

        
        output.append(f"TEST-CASE {N - T}")
        output.append("TRIANGLES")
        for i in range(cnt_tri):
            o2, v2, v3 = triangles[i][0], triangles[i][1], triangles[i][2]
            line = f"{vertices[o2][0]:f} {vertices[o2][1]:f} {vertices[v2][0]:f} {vertices[v2][1]:f} {vertices[v3][0]:f} {vertices[v3][1]:f}"
            output.append(line)
        
        output.append(f"GUARDS {bound}")
        for i in range(bound):
            id = gid[i] if i < gcnt else (gid[0] if gcnt > 0 else 1)
            output.append(f"{vertices[id][0]:f} {vertices[id][1]:f}")
            
        output.append("END")

    txt = "\n".join(output) + "\n"
    sys.stdout.write(txt)
    
    with open("output.txt", "w") as f:
        f.write(txt)

    PLOT("output.txt")

if __name__ == "__main__":
    main()