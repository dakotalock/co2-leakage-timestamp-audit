from fractions import Fraction as Q
from itertools import product
from random import Random
from unittest import TestCase
from clock_audit import area,audit


def independent_area(t,u,k):
    """Split all cone branches at all sample centers and line intersections."""
    out=Q(0)
    for a,b in zip(t,t[1:]):
        if a==b:
            continue
        lines=[(y+abs(a-x)*k,k if x<=a else -k) for x,y in zip(t,u)]
        xs={Q(0),b-a}
        for j,(y,p) in enumerate(lines):
            for v,q in lines[j+1:]:
                if p!=q and 0<(v-y)/(p-q)<b-a:
                    xs.add((v-y)/(p-q))
        val=lambda x:min(y+p*x for y,p in lines)
        seq=sorted(xs)
        out+=sum((r-l)*(val(l)+val(r))/2 for l,r in zip(seq,seq[1:]))
    return out


class TestClock(TestCase):
    def test_decision_flip(self):
        x=audit([0,1,3,7,12],["1/10"]*5,1,1)
        self.assertEqual(x["timestamp"]["mass"],Q(76,5))
        self.assertEqual(x["gap_relaxation"]["mass"],Q(96,5))
        self.assertTrue(any(abs(v-u)>1 for u,v in zip([0,1,3,7,12],x["gap_relaxation"]["times"])))

    def test_mixed_precision(self):
        a=audit([0,8,14,18,24],["1/8","1/8","9/8","9/8","1/8"],"12/25",1)
        self.assertEqual(a["timestamp"]["mass"],Q(18851,600))
        self.assertEqual(a["gap_relaxation"]["mass"],Q(755,24))

    def test_vertex_inside_timestamp_box(self):
        a=audit([0,8,14,18,24],["1/8","1/8","9/8","9/8","1/8"],"12/25",3)
        self.assertEqual(a["timestamp"]["times"],(0,Q(107,12),11,21,24))
        self.assertEqual(a["timestamp"]["mass"],Q(4517,120))

    def test_zero_slope_and_no_jitter(self):
        self.assertEqual(audit([0,3,8],[2,1,3],0,3)["timestamp"]["mass"],8)
        self.assertEqual(audit([0,3,8],[2,1,3],1,0)["timestamp"]["mass"],
                         independent_area(list(map(Q,[0,3,8])),[2,1,3],Q(1)))

    def test_exact_corners_dominate_dense_grid(self):
        rng=Random(81)
        for _ in range(24):
            t=[0,*sorted(rng.sample(range(1,7),2)),7]
            u=[Q(rng.randrange(5),2) for _ in t]
            prev=Q(0)
            for d in (0,1,2):
                sol=audit(t,u,1,d)
                best=sol["timestamp"]
                self.assertTrue(prev<=best["mass"]<=sol["gap_relaxation"]["mass"])
                prev=best["mass"]
                for label in ("timestamp","gap_relaxation"):
                    w=sol[label]
                    self.assertEqual(independent_area(w["times"],u,Q(1)),w["mass"])
                for i,j in product(range(-4*d,4*d+1),repeat=2):
                    a,b=Q(t[1])+Q(i,4),Q(t[2])+Q(j,4)
                    if 0<=a<=b<=7:
                        self.assertLessEqual(area([Q(0),a,b,Q(7)],u,Q(1)),prev)

    def test_invalid(self):
        with self.assertRaises(ValueError):
            audit([0,2,1,4],[0]*4,1,1)
