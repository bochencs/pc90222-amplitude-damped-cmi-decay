#!/usr/bin/env python3
"""Offline arithmetic certificates for PC-90222, Python 3 + sympy.

Run without arguments for the stand-alone proof calculations. --lean ALSO
checks the companion ordered-field theorems under a local Lean 4.35.0
installation and a prebuilt Mathlib. This never runs lake or fetches packages.
"""
from fractions import Fraction as Q
from itertools import product
from math import comb
from collections import Counter
import os
from pathlib import Path
import subprocess
import sys
import sympy as s

if not __debug__:
    raise SystemExit("Run without -O, the exact tests use assertions.")
g, x = s.symbols('g x')
cap = Q(3, 5)
R = 1 + g/3
L = 1 + 3*g/10
G = 1-(1-g)**2
A, B = 1+g**2, R**2*(1-g)*(1-g/3)
E, F = 1+G**2, (1-G)*(1-G/3)
w, u = 1+g+x, 1+3*g/2+x
step = g**2/100

def zero(p):
    assert s.cancel(p) == 0, p

def both(a, b, c, f):
    return (3*b*f+a*f+b*c)/5

def check_twirl():
    # X/Z label bits, qubit 1 in bits 0/1 and qubit 2 in bits 2/3.
    # These signs kill every off-diagonal term under left Pauli symmetry.
    def chi(i, j):
        return (-1)**sum(((i >> t) & 1)*((j >> (t ^ 1)) & 1) for t in range(4))
    for i, j in product(range(16), repeat=2):
        assert sum(chi(i,k)*chi(j,k) for k in range(16)) == 16*(i == j)
    # Squared absolute entries of Pauli transfer matrices on the circle.
    def matrix(t, r):
        return [[1,0,0,0], [0,r**2*(1-t),0,0], [0,0,r**2*(1-t),0],
                [t**2,0,0,r**2*(1-t)**2]]
    for t,r,a,b in [(g,R,A,B), (G,1,E,F), (g,1,A,(1-g)*(1-g/3))]:
        for v,q,c,f in [(g,R,A,B), (G,1,E,F), (g,1,A,(1-g)*(1-g/3))]:
            m, n = matrix(t,r), matrix(v,q)
            for mask, ans0, ans1 in [(0,1,0),(1,a,b/5),(2,c,f/5),(3,a*c,both(a,b,c,f))]:
                totals = [0,0]
                for i,j in product(range(4), repeat=2):
                    if (i and not mask & 1) or (j and not mask & 2):
                        continue
                    for k,l in product(range(4), repeat=2):
                        totals[int(bool(k or l))] += m[i][k]*n[j][l]
                zero(totals[0]-ans0)
                zero(totals[1]-15*ans1)
    # Weighted outcome sum is diagonal in I,Z. With no damping and
    # uniform weights this also tests the pre-noised idle output formula.
    for t in (s.Integer(0),g):
        nu = [(1+t)/2,(1-t)/2]
        rows = [[nu[i],(-1)**i*(1-t)/2] for i in range(2)]
        for j,k in product(range(2),repeat=2):
            zero(sum(rows[i][j]*rows[i][k]/nu[i] for i in range(2)) -
                 (0 if j!=k else (1-t)/(1+t) if j else 1))
    print("Pauli sign orthogonality, 36 transfer cases and weighted readout passed")

def reduce_interval(p, k, reverse, answer):
    # Certify p >= answer*g^k. At each negative leading coefficient,
    # save the discarded nonnegative term and check the identity too.
    y=s.Symbol("y")
    q=s.Poly(s.cancel(p/g**k).subs(g, s.Rational(3,5)-y if reverse else y),y,domain=s.QQ)
    co=[Q(int(a.p), int(a.q)) for a in q.all_coeffs()[::-1]]
    rest=0
    for i in range(len(co)-1,0,-1):
        if co[i] < 0:
            co[i-1] += co[i]*cap
            rest += (-co[i])*(s.Rational(3,5)-y)*y**(i-1)
        else:
            rest += co[i]*y**i
    assert co[0] == Q(answer) > 0
    zero(q.as_expr()-rest-s.Rational(co[0].numerator, co[0].denominator))

def bernstein(p):
    # Independent bivariate Bernstein check on [0,3/5] x [0,1].
    poly = s.Poly(p,g,x,domain=s.QQ)
    m,n = poly.degree_list()
    for i,j in product(range(m+1),range(n+1)):
        coefficient=sum(Q(int(c.p),int(c.q))*cap**k*Q(comb(i,k),comb(m,k))*
                        Q(comb(j,l),comb(n,l)) for (k,l),c in poly.terms()
                        if k<=i and l<=j)
        assert coefficient >= 0
    return (m+1)*(n+1)

def check_envelopes():
    count = 0
    for p,val in [(A-B,"2/3"),(E-F,"188/75")]:
        reduce_interval(p,1,False,val)
        count += bernstein(p)
    for v,y,a,b,rev,val in [(w,w,A,B,False,"17/500"),
                            (w,u,A,B,True,"5041/62500"),
                            (u,w,E,F,True,"5687/31250")]:
        p=v-step-a-b*(v*y-1)/5
        p0,p1=p.subs(x,0),p.subs(x,1)
        zero(p-(1-x)*p0-x*p1-x*(1-x)*b/5)
        reduce_interval(p0,1,rev,val)
        reduce_interval(p1,0,False,"2/5")
        count += bernstein(p)
    for y,c,f,rev,vals in [
        (w,A,B,False,("17/150","32/15","382/375")),
        (u,E,F,True,("67248973/93750000","268/75","9/25"))]:
        p=(w-step)*(y-step)-A*c-both(A,B,c,f)*(w*y-1)
        assert s.degree(p,x)==2
        for i in range(3):
            reduce_interval(s.expand(p).coeff(x,i),2 if i==0 else 1,rev and i==0,vals[i])
        count += bernstein(p)
    print(f"14 exact univariate certificates and {count} Bernstein coefficients passed")
    for p in [B,F, w-step-1,u-step-1, R-L,
              L-1-((1+g)**2-1)/15,L**2-1-((1+g)**2-1)/5,
              2-u.subs(x,0),u-w]:
        bernstein(p)
    zero(R-L-g/30)
    print("Input, decrement, terminal costs and strict radius gap passed")

def check_bit_table():
    a,b,c,d=s.symbols('a b c d')
    tot=a+b+c+d
    det=a*d-b*c
    for i,j in product(range(2), repeat=2):
        t=((a,b),(c,d))
        zero(tot*t[i][j]-sum(t[i])*(t[0][j]+t[1][j])-(-1)**(i+j)*det)
    # tot^2 >= +/-4*det for nonnegative a,b,c,d
    zero(tot**2-4*det-(a-d)**2-(b+c)**2-2*(a+d)*(b+c)-4*b*c)
    zero(tot**2+4*det-(b-c)**2-(a+d)**2-2*(a+d)*(b+c)-4*a*d)
    print("Binary determinant and normalization identities passed")

def check_expansions():
    # Compare signed Shannon-entropy vectors, without choosing a law.
    def cmi(left,right,cond):
        h=Counter([cond|left,cond|right])
        h.subtract([cond,cond|left|right])
        return h
    def expand(left,right,cond):
        h=Counter()
        for k,l in product(range(len(left)),range(len(right))):
            v=cond.union(left[:k],right[:l])
            h.update(cmi({left[k]},{right[l]},v))
            yield left[k],right[l],v
        assert h==cmi(set(left),set(right),cond)
    count=0
    for assignment in product(range(4),repeat=6):
        a,b,c=([i for i,v in enumerate(assignment) if v==k] for k in (1,2,3))
        if not a or not c:
            continue
        outer=list(expand(a,c,frozenset(b)))
        for j,i,d in outer:
            j,i=sorted((j,i))
            lo,hi=sorted(t for t in d if t<j),sorted(t for t in d if t>i)
            mid=frozenset(t for t in d if j<t<i)
            first=list(expand(lo+[j],hi+[i],mid))
            assert first[-1]==(j,i,d)
            for v,t,q in expand([j]+lo[::-1],[i]+hi,mid):
                assert v<=j<i<=t and all(v<h<t for h in q)
        count+=1
    print(f"Chain rule and subset reduction passed for {count} six-site assignments")

def check_spatial_zero():
    # Polynomial network regression on a diagonal example with a
    # nontrivial spatial determinant. Each first-layer Bell pair is
    # read out by CNOT gates in layer two and classical damping.
    z=s.Symbol("z")
    n=6
    t=s.Rational(1,10)
    def neffect(y,a):
        return (1-t)*a if y else 1-(1-t)*a
    # After interpolation, conditional on the input bit j, the excited
    # population is (1-t)*(1+z*(2j-1))/2. Off-diagonals cannot feed
    # the diagonal through the remaining permutations and damping.
    def pair(a,b):
        return s.expand(sum(neffect(a,(1+z*(2*j-1))/2)*
                            neffect(b,(1+z*(2*j-1))/2) for j in (0,1))/2)
    pairp={(a,b):pair(a,b) for a,b in product((0,1),repeat=2)}
    def bits(k): return tuple(product((0,1),repeat=k))
    pre={}
    # Keep the outermost sites physical as in Section 4.
    def mixed(a,b):
        return s.expand(sum(neffect(a,j)*neffect(b,(1+z*(2*j-1))/2)
                            for j in (0,1))/2)
    for a,b,c,d,e,f in bits(n):
        pre[a,b^c,c,d^e,e,f]=s.Poly(mixed(a,b)*pairp[c,d]*mixed(f,e),z,domain=s.QQ)
    assert sum(pre.values()).as_expr()==1
    nonzero=0
    for middle in product((None,0,1),repeat=n-2):
        table={}
        for a,b in bits(2):
            obs=(a,)+middle+(b,)
            table[a,b]=sum(p*s.prod(neffect(y,j) for y,j in zip(obs,inp)
                                    if y is not None) for inp,p in pre.items())
        det=table[0,0]*table[1,1]-table[1,0]*table[0,1]
        assert all(det.nth(i)==0 for i in range(n-2))
        nonzero+=int(det.nth(n-2)!=0)
    assert nonzero>0
    print(f"Polynomial cut check passed for 81 partial strings, {nonzero} attain order four")

def check_geometry():
    # Regression tests for open edge handling, unmatched outputs and spatial cuts.
    # At a cut k, label each gate block by its side, including singleton blocks.
    for n in range(3,19):
        for d in range(2,12):
            seen=[0]*n
            for t in range(1,d+1):
                start=(t-1)%2
                gates=[(j,j+1) for j in range(start,n-1,2)]
                idle=set(range(n)).difference(*gates)
                assert idle <= {0,n-1}
                for pair in gates:
                    assert len({0,n-1}.intersection(pair))<=1
                    for j in pair:
                        seen[j]+=1
                if t%2==0:
                    assert min(seen)>=t//2
                for k in range(1,n-1):
                    for gate in gates:
                        assert max(gate)<=k or min(gate)>=k
            for j in (0,n-1):
                assert 2*seen[j]-(j not in idle)+(j==n-1 and n%2==1)==d
    print("Open-boundary scheduling and cut regression checks passed")

def check_shallow():
    # All-zero common output mass for every retained block of size <= 6.
    for k in range(1,7):
        for ones in range(k+1):
            zero(g**ones-g**k-(1-g)*sum(g**j for j in range(ones,k)))
    # Exact example. Bell pairs 12,34 measured after a CNOT 3->2,
    # with independent losses after each layer. The gates permute basis
    # states after the first layer, so only the Bell diagonals are needed.
    # Site 4 is traced out. See if conditional independence actually fails.
    t=Q(1,10)
    mass={bits:Q(0) for bits in product(range(2),repeat=3)}
    for a,b in product(range(2),repeat=2):
        for y in product(range(2),repeat=6):
            k=sum(y)
            l,r,z=a*y[0],a*y[1],b*y[2]
            mass[l*y[3],(r^z)*y[4],z*y[5]] += Q(1,4)*(1-t)**k*t**(6-k)
    assert sum(mass.values())==1
    det=mass[0,1,0]*mass[1,1,1]-mass[0,1,1]*mass[1,1,0]
    assert det!=0
    print("Common-mass checks passed, exact depth-2 determinant for X2=1 is",det)

def lean():
    here=Path(__file__).resolve().parent
    env=dict(os.environ,LEAN_NUM_THREADS="1",TMPDIR=str(here))
    proc=subprocess.run(["/bin/sh","check_lean.sh"],env=env,cwd=here,
                        text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
    print(proc.stdout,end="",flush=True)
    assert proc.returncode==0 and "version 4.35.0," in proc.stdout
    assert "sorryAx" not in proc.stdout and "warning:" not in proc.stdout
    expected=("fullExpansion","positiveWeights","readingOne","readingTwo","strictGain",
              "interiorWeight","endWeight","singleInterior","singleNextToEnd","singleEnd",
              "twoInterior","twoMixed")
    for name in expected:
        assert f"'PC90222.{name}' depends on axioms: [propext, Classical.choice, Quot.sound]" in proc.stdout, name
    print("Lean 4.35.0 ordered-field certificates (12 theorems) passed")

if __name__ == "__main__":
    if sys.argv[1:] not in ([],["--lean"]):
        raise SystemExit("usage: verify_pc90222.py [--lean]")
    check_twirl()
    check_envelopes()
    check_bit_table()
    check_expansions()
    check_spatial_zero()
    check_geometry()
    check_shallow()
    if sys.argv[1:]:
        lean()
    print("ALL VERIFICATION CHECKS PASSED")
