#!/usr/bin/env python3
"""Exact Gaussian-integer polynomial, two-copy Haar moment, and circuit CMI cross-checks for PC-90222.

Verifies exact coefficientwise equivalence of the rescheduled boundary circuit across 48 parity
combinations, 3,120 determinant zero tables, 1,920 upward-rounded two-copy rational bounds, and
2,304 circuit CMI evaluations across partial, exterior, and interleaved conditioning sets.
"""
import os
for key in ('VECLIB_MAXIMUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key]='1'
import itertools as it
from math import ceil, sqrt, prod
from fractions import Fraction as Fr
from functools import lru_cache
import sys
import numpy as np
import sympy as sym
if not __debug__: raise RuntimeError('Assertions must be enabled')
rng=np.random.default_rng(90222002)
sizes=range(3,7)
rates=[5,20,45,59]  # hundredths
def pairs(n,t):
    return range((t-1)%2,n-1,2)

def on(A,M,axes):
    # Left multiplication on a tensor factor, preserving all spectator indices.
    pre=tuple(range(len(axes)))
    B=np.moveaxis(A,axes,pre)
    return np.moveaxis((M@B.reshape(M.shape[1],-1)).reshape(B.shape),pre,axes)

def haar():
    Z=rng.standard_normal((4,4))+1j*rng.standard_normal((4,4))
    Q,R=np.linalg.qr(Z)
    return Q*(R.diagonal()/np.abs(R.diagonal()))

def rational_gate():
    # Rational complex reflection times random monomial unitaries, exactly in U(4).
    v=rng.choice([-3,-2,-1,1,2,3],(4,2))
    v=v[:,0]+1j*v[:,1]
    den=int((v.conj()@v).real)
    U=den*np.eye(4)-2*np.outer(v,v.conj())
    U=U[rng.permutation(4)]*rng.choice([1,-1,1j,-1j],4)
    assert np.array_equal(U@U.conj().T, den**2*np.eye(4))
    return U.real.astype(int).astype(object),U.imag.astype(int).astype(object),den

def exact_unitary(A,n,k,gate):
    B,C,_=gate
    for sites,sign in [((k,k+1),1),((n+k,n+k+1),-1)]:
        def apply(x,y):
            return (on(x,B,sites)-on(y,C*sign,sites),
                    on(y,B,sites)+on(x,C*sign,sites))
        A=apply(*A[:2])+apply(*A[2:])
    return A

def exact_noise(A,n,k,p,kind):
    # Each element is a polynomial over Z[i,sqrt(100-p)] / common_denominator.
    # kind 0 = M_z, kind 1 = N_g, kind 2 = N_G. Nominal denominator 200 or 40000.
    q=100-p
    a=[np.moveaxis(x,(k,n+k),(0,1)) for x in A]
    out=[]
    for h,X in enumerate(a):
        Y=a[h^2]  # coefficient paired by multiplication by sqrt(q)
        if not kind:
            H=np.empty(X.shape[:-1]+(X.shape[-1]+1,),dtype=object)
            H[...,0]=0
            H[0,0,...,-1]=H[1,1,...,-1]=0
            T=X[0,0]+X[1,1]
            H[0,0,...,:-1]=(100+p)*T
            H[1,1,...,:-1]=q*T
            tmp=q*(X[0,0]-X[1,1])
            H[0,0,...,1:]+=tmp
            H[1,1,...,1:]-=tmp
            for r,c in [(0,1),(1,0)]:
                H[r,c,...,1:]=(20*q if h<2 else 20)*Y[r,c]
        else:
            H=np.empty_like(X)
            den=200**kind
            coeff=(2*q)**kind
            H[0,0]=den*X[0,0]+(den-coeff)*X[1,1]
            H[1,1]=coeff*X[1,1]
            for r,c in [(0,1),(1,0)]:
                H[r,c]=400*q*X[r,c] if kind==2 else (20*q if h<2 else 20)*Y[r,c]
        out.append(np.moveaxis(H,(0,1),(k,n+k)))
    return tuple(out)

def exact_poly(n,d,p,gates,early):
    A=tuple(np.zeros((2,)*(2*n)+(1,),object) for _ in range(4))
    A[0].flat[0]=1
    den=1
    for t,L in enumerate(gates,1):
        for k,U in L:
            A=exact_unitary(A,n,k,U)
            den*=U[2]**2
        for k in range(n):
            end=k in (0,n-1)
            if early and end:
                hit=any(k in (j,j+1) for j,_ in L)
                if not hit:
                    if t==1: # identity at the first unmatched right endpoint
                        A=tuple(x*200 for x in A)
                        den*=200
                    continue
                mode=1 if t==d else 2
            else:
                mode=int(end or t==d)
            A=exact_noise(A,n,k,p,mode)
            den*=200**max(1,mode)
    m=(n-2)*(d-1)
    out=[np.diagonal(a.reshape(2**n,2**n,m+1),axis1=0,axis2=1).T for a in A]
    assert not out[1].any() and not out[3].any()
    for a,b in zip([out[0],out[2]],[den,0]):
        assert list(a.sum(axis=0))==[b]+[0]*m
    return out[0],out[2],den

def all_determinants(n,A,B,q):
    # Full convolution of exact unscaled numerators, every j<i, all S and b.
    width=A.shape[-1]
    both=np.stack([A,B],axis=-1).reshape((2,)*n+(width,2))
    tested=nonzero=sharp=low=0
    for j,i in it.combinations(range(n),2):
        r=i-j-1
        for b in it.product([slice(None),0,1],repeat=r):
            index=[slice(None)]*n
            index[j+1:i]=b
            raw=both[tuple(index)]
            T=raw.sum(axis=tuple(k for k in range(raw.ndim-2) if k not in (j,raw.ndim-3-(n-1-i))))
            assert T.shape==(2,2,width,2)
            def mult(x,y):
                a,b=x.T
                c,d=y.T
                return np.stack([np.convolve(a,c)+q*np.convolve(b,d),np.convolve(a,d)+np.convolve(b,c)])
            D=mult(T[0,0],T[1,1])-mult(T[0,1],T[1,0])
            assert not D[:,:r].any()
            tested+=1
            low+=r
            nonzero+=bool(D.any())
            sharp+=int(r>0 and bool(D[:,r].any()))
    return np.array([tested,low,nonzero,sharp])

def gate_list(n,d):
    return [[(k,haar()) for k in pairs(n,t)] for t in range(1,d+1)]

def local_maps(g):
    # Computational matrix units order 00,01,10,11. Construct from Kraus operators.
    K=np.diag([1.,np.sqrt(1-g)])
    J=np.array([[0,np.sqrt(g)],[0,0]])
    N=np.kron(K,K)+np.kron(J,J)
    tr=np.array([1.,0.,0.,1.])
    return N,np.outer(N@tr/2,tr)

def density(n,g,gate_layers,z,early=False,stages=False,polynomial=False):
    d=len(gate_layers)
    B=np.zeros((2,)*(2*n)+(1,),complex)
    B.flat[0]=1
    N,reset=local_maps(g)
    double=local_maps(1-(1-g)**2)[0]
    for t,L in enumerate(gate_layers,1):
        if stages and t==d: before=B[...,0].copy()
        matched=set()
        for j,U in L:
            B=on(on(B,U,(j,j+1)),U.conj(),(n+j,n+j+1))
            matched.update([j,j+1])
        if stages and t==d: after=B[...,0].copy()
        for k in range(n):
            axes=(k,k+n)
            if k in (0,n-1) and early:
                if k in matched:
                    B=on(B,double if t<d else N,axes)
            elif k in (0,n-1) or t==d:
                B=on(B,N,axes)
            elif polynomial:
                C=np.zeros(B.shape[:-1]+(B.shape[-1]+1,),complex)
                C[...,:-1]=on(B,reset,axes)
                C[...,1:]+=on(B,N-reset,axes)
                B=C
            else:
                B=on(B,reset+z*(N-reset),axes)
    diag=B.reshape(2**n,2**n,-1).diagonal(axis1=0,axis2=1).T
    if polynomial: return diag
    return (diag[:,0],before,after) if stages else diag[:,0]

def test_polys():
    ferr=0.
    total=np.zeros(4,dtype=int)
    err=0.
    for n,d in it.product(sizes,[3,4,5]):
        gs=[[(j,rational_gate()) for j in pairs(n,t)] for t in range(1,d+1)]
        numeric=[[(j,(a.astype(float)+1j*b.astype(float))/c) for j,(a,b,c) in layer] for layer in gs]
        hs=gate_list(n,d)
        for p in rates:
            g=p/100
            q=100-p
            a,b,den=exact_poly(n,d,p,gs,False)
            x,y,v=exact_poly(n,d,p,gs,True)
            assert den==v and np.array_equal(a,x) and np.array_equal(b,y)
            for sign in [-1,1]:
                for c1,c2 in ((a,x),(b,y)):
                    assert np.array_equal(exact_point(c1,p,sign),exact_point(c2,p,sign))
            total+=all_determinants(n,a,b,q)
            coef=(np.array(a/den,float)+sqrt(q)*np.array(b/den,float))
            # Independently propagate all coefficients for QR Haar draws in complex128.
            ph=density(n,g,hs,0,polynomial=True)
            ph2=density(n,g,hs,0,early=True,polynomial=True)
            ferr=max(ferr,fourier_check(n,d,g,ph))
            err=max(err,np.max(np.abs(ph-ph2)))
            for theta in [0.53,-1.82,2.24]:
                z=(1+g/3)*np.exp(1j*theta)
                for gates,co in [(numeric,coef),(hs,ph)]:
                    val=np.polynomial.polynomial.polyval(z,co.T)
                    for early in [True,False]:
                        err=max(err,np.max(abs(val-density(n,g,gates,z,early))))
        print('polynomial (n,d)',n,d,'4 rates passed, running counts',total,'max discrepancy',float(err))
    print("QR Haar max DFT/coefficient and low-order error",ferr)
    assert err<1e-11 and total[3]>0
    print('exact tables, low coefficients, nonzero determinants, positive gaps sharp',total)

def arithmetic():
    g,x,y=sym.symbols('g x y')
    cap=sym.Rational(3,5)
    def metrics(t,z):
        # Independent from the four squared Pauli columns.
        a=1+t*t
        return a,z*z*(2*(1-t)+(1-t)**2)/3
    a,b=metrics(g,1+g/3)
    e,f=metrics(g*(2-g),sym.Integer(1))
    w,u,s=1+g+x,1+g*3/2+x,g*g/100
    tests=[(a-b,1,False),(e-f,1,False)]
    for left,right,t,h in [(w,w,a,b),(w,u,a,b),(u,w,e,f)]:
        gap=sym.expand(left-s-t-3*h*(left*right-1)/15)
        assert sym.simplify(gap.coeff(x,2)+h/5)==0 and sym.degree(gap,x)==2
        tests.extend([(gap.subs(x,0),1,right!=left),(gap.subs(x,1),0,False)])
    for v,t,h in [(w,a,b),(u,e,f)]:
        k=((a+3*b)*(t+3*h)-a*t)/15
        gap=sym.expand((v-s)*(w-s)-a*t-k*(w*v-1))
        assert sym.degree(gap,x)==2
        tests.extend((gap.coeff(x,j),1+int(j==0),j==0 and v==u) for j in range(3))
    expected='2/3 188/75 17/500 2/5 5041/62500 2/5 5687/31250 2/5 17/150 32/15 382/375 67248973/93750000 268/75 9/25'.split()
    for no,(pol,k,flip) in enumerate(tests,1):
        P,rem=sym.div(sym.Poly(pol,g),sym.Poly(g**k,g))
        assert rem.is_zero
        C=sym.Poly(P.as_expr().subs(g,cap-y if flip else y),y).all_coeffs()
        value=0
        for c in C[:-1]:
            value=c+cap*min(value,0)
        if no==1: assert [c*27 for c in C[::-1]]==[18,39,-2,-1]
        if no==9:
            assert value==sym.Rational(42209,150000)
            assert [c*2430000 for c in C[::-1]]==[275400,2759400,-3329757,-216000,336000,104000,-12000,-12000,-2000]
        value=C[-1]+cap*min(value,0)
        assert value==sym.Rational(expected[no-1])>0
        print('Horner',no,'degree',len(C)-1,'b0',value)
    print('Pu root',sym.nroots((2-g)**2*(3-g)-3*(1+g))[0])

def chain_tests():
    def masks(m):
        return [1<<k for k in range(m.bit_length()) if m>>k&1]
    # Expand with alternating outer orientations. Reverse both for the other pass.
    count=outer=inner=0
    for n in range(2,8):
        for labels in it.product(range(4),repeat=n):
            A,B,C=[sum(1<<k for k,t in enumerate(labels) if t==v) for v in (1,2,3)]
            if not A or not C: continue
            count+=1
            sep=min(abs(a.bit_length()-c.bit_length()) for a in masks(A) for c in masks(C))
            for step in [1,-1]:
                num=0
                D1=B
                for a in masks(A)[::step]:
                    D=D1
                    for c in masks(C)[::-step]:
                        outer+=1
                        j,i=sorted([a,c])
                        lo=D&(j-1)
                        hi=D&~(2*i-1)
                        mid=D^lo^hi
                        assert not D&(j|i) and mid|lo|hi==D
                        Q=mid
                        for jj in masks(lo|j)[::-1]:
                            H=Q
                            for ii in masks(hi|i):
                                num+=1
                                assert jj<=j<i<=ii and ii.bit_length()-jj.bit_length()>=sep
                                assert H&~(ii-2*jj)==0
                                H|=ii
                            Q|=jj
                        D|=c
                    D1|=a
                assert num<=n**4
                inner+=num
    print('chain triples, outer, inner',count,outer,inner)

# Exact averaged density matrices on two copies, computed in the computational
# basis. Contract a test against |rho> <rho| for row-vectorized rho. A traced
# site tests |I><I|, a site in F tests 2*I4 (Hilbert-Schmidt Parseval).
@lru_cache(None)
def contractions(g,end,mode,observe):
    # Return Tr(Q), <I|Q|I> for the local test pulled back through the channel.
    # z/R = (3+4i)/5. Squared magnitudes of coherences have no radicals.
    if not observe: return Fr(2),Fr(4)
    rate=(2*g-g*g if end and mode!=2 else g)
    z=1 if end or mode==2 else 1+g/3
    r,i=(Fr(1),Fr(0)) if z==1 else (3*z/5,4*z/5)
    # Output diagonals for inputs |0><0|, |1><1|. Channel defined by reset and Kraus.
    maps=[]
    for value,center in [(1,(1+rate)/2),(rate,(1+rate)/2)]:
        re=center+r*(value-center)
        im=i*(value-center)
        maps.append(((re,im),(1-re,-im)))
    weights=(2/(1+rate),2/(1-rate)) if mode==2 else (2,2)
    trace=sum(weights[k]*(x*x+y*y) for row in maps for k,(x,y) in enumerate(row))
    overlap=sum(weights[k]*sum(row[k][j] for row in maps)**2 for k in range(2) for j in range(2))
    # mode 1 at an end: diagonal test only (that end idles next layer).
    if mode==0 or (mode==1 and not end): trace+=4*(1-rate)*(r*r+i*i)
    return trace,overlap

@lru_cache(None)
def pair_transfer(g,left,right,mode):
    P=np.full((4,4),Fr(0),object)
    for row,(l,r) in enumerate(it.product((0,1),repeat=2)):
        T0,E0=contractions(g,left,mode,l)
        T1,E1=contractions(g,right,mode,r)
        T,E=T0*T1,E0*E1
        # Haar-Weingarten integral on 4x4 matrices, projected on I16, |I4><I4|.
        # Gram matrix [[16,4],[4,16]]. The F pair test is 4*I16.
        P[row,0]=(4*E-T)/60
        P[row,3]=(4*T-E)/240
        assert min(P[row])>=0
        if mode==0:
            def ab(edge):
                t=1-(1-g)**2 if edge else g
                return 1+t*t,(1 if edge else (1+g/3)**2)*(1-t)*(1-t/3)
            a,b=ab(left)
            e,f=ab(right)
            m,h=[(1,0),(e,f/5),(a,b/5),(a*e,(3*b*f+b*e+a*f)/5)][row]
            assert P[row,0]==m-h and P[row,3]==h
        if mode==2:
            alpha=(((1+(1-g)/(1+g))**(l+r))-1)/15
            assert P[row,0]==1-alpha and P[row,3]==alpha
    return P

def layer_transfer(n,g,t,mode):
    # mode 1 asks for the exact diagonal test on the next idle site(s).
    # A pair touching an end in this layer idles at that end in the next.
    mat=np.array([[Fr(1)]],object)
    k=0
    while k<n:
        if k in pairs(n,t):
            mat=np.kron(mat,pair_transfer(g,k==0,k==n-2,mode))
            k+=2
        else:
            mat=np.kron(mat,np.identity(2,dtype=int))
            k+=1
    return mat

def rhs(n,g):
    w=[1+3*g/2]+[1+g]*(n-2)+[1+3*g/2]
    return [prod(v for v,k in zip(w,b) if k) for b in it.product(range(2),repeat=n)], [4*(1+3*g/10)**k.bit_count() for k in range(2**n)]

scale=10**36
def round_up(A):
    return np.array([[-(-v.numerator*scale//v.denominator) for v in row] for row in A],dtype=object)
def compose(A,B):
    return (A@B+scale-1)//scale

def deep_checks():
    # Exact rational coefficients, then upper enclosures by monotone integer
    # ceiling. Products of nonnegative matrices, no floating-point comparisons.
    for n,p in it.product(sizes,rates):
        g=Fr(p,100)
        K=ceil(100/g**2)
        fcap,pcap=rhs(n,g)
        initial=np.array([scale*2**k.bit_count() for k in range(2**n)],object)
        layers=[[round_up(layer_transfer(n,g,t,mode)) for t in (1,2)] for mode in (0,1,2)]
        first,second=layers[0]
        power=compose(second,first)
        k=K-1
        state=initial.copy()
        while k:
            if k&1: state=compose(power,state)
            k//=2
            if k: power=compose(power,power)
        # state is the full subset vector after 2K-2 layers.
        state=compose(first,state)
        peakF=peakP=0
        for d in range(2*K+1,2*K+5):
            last=(d-1)%2
            F=compose(layers[0][1-last],state)
            # Penultimate output with all next-idle tests left diagonal.
            stats=compose(layers[1][1-last],state)
            P=compose(layers[2][last],stats)
            assert F[0]>=scale and P[0]>=scale
            assert all(v<=scale*h for v,h in zip(F,fcap)),(n,p,d)
            assert all(v<=scale*h for v,h in zip(P,pcap)),(n,p,d)
            peakF=max(peakF,max(Fr(v,scale)/h for v,h in zip(F[1:],fcap[1:])))
            peakP=max(peakP,max(Fr(v,scale)/h for v,h in zip(P[1:],pcap[1:])))
            state=F
        print('enclosed n=%d g=%.2f d=%d..%d max nonempty ratios F=%.10f read=%.10f'%(n,g,2*K+1,2*K+4,peakF,peakP))

trace_pauli=np.array([[1,0,0,1],[0,1,1,0],[0,1j,-1j,0],[1,0,0,-1]],complex)
def pauli(B,n,skip=()):
    for k in range(n):
        if k not in skip: B=on(B,trace_pauli,(k,n+k))
    return B.transpose(tuple(t for k in range(n) for t in (k,n+k))).reshape((4,)*n)

def direct_twirl(n,p,B,k,z):
    # Computational Haar integral for each complex input spectator coefficient.
    # A column below is an arbitrary matrix of the pair, in sitewise vec order.
    g=p/100
    A=pauli(B,n,(k,k+1))
    X=np.moveaxis(A,(k,k+1),(0,1)).reshape(16,-1)
    ident=np.kron(trace_pauli[0],trace_pauli[0])
    v=abs(ident@X)**2
    t=np.sum(abs(X)**2,axis=0)
    # E[(UXU*)_ab conj((UXU*)_cd)] = a delta_ac delta_bd + b delta_ab delta_cd
    a=(4*t-v)/60
    b=(4*v-t)/60
    NN,RR=local_maps(g)
    EE=local_maps(2*g-g*g)[0]
    def channel(j): return EE if j in (0,n-1) else RR+z*(NN-RR)
    K=np.kron(trace_pauli@channel(k),trace_pauli@channel(k+1))
    vals=(np.sum(abs(K)**2,axis=1)[:,None]*a+(abs(K@ident)**2)[:,None]*b).real
    mask=np.array([[1,0,0,0],[1,1,1,1]],float)
    actual=np.kron(mask,mask)@vals
    expected=pair_transfer(Fr(p,100),k==0,k==n-2,0).astype(float)[:,[0,3]]@np.array([v,4*t])
    assert np.max(abs(expected-actual))<5.e-12
    return np.max(abs(expected-actual))

@lru_cache(None)
def selectors(n,dparity,p):
    g=p/100
    hit={j for k in pairs(n,2-dparity) for j in (k,k+1)}
    s=1
    refs=1
    read=1
    for k in range(n):
        s=np.kron(s,[[1,0,0,0],[1,1,1,1]])
        a=g if k in hit else 0
        refs=np.kron(refs,[(1+a)/2,(1-a)/2])
        read=np.kron(read,[[1,0],[1,(1-a)/(1+a)]])
    return s.astype(float),refs,read

def raw_stats(n,d,p,out,B,C):
    supports,refs,weighted=selectors(n,d%2,p)
    F=supports@(abs(pauli(B,n).ravel())**2)
    # Compute weighted marginal sum by brute force on all outcomes.
    readout=[]
    for bits in it.product(range(2),repeat=n):
        elim=tuple(j for j,b in enumerate(bits) if not b)
        prob=out.reshape((2,)*n).sum(axis=elim)
        ref=refs.reshape((2,)*n).sum(axis=elim)
        readout.append(np.sum(abs(prob)**2/ref))
    Zs=pauli(C,n)[(slice(None,None,3),)*n]
    assert np.max(abs(np.array(readout)-weighted@(abs(Zs.ravel())**2)))<1e-10
    return np.concatenate((F,np.array(readout)))

def averaged_stats(n,d,p):
    g=Fr(p,100)
    val=np.array([Fr(2)**i.bit_count() for i in range(2**n)],object)
    T=[layer_transfer(n,g,t,0) for t in (1,2)]
    for t in range(1,d-1):
        val=T[(t-1)%2]@val
    F=T[d%2]@val
    P=layer_transfer(n,g,d,2)@(layer_transfer(n,g,d-1,1)@val)
    return np.array(list(F)+list(P),float)

def crosschecks(reps=160):
    maxerr=0.
    peak=0.
    for n,p,d in it.product(sizes,rates,[6,7]):
        means=averaged_stats(n,d,p)
        runs=[]
        for trial in range(reps):
            g=p/100
            z=(1+g/3)*np.exp(1j*rng.uniform(-np.pi,np.pi))
            out,B,C=density(n,g,gate_list(n,d),z,True,True)
            if trial==0:
                for k in range(n-1): maxerr=max(maxerr,direct_twirl(n,p,B,k,z))
            runs.append(raw_stats(n,d,p,out,B,C))
        stderr=np.std(runs,axis=0,ddof=1)/sqrt(reps)
        # Diagnostic only: independent unitary samples, with no shots.
        scores=np.abs(np.mean(runs,axis=0)-means)/(stderr+1e-11)
        peak=max(peak,max(scores))
        print('MC vs exact two-copy moments n=%d g=%.2f d=%d reps=%d max standardized residual %.3f'%(n,g,d,reps,max(scores)))
    print('direct complex Twirl residual',maxerr,'peak statistical discrepancy (s.e.)',peak)

def direct_deep():
    # One independent path per size and rate. Neither (13) nor (14) is asserted
    # sample by sample. Check trace, (15) and compare with the ensemble caps.
    for n,p in it.product(sizes,rates):
        g=Fr(p,100)
        d=2*ceil(100/g**2)+1+(n+rates.index(p))%2
        z=(1+float(g)/3)*np.exp(1j*0.83)
        out,B,C=density(n,float(g),gate_list(n,d),z,True,True)
        assert abs(out.sum()-1)<1e-8
        stats=raw_stats(n,d,p,out,B,C)
        F,P=np.split(stats,2)
        h,k=rhs(n,g)
        print('single path n=%d g=%.2f d=%d abs(trace-1)=%.2g nonempty ratios F=%.6f read=%.6f'%(n,g,d,abs(out.sum()-1),max(F[1:]/np.array(h[1:],float)),max(P[1:]/np.array(k[1:],float))))

def physical_cmi(P,A,B,C):
    # Group in B,A,C order, explicitly marginalize the unused sites.
    n=P.ndim
    obs=B+A+C
    p=P.transpose(obs+tuple(k for k in range(n) if k not in obs)).reshape(
        1<<len(B),1<<len(A),1<<len(C),-1).sum(-1)
    pB=p.sum((1,2),keepdims=True)
    pAB=p.sum(2,keepdims=True)
    pBC=p.sum(1,keepdims=True)
    expected=pAB*pBC/pB
    delta=(p-expected)/expected
    # Center the KL summands to retain small CMIs.
    val=(expected*((1+delta)*np.log1p(delta)-delta)).sum()/np.log(2.)
    H=lambda x:-np.sum(x*np.log2(x))
    assert abs(val-(H(pAB)+H(pBC)-H(p)-H(pB)))<5e-13 and val>=-1e-15
    if len(A)==len(C)==1:
        det=p[:,0,0]*p[:,1,1]-p[:,1,0]*p[:,0,1]
        assert val<=2*sqrt(2)*np.sqrt(abs(det)).sum()/np.log(2.)+1e-13
    return val

def cmi_trials(reps=256):
    n=6
    examples=[
        ((0,),(),(5,)), ((0,),(1,3),(5,)), ((0,),(1,2,3,4),(5,)),
        ((1,),(0,2,5),(4,)), ((0,5),(1,4),(2,3)), ((0,3),(1,4),(2,5))]
    print('CMI columns (one-based A,B,C)')
    for groups in examples:
        print([tuple(i+1 for i in h) for h in groups])
    for d,g in it.product([3,7,13],[.1,.3,.5]):
        values=[]
        for _ in range(reps):
            probs=density(n,g,gate_list(n,d),1)
            assert np.max(abs(probs.imag))<1e-13 and min(probs.real)>0 and abs(probs.sum()-1)<1e-12
            P=probs.real.reshape((2,)*n)
            values.append([physical_cmi(P,*h) for h in examples])
        print('CMI g=%.1f d=%d N=%d mean(bits)'%(g,d,reps),*(f'{x:.8g}' for x in np.mean(values,axis=0)))
        print('standard errors',*(f'{x:.6g}' for x in np.std(values,axis=0,ddof=1)/sqrt(reps)))

def exact_point(C,p,sign):
    # z=(300+p)*(3 +/- 4i)/1500 exactly. Numerators over 1500^degree.
    re,im=3*(300+p),sign*4*(300+p)
    assert re**2+im**2==(5*(300+p))**2
    a,b=0,0
    for k,col in enumerate(C.T[::-1]):
        a,b=a*re-b*im+col*(1500**k),a*im+b*re
    return np.stack((a,b))

def fourier_check(n,d,g,co):
    # All QR-Haar tables. Compare DFT of the pointwise determinants to convolution.
    degree=2*(n-2)*(d-1)
    count=degree+1
    R=1+g/3
    powers=R**np.arange(count)
    z=R*np.exp(2j*np.pi*np.arange(count)/count)
    worst=0.
    for j,i in it.combinations(range(n),2):
        r=i-j-1
        for b in it.product([slice(None),0,1],repeat=r):
            index=[slice(None)]*n
            index[j+1:i]=b
            raw=co.reshape((2,)*n+(-1,))[tuple(index)]
            sites=[k for k in range(n) if isinstance(index[k],slice)]
            T=raw.sum(axis=tuple(k for k,v in enumerate(sites) if v not in (j,i)))
            D=np.convolve(T[0,0],T[1,1])-np.convolve(T[0,1],T[1,0])
            vals=np.polynomial.polynomial.polyval(z,T.transpose(2,0,1))
            det=vals[0,0]*vals[1,1]-vals[0,1]*vals[1,0]
            found=np.fft.fft(det)/count/powers
            worst=max(worst,max(abs(found-D)),max(abs(found[:r]),default=0))
            assert abs(sum(D))<=np.mean(abs(det))*R**(-r)*R/(R-1)+1e-12
    assert worst<1e-12
    return worst

if __name__=='__main__':
    checks={'arithmetic':arithmetic,'chain':chain_tests,'poly':test_polys,'moments':deep_checks,
            'cross':crosschecks,'cmi':cmi_trials,'paths':direct_deep}
    print('numpy',np.__version__,'sympy',sym.__version__)
    for name in (sys.argv[1:] or checks):
        seed={'poly':90222002,'paths':90222002,'cross':90222003,'cmi':90222004}.get(name,90222005)
        print('starting',name,'seed',seed,flush=True)
        rng=np.random.default_rng(seed)
        checks[name]()
        print('passed',name,flush=True)
    print('ALL CIRCUIT AND POLYNOMIAL CROSS-CHECKS PASSED')
