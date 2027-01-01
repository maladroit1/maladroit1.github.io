#!/usr/bin/env python3
"""Reproduce four idealized examples from the 1 January 2027 research note.
Standard library only. Floating-point checks are not outward-rounded certificates.
"""
from math import sin, cos, cosh, exp, sqrt, pi, isclose
from cmath import exp as cexp
from fractions import Fraction as F
from itertools import combinations

def area(n, N, phi=0.):
    h=1/n
    s=(1.,0.,0.,0.)
    def rhs(t,a,b,ip,im):
        w=sin(N*t+phi)/N
        return b,-cos(N*t+phi)**2*a,exp(2*w)/a**2,exp(-2*w)/a**2
    def add(s,k,m):
        return tuple(x+m*y for x,y in zip(s,k))
    for i in range(n):
        t=i*h
        k1=rhs(t,*s)
        k2=rhs(t+h/2,*add(s,k1,h/2))
        k3=rhs(t+h/2,*add(s,k2,h/2))
        k4=rhs(t+h,*add(s,k3,h))
        s=tuple(x+h*(a+2*b+2*c+d)/6 for x,a,b,c,d in zip(s,k1,k2,k3,k4))
    return s[0]**2*s[2]*s[3]

def cell_mean_enclosure(n, N):
    # Exact averages in mathematical real arithmetic; floating evaluation here.
    h=1/n
    z,d,delta=0.,1.,0.
    for i in range(n):
        lo,hi=i*h,(i+1)*h
        p=.5+(sin(2*N*hi)-sin(2*N*lo))/(4*N*h)
        p=max(0.,min(1.,p))
        delta+=.5*p*(1-p)*h*h
        if p==0:
            z,d=z+h*d,d
        else:
            r=sqrt(p); c=cos(r*h); s=sin(r*h)
            z,d=c*z+s/r*d,-r*s*z+c*d
    assert delta<=h/8+1e-14
    lower=max(sin(1),z-delta)**2
    upper=min(1.,z+delta)**2*cosh(2/N)**2
    return lower,upper

def check_solver():
    N=23460*pi
    coarse=[area(n,N) for n in (17,23,30)]
    fine=[area(n,N) for n in (117300,234600)]
    assert max(coarse)-min(coarse)<2e-6
    assert abs(fine[0]-fine[1])<1e-9
    assert .16<abs(coarse[-1]-fine[-1])/fine[-1]<.17
    print('RK4 coarse',*[f'{x:.12f}' for x in coarse])
    print('RK4 resolved',*[f'{x:.12f}' for x in fine])
    low,high=cell_mean_enclosure(1000,N)
    assert low<=fine[-1]<=high
    print('Analytical-form enclosure, floating evaluation:',low,high)
    for h in (.1,.05,.01,.001):
        z=sin(h/2)+(1-h/2)*cos(h/2)
        v=sqrt(2)*sin(h/sqrt(2))+(1-h)*cos(h/sqrt(2))
        ratio=abs(z-v)/(h*h/8)
        assert 0<ratio<=1.000001
        print('Concentrated-cell error/bound',h,ratio)

def alarm(B,s,q,a=2):
    # Two all-miss alarm; reserve 6 for each seed, catches cost 1..5.
    v=[[0.]*(a+1) for _ in range(B+1)]
    for b in range(B+1):
        v[b][a]=1.
        if b>=6:
            for x in range(a):
                v[b][x]=sum(p*v[b-k][x] for k,p in enumerate(s,1))+q*v[b-6][x+1]
    return v[B][0]

def check_review():
    law={0:F(4,25),1:F(4,5),5:F(1,25)}
    assert sum(law.values())==1
    marginal=sum(s*p for s,p in law.items())/5
    pair=sum(s*(s-1)*p for s,p in law.items())/20
    assert marginal==F(1,5) and pair==marginal**2
    ratio=law[5]/marginal**5
    assert ratio==125
    print('Review all-miss: independent',float(marginal**5),'constructed',float(law[5]),'ratio',ratio)
    for B in (13,200,400):
        alt=alarm(B,[.8,.16,0,0,0],.04)
        null=alarm(B,[.8*.2**i for i in range(5)],.2**5)
        worst=alarm(B,[1-.2**5,0,0,0,0],.2**5)
        assert null<=worst
        print('Budget',B,'alt',alt,'iid null',null,'max-null control',worst)
    assert isclose(alarm(13,[.8,.16,0,0,0],.04),.00416)
    assert isclose(alarm(400,[.8,.16,0,0,0],.04),.999982060555199)

def check_imaging():
    A=[0,1,4,10,12,17];B=[0,1,8,11,13,17]
    def distances(s):return sorted(abs(x-y) for x,y in combinations(s,2))
    assert distances(A)==distances(B)==[1,2,3,4,5,6,7,8,9,10,11,12,13,16,17]
    def V(s,f):return sum(cexp(2j*pi*f*x) for x in s)/6
    def g(s,u):return 1+2*abs(V(s,u))**2+abs(V(s,2*u))**2+2*(V(s,u)**2*V(s,-2*u)).real
    vals=[g(A,1/8),g(B,1/8),g(A,3/8),g(B,3/8)]
    assert isclose(vals[0],vals[3],abs_tol=1e-12) and isclose(vals[1],vals[2],abs_tol=1e-12)
    assert isclose(vals[0],14/9+(1-2*sqrt(2))/27)
    assert isclose(vals[1],14/9+(1+2*sqrt(2))/27)
    print('Identical pair distances:',distances(A))
    print('g3 A, B at 1/8 then 3/8:',*[f'{v:.12f}' for v in vals])

def check_shape():
    R=F(10);a=F(5,1000)
    assert R-8*a>0
    width=2*R
    enclosing_diameter=2*(R+a)
    bore=F(20005,1000)
    assert width==20 and enclosing_diameter>bore
    print('Width',float(width),'circle diameter',float(enclosing_diameter),'bore',float(bore))

def stress():
    # The original equal-budget 72-case stress suite.
    seed=20261231
    def u():
        nonlocal seed
        seed=(1664525*seed+1013904223)&0xffffffff
        return seed/2**32
    cases=[(N*pi,phi) for N in (10,20,40,80,120,160)
           for phi in (0,.2,.7,1.1,1.57,2.2)]
    cases += [((5+155*u())*pi,2*pi*u()) for _ in range(36)]
    arms=[(10,20,40),(17,23,30),(13,24,33)]
    admissions=[0]*3; false=[0]*3; maxref=0.
    for N,phi in cases:
        r0,r1=area(16000,N,phi),area(32000,N,phi)
        maxref=max(maxref,abs(r0-r1)/abs(r1))
        for i,ns in enumerate(arms):
            vals=[area(n,N,phi) for n in ns]
            if (max(vals)-min(vals))/abs(vals[-1])<.005:
                admissions[i]+=1
                false[i]+=abs(vals[-1]-r1)/abs(r1)>=.01
    assert admissions==[35,49,41] and false==[12,0,0],(admissions,false)
    print('72 stress cases; admitted',admissions,'false admissions',false,'max ref relative spread',maxref)

if __name__=='__main__':
    check_solver(); check_review(); check_imaging(); check_shape()
    import sys
    if '--stress' in sys.argv: stress()
    print('All four examples checked. Synthetic only; no physical or provider measurements.')
