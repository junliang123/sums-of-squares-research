"""Exact 75-comparison norm minimum on balanced binary reduction candidates."""
from fractions import Fraction
from math import isqrt


Y_BOXES = ((1,0,2,1),(1,1,4,2),(0,1,2,1))


def times(x,y):
    return (x[0]*y[0]+3*x[1]*y[1],x[0]*y[1]+x[1]*y[0])


def plus(x,y):
    return (x[0]+y[0],x[1]+y[1])


def norm(x):
    return x[0]**2-3*x[1]**2


def evaluate(F,p,q,s,t):
    a,h,u,v,c,e=F
    x=(p,q)
    y=(s,t)
    A=times((a,2*h),times(x,x))
    cross=times((2*u,2*v),times(x,y))
    C=times((c,2*e),times(y,y))
    return plus(plus(A,cross),C)


def valid(F):
    a,h,u,v,c,e=F
    A=(a,2*h)
    n=norm(A)
    if a<=0 or n<=0:
        return False
    centered=times((a,-2*h),(u,v))
    if any(abs(2*j)>n for j in centered):
        return False
    b2=times((u,v),(u,v))
    ac=times(A,(c,2*e))
    D=(ac[0]-b2[0],ac[1]-b2[1])
    H_num=times(D,times((a,-2*h),(a,-2*h)))
    return D[0]>0 and norm(D)>0 and 16*norm(D)>=n*n and 2*abs(H_num[1])<=H_num[0]


def minimum(F):
    """Return the true norm minimum and an attaining vector. Requires valid(F)."""
    if not valid(F):
        raise ValueError("Center B/A, balance H=D/A^2, and require 16 N(D)>=N(A)^2>0 first.")
    a,h,*_=F
    best=a*a-12*h*h
    vector=(1,0,0,0)
    for s,t,pmax,qmax in Y_BOXES:
        for p in range(-pmax,pmax+1):
            for q in range(-qmax,qmax+1):
                value=norm(evaluate(F,p,q,s,t))
                if value<best:
                    best,vector=value,(p,q,s,t)
    return best,vector


def trace_minimum(F):
    """Independent 4-dimensional enumeration; no candidate reduction or y classification."""
    a,h,u,v,c,e=F
    m=[[a,6*h,u,3*v],[6*h,3*a,3*v,3*u],[u,3*v,c,6*e],[3*v,3*u,6*e,3*c]]
    U=[[Fraction(int(i==j)) for j in range(4)] for i in range(4)]
    D=[]
    for i in range(4):
        d=m[i][i]-sum((D[k]*U[k][i]**2 for k in range(i)),Fraction(0))
        assert d>0
        D.append(d)
        for j in range(i+1,4):
            U[i][j]=(m[i][j]-sum(D[k]*U[k][i]*U[k][j] for k in range(i)))/d
    v=[0]*4
    best=a*a-12*h*h
    points=0
    def enumerate_short(i,budget):
        nonlocal best,points
        if i<0:
            if any(v):
                p,q,s,t=v
                real=a*(p*p+3*q*q)+12*h*p*q+2*u*(p*s+3*q*t)+6*F[3]*(p*t+q*s)+c*(s*s+3*t*t)+12*e*s*t
                rad=2*h*(p*p+3*q*q)+2*a*p*q+2*u*(p*t+q*s)+2*F[3]*(p*s+3*q*t)+2*e*(s*s+3*t*t)+2*c*s*t
                best=min(best,real*real-3*rad*rad)
                points+=1
            return
        shift=sum((U[i][j]*v[j] for j in range(i+1,4)),Fraction(0))
        den=shift.denominator
        bound=isqrt((budget*den*den)//D[i])
        lo=-((bound+shift.numerator)//den)
        hi=(bound-shift.numerator)//den
        for z in range(lo,hi+1):
            v[i]=z
            enumerate_short(i-1,budget-D[i]*(z+shift)**2)
    enumerate_short(3,Fraction(isqrt(4*best)))
    return best,points
