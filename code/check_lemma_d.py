import numpy as np
from scipy.special import jv
from scipy.optimize import brentq
pi=np.pi
def test(ka,xmax):
    F=lambda x:(jv(ka-.5,x)-jv(ka+.5,x))*(jv(ka-.5,x)+jv(ka+.5,x))
    xs=np.arange(ka,xmax,0.05); v=F(xs)
    r=[brentq(F,a,b,xtol=1e-13) for a,b,p,q in zip(xs,xs[1:],v,v[1:]) if p*q<0]
    r=np.array(r); cr=np.cumsum(r)
    g=np.concatenate([ka+np.logspace(-6,0,300),np.linspace(ka+1,min(xmax,ka+60),3000),np.linspace(ka+1,xmax-.1,3000),r[:400]-1e-7,r[:400]+1e-7]); g=g[(g<xmax)&(g>ka)]
    n=np.searchsorted(r,g); S0=np.where(n>0,n*g-np.concatenate([[0],cr])[n],0)
    D=np.sqrt(g*g-ka*ka); s=ka/g; w=g/D; q=ka*g*g/D**4; G=D-ka*np.arccos(s)
    f=(2/pi)*(g*D/2+ka*ka*np.arccosh(g/ka)/2-ka*g*np.arccos(s)); J=S0-f
    th=np.arctan2(jv(ka+.5,g),jv(ka-.5,g)); t=np.tan(th-pi/4); a=np.arctan(np.sqrt((1+s)/(1-s))*t)
    P=2*a/pi; P=P-np.floor(P)  # frac part is right up to parity; frac(Phi)
    S=lambda y:((y-np.floor(y))-(y-np.floor(y))**2)/2-1/12
    Ji=-1/(12*pi) if 0 else None
    return g,J,w,q,s,S(P),S(2*G/pi-.5),n,2*G/pi-.5+1
def Jinf(ka):
    from scipy.integrate import solve_ivp,quad
    from scipy.special import ive
    f=lambda z:z*(1-(2*np.sqrt(ive(ka-.5,z)*ive(ka+.5,z))/(ive(ka-.5,z)**2+ive(ka+.5,z)**2)**0)) 
    return None
for ka in [.5,1,1.5,2,3,5,10.5,30,100.5,400]:
    xm=ka*3+300
    g,J,w,q,s,S1,S0,n,_=test(ka,xm)
    base=J-(pi/2)*w*S1+(w-1)/(12*pi)
    m=g>xm-60; ji=np.mean(base[m])   # far value
    e1=np.abs(base-ji)/(q*(.2790+.0802*s+.0115*s*s)); e2=np.abs(J-(pi/2)*w*S0+(w-1)/(12*pi)-ji)/(q*(.5290+.1219*s+.0115*s*s))
    mm=g<ka+.6*(xm-ka)
    i=np.argmax(e1*mm);j=np.argmax(e2*mm)
    print(ka,"Jinf %.6f"%ji,"spread %.1e"%np.ptp(base[m]),"rat1 %.3f at %.4f"%(e1[i],g[i]),"rat2 %.3f at %.4f"%(e2[j],g[j]))
