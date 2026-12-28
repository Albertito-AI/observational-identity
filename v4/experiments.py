"""Rebuild the paper's vector figures and print independent checks."""
import numpy as np
from numpy import pi,exp,sqrt
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from scipy.integrate import quad
from scipy.special import expit,ndtr,roots_hermitenorm
from scipy.optimize import minimize_scalar
ink,sea,clay,lilac='#152D42','#006B69','#B44B2F','#63438D'
mpl.rcParams.update({'font.size':10,'axes.labelsize':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#b0bcc3','text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,'pdf.fonttype':42})
def save(fig,name):
    fig.savefig(name+'.pdf',bbox_inches='tight',pad_inches=.07,metadata={'CreationDate':None,'ModDate':None})
    plt.close(fig)
def title(ax,s):
    ax.set_title(s,loc='left',pad=11,fontsize=11,weight='bold')
def axes():
    fig,(a,b)=plt.subplots(1,2,figsize=(8.1,3.02),gridspec_kw={'wspace':.36})
    return fig,a,b

from scipy.optimize import brentq, linprog
from scipy.interpolate import lagrange
from itertools import product
from numpy import sin, cos
def bit(t):return sin(t)**2
def miss(t):return bit(t+pi/12)
def pivot(beta):return .5*np.arctan2(beta*.5,1-beta*sqrt(3)/2)
B=pi/3
def balance(beta):
    t=pivot(beta)
    return bit(B)-beta*miss(B)-beta*miss(t)+bit(t)
beta=brentq(balance,0,bit(B)/miss(B))
t0=pivot(beta);delta=bit(B)-beta*miss(B)
print('beta, angle, exact single miss discrepancy',beta,t0,delta)
assert abs(delta-.109036263397)<1e-11
# Independent two-point programme. Keep route flag but allow arbitrary processing of flag and bit.
# Outputs are collapsed to bit for the diagonal problem. The first label carries no further information.
for gap in (1.e-3,1.e-5,1.e-7):
    A=[];b=[]
    for t in [t0,B-gap]:
        a=.5*np.array([1-bit(t),bit(t),1-miss(t),miss(t)])
        for sign in [-1,1]:
            A.append([*list(sign*a),-1]);b.append(sign*bit(t))
    opt=linprog([0]*4+[1],A_ub=A,b_ub=b,bounds=(0,1))
    assert opt.success and abs(opt.fun-.5*delta)<gap
    print('gap, diagonal LP, limit',gap,opt.fun,.5*delta)
# Orthogonal block construction
def block_a(n):
    z=(1+1/n)/(sqrt(n)*sqrt(1+2/n**2+1/n**3))
    return z*z/(1+z*z)
for n in [2,5,10,100,400]:
    v=np.eye(n)+np.ones((n,n))/n**2
    v/=np.linalg.norm(v,axis=1)[:,None];u=np.ones(n)/sqrt(n)
    a=block_a(n);X=np.c_[np.full(n+1,sqrt(a)),sqrt(1-a)*np.vstack([u,v])]
    y=X[:,1:]@u
    Y=np.c_[y,X[:,1:]+(sqrt(a)-y)[:,None]*u]
    err=np.max(np.abs(X@X.T-Y@Y.T))
    err2=np.max(np.abs((X[1:]**2).mean(axis=0)-X[0]**2))
    print('N, a, gram and mixture errors',n,a,err,err2)
    assert err<2.e-13 and err2<2.e-13 and np.min(Y)>0
# Four instruments on a one-dimensional analytic curve
x=np.arange(4)
P=[lagrange(x,(x>=j).astype(float)) for j in range(1,4)]
clock=lambda t:t-sin(2*pi*t)/(2*pi)
t=np.linspace(0,3,30001);r=.30;epsilon=.12
assert max(abs(sum(p(t) for p in P)-t))<1.e-12
speeds=[epsilon*np.abs(p.deriv()(clock(t))*(1-cos(2*pi*t))) for p in P]
print('phase and auxiliary speeds',2*pi*r,*[a.max() for a in speeds])
assert max(s.max() for s in speeds)<2*pi*r
f,l,h=axes()
l.plot(t,2*pi*r*np.ones_like(t),color=ink,label='Phase')
for i,c in enumerate((sea,clay,lilac)):
    l.plot(t,speeds[i],color=c,ls=['-','--','-.'][i],label='Probe '+str(i+1))
l.set(xlabel='Clock parameter',ylabel='Local speed')
l.legend(frameon=False,ncol=2,loc='center',fontsize=8)
title(l,'The local winner never changes')
t=np.linspace(.0001,1,1000)
z=np.array([2*r*sin(pi*t)]+[2*sin(epsilon*p(clock(t))/2) for p in P])**2
for i,c in enumerate((ink,sea,clay,lilac)):
    h.plot(t,z[i]/z.max(axis=0),color=c,ls=['-','-','--','-.'][i])
h.set(xlabel='Separation from zero',ylabel='Squared chord ratio')
title(h,'One turn reverses the ranking')
save(f,'phase')
f,l,h=axes()
t=np.linspace(0,B,501)
l.plot(t,bit(t),color=sea,lw=2,label='Correctly routed')
l.plot(t,miss(t),color=clay,lw=2,label='Other port')
l.plot(t,beta*miss(t),color=ink,lw=1.5,ls='--',label='Processed miss')
l.set(xlabel='Angle (radians)',ylabel='Chance of one')
l.legend(frameon=False,fontsize=8)
title(l,'Two laws with equal chords')
h.plot(t,bit(t)-beta*miss(t),color=lilac,lw=2)
for d in [delta,-delta]:h.axhline(d,ls='--',color=clay,lw=1)
h.scatter([t0,B],[-delta,delta],color=clay,zorder=4,s=25)
h.axhline(0,color=ink,lw=.7)
h.set(xlabel='Angle (radians)',ylabel='Signed difference')
title(h,'The optimal errors balance')
save(f,'front')
def efficiency(m,E,c,k):
    values=[j*(-np.expm1(c-E/j)) for j in range(1,k+1) if E>j*c]
    return max(values)/(m*(-np.expm1(c-E))),1+np.argmax(values)
def array2(z,E,c,k):
    x,y=sorted(np.abs(z)**2,reverse=True)
    best=x*(-np.expm1(c-E))
    if k==2 and E>2*c and y>1.e-14:
        z1=np.clip((E-2*c+np.log(x/y))/2,0,E-2*c)
        best=max(best,x*(-np.expm1(-z1))+y*(-np.expm1(z1-E+2*c)))
    return sqrt(best)/2
for c in [0,.25,.5,1.,2.]:
    print('cost, optimum squared ratio, exposures',c,*efficiency(8,6,c,8))
# Check against a direct fine allocation mesh at fixed cost.
for x0 in np.linspace(0,pi/2,41):
    z=np.array([cos(x0),sin(x0)])
    e=np.linspace(0,5,5001)
    mesh=max((1-exp(-e))*z[0]**2+(1-exp(e-5))*z[1]**2)
    assert abs(4*array2(z,6,.5,2)**2-max(mesh,(1-exp(-5.5))*max(z**2)))<2.e-7
f,l,h=axes()
c=np.linspace(0,3,401)
for k,col in [(8,lilac),(4,sea),(2,clay),(1,ink)]:
    l.plot(c,[efficiency(8,6,d,k)[0] for d in c],label='k = '+str(k),color=col)
l.legend(fontsize=8,frameon=False,ncol=2)
l.set(xlabel='Charge per exposure',ylabel='Squared guarantee')
title(l,'Deadlines and an eight-port array')
angle=np.linspace(0,2*pi,701)
for k,col in [(1,clay),(2,sea)]:
    vec=np.array([cos(angle),sin(angle)])
    x,y=vec/np.array([array2(z,6,.5,k) for z in vec.T])
    h.plot(x,y,c=col,label='k = '+str(k),lw=1.8)
h.set_aspect('equal')
h.legend(fontsize=8,frameon=False,loc='center')
h.set(xlabel='First direction',ylabel='Second direction')
title(h,'Two ports, charge 0.5, budget 6')
save(f,'array')
f,l,h=axes()
for p in [1,2,4]:
    q=np.arange(p,49)
    l.plot(q,1-p/q,color=[sea,clay,lilac][[1,2,4].index(p)],lw=2,label='p = '+str(p))
l.set(xlabel='Target width q',ylabel='Supremal error',ylim=(0,1.02))
l.legend(frameon=False,fontsize=8);title(l,'Identical chords at every width')
ns=np.geomspace(2,1e6,500)
for k,col in [(5,sea),(20,clay),(100,lilac)]:
    h.semilogx(ns,np.maximum(0,(1-block_a(ns))**k-1/k),lw=2,c=col,label='K = '+str(k))
h.set(xlabel='Alternatives N per ordinary block',ylabel='Fraction certified',ylim=(0,1.02))
h.legend(frameon=False,fontsize=8);title(h,'Approaching the upper bound')
save(f,'width')

