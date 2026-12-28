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


def rule(n):
    z,w=roots_hermitenorm(n)
    return z,w/np.sqrt(2*pi)
def alloc(C,x):
    lo,hi=np.minimum(0,2*x),np.maximum(0,2*x)
    for i in range(53):
        u=(lo+hi)/2; m=u+C*np.tanh(u/2)<2*x
        lo=np.where(m,u,lo);hi=np.where(m,hi,u)
    return C*expit((lo+hi)/2)
def risk(a,b,nodes):
    z,w=nodes
    C=2-b
    x=2*a*(a*b+np.sqrt(b)*z)
    return w@ndtr(-np.sqrt(alloc(C,x)))
def opt(a,nodes):
    if a<=1:return 0.,ndtr(-1.)
    r=minimize_scalar(lambda b:risk(a,b,nodes),bounds=(0,2),method='bounded',options={'xatol':1e-11})
    return r.x,r.fun
base=ndtr(-1.)
for n in (80,160,320):
    print('Quadrature',n)
    nodes=rule(n)
    for a in [1,1.001,1.01,1.1,1.25,1.5,2]:
        dose,err=opt(a,nodes)
        print(f'a={a:.4f}  b={dose:.8f}  error={err:.10f}')
        if a==1.001:assert abs((base-err)/((a*a-1)**2*np.exp(-.5)/np.sqrt(2*pi)/4)-2/3)<.01
assert abs(alloc(2,np.array([0.]))[0]-1)<1e-10
f,a,b=axes()
bs=np.linspace(0,1.55,121)
for gain,col in [(.65,clay),(1.,ink),(1.5,lilac),(2,sea)]:
    a.plot(bs,[100*risk(gain,v,nodes) for v in bs],lw=1.8,c=col,label=f'{gain:g}')
    m,rr=opt(gain,nodes);a.scatter(m,rr*100,s=22,c=col,zorder=5)
a.set(xlabel='Energy spent on the pilot',ylabel='Sign error (%)',ylim=(10,33))
a.legend(title='Pilot gain',ncol=2,frameon=False,fontsize=8,title_fontsize=9)
title(a,'01   Stop before the signal fades')
qs=np.linspace(.001,.999,200)
for C,col in [(.1,clay),(1,sea),(2,lilac)]:
    b.plot(qs,alloc(C,np.log(qs/(1-qs)))/C,c=col,label=f'{C:g}',lw=1.8)
b.legend(title='Capacity',frameon=False,fontsize=8,title_fontsize=9)
b.set(xlabel='Probability that port + is live',ylabel='Share sent to port +',xlim=(0,1),ylim=(0,1))
title(b,'02   Divide the remaining energy')
save(f,'front')
alpha,gamma=.25,.5
p=(alpha-gamma+sqrt((gamma-alpha)**2+12*gamma*alpha))/(2*gamma*alpha)
assert abs(p-4)<1e-12
fig,ax=plt.subplots(figsize=(8,3.4))
t=np.linspace(0,4,500)
for c,col,lbl in [(p,'#DEDBEF','Continue despite a negative immediate return'),(1/gamma,'#98C9C0','Positive immediate return')]:
    y=np.sqrt(c*(1-t/4));ax.fill_between(t,-y,y,color=col,label=lbl)
    for v in (1,-1):ax.plot(t,v*y,color=sea if c==2 else lilac,lw=1.6)
ax.text(2.9,1.64,'Stop',color=ink)
ax.set(xlim=(0,4),ylim=(-2.15,2.15),ylabel='Rescaled innovation',xlabel='Rescaled dose')
ax.legend(loc='upper center',bbox_to_anchor=(.5,-.23),ncol=2,frameon=False,fontsize=9)
save(fig,'boundary')
# Two sample limiting gain by conditioning on first observation.
def two(h):
    val=1-alpha*h-gamma*h*nodes[0]**2
    return h-(alpha+gamma)*h**2/2+nodes[1]@(np.maximum(0,val)**2/(2*(alpha+gamma)))
best=minimize_scalar(lambda h:-two(h),method='bounded',bounds=(0,4))
print('Two-pilot asymptotic check',best.x,-best.fun)
assert 2/3 < -best.fun < 1

