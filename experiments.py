import os,json
os.environ.setdefault("SOURCE_DATE_EPOCH","1798416000")
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
import numpy as np
ink,sea,clay,mist='#152d42','#5b4284','#a44225','#d9e0e4'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9.2,'text.color':ink,'axes.edgecolor':mist,
 'axes.labelcolor':ink,'axes.spines.top':False,'axes.spines.right':False,'xtick.color':ink,'ytick.color':ink,
 'axes.titlesize':10,'axes.titleweight':'bold','legend.fontsize':8.25,'legend.frameon':False,'axes.titlepad':9,
 'lines.linewidth':2.1,'axes.grid':True,'grid.color':'#e0e6e9','grid.linewidth':.55,'axes.axisbelow':True})
def save(f,name):
    f.tight_layout(pad=.6,w_pad=1.8)
    f.savefig(name+'.pdf',bbox_inches='tight',pad_inches=.04)
    plt.close(f)
def title(a,t):a.set_title(t,loc='left',color=ink)
from scipy.special import ndtr, log_ndtr
from math import log, sqrt, exp, expm1
from matplotlib.patches import Rectangle
from scipy.stats import norm
rng=np.random.default_rng(749005)
f,axs=plt.subplots(1,2,figsize=(7.5,2.32))
for a,tag,sets in zip(axs,['01   Predetermined exposures','02   Selection by feedback'],[[range(8)]*4,[range(8),[0,3,5,7],[3,5],[5]]]):
    title(a,tag)
    for i,row in enumerate(sets):
        for j in range(8):
            a.add_patch(Rectangle((j+.055,3-i+.055),.89,.89,lw=.8,ec='white',fc=(sea if j in row else '#e1e6eb')))
            if j==5:a.scatter(j+.5,3.5-i,s=21,c='#ffd387',edgecolors='none')
    a.set(xlim=(0,8),ylim=(0,4.2),yticks=[],xticks=np.arange(8)+.5,xticklabels=range(1,9))
    a.grid(False);a.tick_params(length=0);a.spines[:].set_visible(False)
    a.set_xlabel('Hidden position 6   /   Timesteps downwards',fontsize=8.4)
save(f,'branches')
f,(a,b)=plt.subplots(1,2,figsize=(7.55,2.43))
s=np.linspace(0,1,3001);d=np.max([s,2-2*s],axis=0).min()
assert abs(d-2/3)<1e-12
a.plot(s,2-2*s,color=sea);a.add_patch(Rectangle((0,0),d,d,color=sea,alpha=.14))
a.scatter([0,d],[0,d],color=[ink,clay],s=32,zorder=5)
a.annotate('touching point',(d,d),(.16,1.47),arrowprops=dict(arrowstyle='->',color=clay),color=clay)
a.set(xlabel='Channel 1',ylabel='Channel 2',xlim=(-.05,1.05),ylim=(-.1,2.1))
title(a,'01   The smallest square')
x=np.linspace(-3.5,5.5,901)
for mu,c,sel in [(0,sea,x>=1),(2,clay,x<=1)]:
    y=norm.pdf(x-mu);b.plot(x,y,c=c);b.fill_between(x,0,y,where=sel,color=c,alpha=.65)
b.axvline(1,c=ink,ls=':',lw=1);b.set(xlabel='Weighted reading',yticks=[0,.2,.4])
title(b,'02   Decision threshold at 1')
save(f,'convex')
print('Convex risk',ndtr(-sqrt(9)*d/2))
# Equality B=2 log 2. m is the largest integer with m^4 <= k (2^k-m)^4.
def boundary(k):
    N=1<<k
    lo,hi=0,N
    while hi-lo>1:
        i=(lo+hi)//2
        if i**4<=k*(N-i)**4:lo=i
        else:hi=i
    m=lo; frac=m/N
    a=sqrt(2*k*log(2));mu=a/sqrt(frac);t=(a+mu)/2
    if k<500:lognone=m*log_ndtr(t)
    else:
        # At these k the next term m*tail^2 is vanishingly small.
        lognone=-exp(log(m)+log_ndtr(-t))
    e0=-expm1(lognone)
    e1=(1-frac)*exp(lognone)+frac*ndtr(t-mu)*exp(lognone-log_ndtr(t))
    if k<20:
        assert abs(e0-(1-ndtr(t)**m))<2e-10
        assert abs(e1-((1-frac)*ndtr(t)**m+frac*ndtr(t-mu)*ndtr(t)**(m-1)))<2e-10
    return [frac,e0,e1]
print('k   retained probability   false alarm   miss')
for k in (4,8,16,64,256,1024,4096): print(k,*[f'{s:.10g}' for s in boundary(k)])
ks=np.unique(np.geomspace(4,4096,120).astype(int))
frac,e0,e1=np.array([boundary(int(k)) for k in ks]).T
f,(a,b)=plt.subplots(1,2,figsize=(7.55,2.44))
a.plot(ks,frac,color=sea);a.set_ylim(.48,1)
title(a,'01   Chance of sampling the mark')
for ys,c,l in [(e0,sea,'False alarm'),(e1,clay,'Miss')]:b.plot(ks,ys,c=c,label=l)
b.set_yscale('log');b.legend(loc='lower left');title(b,'02   Error at the critical allowance')
for ax in a,b:
    ax.set_xscale('log',base=2);ax.set_xlabel('Row number');ax.set_xticks([4,32,256,1024,4096],labels=['4','32','256','1,024','4,096'])
save(f,'threshold')
# Validate feedback using fresh scores at each stage and track actual precision.
def trial(present,k=6,s=1,n=20000):
    N=2**k;h2=k*N
    alive=np.ones(n,bool) if present else np.zeros(n,bool); cost=0.
    for j in range(k+1):
        m=N>>j;b=8*(s+j)*log(2)/h2;cost+=m*b
        y=rng.normal(size=(n,m));y[:,0]+=alive*sqrt(b*h2)
        if j<k:alive &= (y[:,1:]>y[:,0,None]).sum(axis=1)<m//2
        else:failure=((y[:,0]>sqrt(b*h2)/2)!=present).mean()
    assert cost<=16*(s+1)*log(2)/k
    return cost,failure
print('Feedback control, trials per state 20000, (budget, empirical error), blank and marked',trial(False),trial(True))
# A two-step adaptive Gaussian rotation, checking marginal means, variance and innovation.
for sign in [-1,1]:
    n=120000; r=np.ones(n)*5.; res=rng.normal(size=n)+sign*np.sqrt(r)/2; errors=[]
    for i in range(2):
        delta=np.ones(n) if i==0 else np.where(y>0,-2.,.25)
        a=delta/np.sqrt(r);c=np.sqrt(1-a*a);z=rng.normal(size=n)
        y,res=a*res+c*z,c*res-a*z;r-=delta*delta;errors.append(y-sign*delta/2)
    err=np.asarray(errors);check=max(abs(err.mean(axis=1)).max(),abs(np.cov(err)-np.eye(2)).max())
    print('Rotation diagnostic',sign,check);assert check<.021

