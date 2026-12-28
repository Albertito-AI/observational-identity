"""Reproduce all quantitative illustrations and test finite instances of the arguments."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import math as m, numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from itertools import product
mpl.rcParams.update({'font.size':10,'axes.spines.right':False, 'axes.spines.top':False, 'font.family':'DejaVu Sans','pdf.fonttype':42,'axes.labelcolor':'#294050','text.color':'#152d42','axes.edgecolor':'#a7b9c1','xtick.color':'#455f71','ytick.color':'#455f71'})
def save(f,name):
    f.savefig(name+'.pdf',metadata={'CreationDate':None,'ModDate':None},bbox_inches='tight',pad_inches=.08)
    plt.close(f)
teal,red,navy='#00675e','#b9472b','#274f88'

import phasecheck,riskcheck
from scipy.special import gammaln
from scipy.integrate import quad
purple='#49328a'
phasecheck.run()
riskcheck.run()
def ideal(n):
 return np.exp(gammaln(1.5)+gammaln(n+1)-gammaln(n+1.5))
def score(n,M):
 return np.mean(np.cos(np.pi*(np.arange(M)+.5)/M)**(2*np.array(n).reshape(-1,1)),axis=1)
def style(a):
 a.grid(axis='y',lw=.45,alpha=.4);a.set_axisbelow(True)
def sphere(a,phi):
 t=np.linspace(0,np.pi,180)
 for i in range(6):
  x=np.sin(t)*np.cos(np.pi*i/6);y=np.sin(t)*np.sin(np.pi*i/6);z=np.cos(t)
  for s in [-1,1]:
   a.plot(s*x,.91*z+.414*s*y,color=purple if i==phi else '#8d82b6',lw=2 if i==phi else .68,alpha=1 if s==1 else .52)
 t=np.linspace(0,2*m.pi,320);a.plot(np.cos(t),np.sin(t),lw=.75,color=navy)
 a.plot(np.cos(t),.414*np.sin(t),lw=.7,color='#8393a5')
 a.scatter([np.cos(m.pi*2.5/6)],[.414*np.sin(m.pi*2.5/6)],s=40,color=red,zorder=4)
 a.axis('off');a.set_aspect('equal');a.set_title('Six possible gates',fontsize=11)
fig,(a,b)=plt.subplots(1,2,figsize=(6.6,2.36),gridspec_kw={'width_ratios':[1,1.55]},layout='constrained')
sphere(a,2)
n=np.arange(1,201);b.plot(n,ideal(n),color=navy,label='Unlimited')
for M,col in [(12,teal),(6,purple),(3,red)]:b.plot(n,score(n,M),color=col,label=f'{M} labels')
b.set_yscale('log');b.set_ylim(.0001,1);b.set_xlim(1,200);b.set_xlabel('Number of deadlines');b.set_title('Probability of passing every test',fontsize=11);b.legend(ncol=2,frameon=False,fontsize=8,loc='lower left');style(b);save(fig,'front')
def av(M):
 return quad(lambda a:quad(lambda z:-m.log1p(-(1-z*z)*m.sin(a*m.pi/(2*M))**2),0,1)[0],0,1)[0]
for M in [2,3,4,6,8,16,32,64,128]:
 print('M, scaled integrated and fixed log losses',M,round(M*M*av(M),9),round(-2*M*M*m.log(m.cos(m.pi/(2*M))),9))
assert abs(128**2*av(128)-m.pi**2/18)<1e-4
fig,(a,b)=plt.subplots(1,2,figsize=(6.6,2.48),layout='constrained')
for M,col in [(4,red),(8,purple),(24,teal)]:
 x=np.arange(1,3*M*M);a.plot(x/M**2,score(x,M)/ideal(x),label=f'M = {M}',color=col,lw=1.2)
x=np.linspace(.02,3,201);v=np.array([np.exp(-t*m.pi**2*(np.arange(-50,51)+.5)**2).sum()*2*m.sqrt(t/m.pi) for t in x])
a.plot(x,v,ls='--',color=navy,lw=1,label='Limit');a.set_ylim(0,.87);a.set_xlabel('Dates / M²');a.set_title('Fraction of ideal score',fontsize=10);a.legend(ncol=2,fontsize=7,frameon=False);style(a)
ms=np.arange(2,31)
b.plot(ms,[-2*M*M*m.log(m.cos(m.pi/(2*M))) for M in ms],color=red,label='Fixed list')
b.plot(ms,[M*M*av(M) for M in ms],color=purple,label='Rotated blocks')
b.axhline(2/m.e/m.pi,lw=1,ls='--',color=navy,label='Universal lower limit');b.set_ylim(0,3);b.set_title('Scaled rate bounds',fontsize=10);b.set_xlabel('Memory dimension M');b.legend(loc='center right',fontsize=8,frameon=False)
style(b);save(fig,'scaled')
fig,(a,b)=plt.subplots(1,2,figsize=(6.6,2.4),layout='constrained')
ks=np.arange(1,49);v=np.array([riskcheck.clock(.1,k) for k in ks])
a.semilogy(ks,v[:,3],color=red,label='Ticks alone');a.semilogy(ks,v[:,2],color=purple,label='With score boundary')
a.set_title('Probability of overspending',fontsize=10);a.set_xlabel('Required ticks');a.legend(frameon=False,fontsize=8);style(a)
b.plot(ks,v[:,0],color=purple,label='Decision variation');b.plot(ks,v[:,1],color=teal,label='Mean expenditure')
b.set_ylim(.42,.63);b.set_title('The same controllers',fontsize=10);b.set_xlabel('Required ticks');b.legend(frameon=False,fontsize=8,loc='lower right');style(b);save(fig,'ticks')
# exact path enumeration against a dynamic recurrence on nested labels
for n in range(1,16):
 for phi in np.linspace(0,m.pi,19):
  u=np.ones(1);v=np.ones(64)
  for i in range(n):
   K=2**min(6,i//2)
   a=(np.arange(K)+.5)*m.pi/K
   p=np.cos(phi-a)**2 if K>=16 else np.full(K,.5)
   u=np.repeat(u,K//len(u))*p
   v*=p[np.arange(64)*K//64]
  assert abs(u.mean()-v.mean())<1e-14
print('Nested phase lists: 285 prefix probabilities by direct and recursive averaging')

