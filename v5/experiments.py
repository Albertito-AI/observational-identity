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
from itertools import product,combinations
from scipy.optimize import linprog
import qcheck

def catalog(n,m,gamma):
    worlds=list(product(range(n),repeat=2))
    def table(add):
        graphs=np.array([[(sum(c[i]*x**i for i in range(m))+add*x**m)%n for x in range(n)] for c in product(range(n),repeat=m)])
        return np.array([(graphs[:,x]==y)*(1-gamma)/n**(m-1)+gamma/n**m for x,y in worlds])
    return table(0),table(1)

def lp(P,Q):
    w,s=P.shape;l=Q.shape[1]
    nz=s*l+w*l+1
    eq=np.zeros((s,nz));eq[:,:s*l]=np.kron(np.eye(s),np.ones(l))
    a=np.zeros((w*l+w,nz));a[:w*l,:s*l]=np.kron(P,np.eye(l))
    a[:w*l,s*l:-1]=-np.eye(w*l)
    a[w*l:,s*l:-1]=np.kron(np.eye(w),np.ones(l));a[w*l:,-1]=-1
    r=linprog(np.eye(1,nz,nz-1)[0],A_ub=a,b_ub=np.r_[Q.ravel(),np.zeros(w)],A_eq=eq,b_eq=np.ones(s),method='highs')
    assert r.success
    K=r.x[:s*l].reshape(s,l)
    assert abs(.5*abs(P@K-Q).sum(axis=1).max()-r.fun)<1e-8
    return r.fun
P,Q=catalog(3,2,.25)
for i,j in combinations(range(9),2):
    # Order the equal two-row signatures to exhibit an actual bijection.
    left=sorted(range(9), key=lambda a:(P[i,a],P[j,a]))
    right=sorted(range(9), key=lambda b:(Q[i,b],Q[j,b]))
    permutation=np.empty(9,dtype=int)
    permutation[left]=right
    assert len(set(permutation))==9
    np.testing.assert_array_equal(P[[i,j]], Q[[i,j]][:,permutation])
print("36/36 pairs have identical row signatures up to a common permutation.")
for n,m,g in [(3,2,.25),(3,2,0),(5,2,.1)]:
    X,Y=catalog(n,m,g)
    for V,Z in [(X,Y),(Y,X)]:
        err=lp(V,Z);assert abs(err-(1-g)*(1-m/n))<1e-8
        print(f"N={n} m={m} gamma={g:.2f} optimal error {err:.10f}")
src=np.c_[Q/4,P/4,P/4,P/4]
e=lp(src,Q);assert abs(e-3/16)<1e-8
print("Routed, p=1 q=4 full input addresses, reported graph only:",round(e,9))
t=np.linspace(1,9,3201)
for D in [1,2,4,8,12]:
    w=np.sinc(t[:,None]-np.arange(1,10))**(2*D)
    assert w.sum(axis=1).max()<1+1e-11
    leakage=(w.sum(axis=1)-w.max(axis=1)).max()
    bound=(2/pi)**(2*D-2)
    assert leakage<=bound+1e-10
    print(f"D={D:2d} max sampled weight outside nearest {leakage:.9g} bound {bound:.9g}")

fig=plt.figure(figsize=(8.25,2.9))
a=fig.add_axes([0,.02,.41,.96],projection='3d')
pts=np.array([[0.,0.,1.]]+[[sqrt(8)/3*np.cos(i*2*pi/3),sqrt(8)/3*np.sin(i*2*pi/3),-1/3] for i in range(3)])
assert np.allclose(pts@pts.T,np.eye(4)*4/3-1/3)
for i,j in combinations(range(4),2):a.plot(*pts[[i,j]].T,c=ink,lw=1.6)
x,z=np.meshgrid([-1.05,1.05],[-.66,1.12]);a.plot_surface(x,x*0,z,color=lilac,alpha=.14)
a.scatter(*pts.T,s=72,c=[ink,ink,clay,lilac],depthshade=False)
a.set_axis_off();a.set_box_aspect((1,1,1));a.view_init(18,-34)
b=fig.add_axes([.55,.2,.42,.64])
p=np.arange(1,5)
b.bar(p,(1-p/4)*.75/3,color=[lilac,lilac,lilac,ink],width=.55)
b.set(xticks=p,xlabel='Available command words',yticks=[0,.0625,.125,.1875],yticklabels=['0','1/16','1/8','3/16'])
title(b,'Trace error for a noisy qubit')
save(fig,'front')
fig,a,b=axes()
x=np.arange(7);y=(2*x+1)%7;z=(y+(x-1)*(x-4))%7
for ax,yy,label,col in [(a,y,'First catalogue',sea),(b,z,'Second catalogue',lilac)]:
    ax.scatter(x,yy,color=col,s=66,zorder=5);ax.set(xticks=x,yticks=x,xlabel='First coordinate',ylabel='Second coordinate',xlim=(-.5,6.5),ylim=(-.5,6.5))
    ax.grid(alpha=.22);title(ax,label)
    for i in [1,4]:ax.axvspan(i-.39,i+.39,color='#f5dfc3',alpha=.7)
assert np.array_equal(x[y==z],[1,4])
save(fig,'curves')
fig,a,b=axes()
t=np.linspace(2.45,4.55,500)
for ax,D in [(a,1),(b,9)]:
    for i,c in [(3,lilac),(4,sea)]:ax.plot(t,np.sinc(t-i)**(2*D),color=c,lw=2)
    ax.set(xticks=[2.5,3,3.5,4,4.5],xlabel='Parameter',ylabel='Weight',ylim=(-.02,1.05))
    title(ax,'Exponent '+str(2*D))
save(fig,'windows')
fig,a,b=axes()
pr=np.array([3,5,7,11,13,17,19,23,29,31]);d=np.arange(2,32)
for p,c in [(1,lilac),(2,ink),(3,sea)]:
    a.plot(pr,(1-p/4)*.75*(1-2/pr),'o-',ms=4,c=c,label=f'p = {p}')
    b.plot(d,(1-p/4)*.75*(d-1)/(d+1),'o-',ms=3,c=c)
for ax in (a,b):ax.set(ylim=(0,.62),ylabel='Error')
a.legend(frameon=False,fontsize=8,loc='lower right');a.set_xlabel('Prime N');b.set_xlabel('Dimension d')
title(a,'Classical record');title(b,'Quantum specimen')
save(fig,'bounds')
