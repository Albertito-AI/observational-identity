"""Finite tests and figures for the delivery and budget laws. Run in this directory."""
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

from functools import lru_cache
from scipy.special import gammaln,erf
import seqcheck,jittercheck,statecheck

def D(d,n):
    return m.comb(n+d-1,n)

@lru_cache(None)
def symmetric(d,n):
    words=list(product(range(d),repeat=n))
    labels=[tuple(w.count(i) for i in range(d)) for w in words]
    keys=sorted(set(labels))
    table=np.array([[float(a==b) for b in keys] for a in labels])
    assert table.shape==(d**n,D(d,n))
    return table/np.sqrt(np.sum(table,axis=0))

def power(psi,n):
    v=np.ones(1)
    for _ in range(n):v=np.kron(v,psi)
    return v
def isometry(d,r,b):
    # Output order is retained symmetric register, then emitted strings.
    T=symmetric(d,r+b).T@np.kron(symmetric(d,r),np.eye(d**b))
    return T.reshape(D(d,r+b),D(d,r),d**b).transpose(0,2,1).reshape(-1,D(d,r))*np.sqrt(D(d,r)/D(d,r+b))

def test_sequence(psi,calendar):
    # Track the entire density matrix including all failed branches.
    # Across a cut the register precedes all previous outputs.
    d=len(psi);s=1.;old=1;t=0
    memory=np.ones((1,1),complex);goal=np.ones(1)
    for a,b in calendar:
        r=t+a
        reduced=symmetric(d,r).T@np.kron(symmetric(d,t),power(psi,a)[:,None])
        A=np.kron(reduced,np.eye(old))
        corr=A@memory@A.conj().T
        bad=np.trace(memory.reshape(D(d,t),old,D(d,t),old),axis1=0,axis2=2)
        bad=bad-np.trace(corr.reshape(D(d,r),old,D(d,r),old),axis1=0,axis2=2)
        sigma=corr+np.kron(np.eye(D(d,r))/D(d,r),bad)
        W=isometry(d,r,b)
        assert np.max(abs(W.conj().T@W-np.eye(D(d,r))))<3e-13
        W=np.kron(W,np.eye(old))
        memory=W@sigma@W.conj().T
        goal=np.kron(power(psi.conj(),b),goal)
        old*=d**b;t=r+b;s*=D(d,r)/D(d,t)
        joint=memory.reshape(D(d,t),old,D(d,t),old)
        out=np.trace(joint,axis1=0,axis2=2)
        target=np.outer(goal,goal.conj())
        err=.5*sum(abs(np.linalg.eigvalsh(out-target)))
        assert abs(err-(1-s))<3e-12
        assert np.max(abs(out@goal-s*goal))<3e-12
        conditional=np.einsum('i,aibj,j->ab',goal.conj(),joint,goal)
        want=symmetric(d,t).T@power(psi,t)
        assert np.max(abs(conditional-s*np.outer(want,want.conj())))<3e-12
def check_quantum():
    rng=np.random.default_rng(4269)
    cases=0
    for d in (2,3):
        calendars=[[(1,1)]*2,[(0,1),(1,1)],[(2,0),(0,2)],[(1,0),(0,1),(1,1)],[(0,0),(1,2)]]
        if d==2:calendars.extend([[(1,1)]*3,[(1,1),(1,0),(0,2)],[(1,2),(0,1)]])
        for j in range(10):
            psi=rng.normal(size=d)+1j*rng.normal(size=d)
            for c in calendars:
                test_sequence(psi/np.linalg.norm(psi),c)
                cases+=len(c)
    print('Quantum deliveries:',cases,'prefixes from explicit joint density matrices')
    for d in (2,3):
        for t in (1,2):
            for b in (t,t+1):
                W=isometry(d,t,b).reshape(D(d,t+b),d**b,D(d,t))
                op=np.einsum('aix,ajy->ijxy',W,W.conj()).reshape(d**(2*b),-1)
                assert np.linalg.matrix_rank(op)==D(d,t)**2
    print('Eight symmetric subspace channel ranks reached the compulsory bound.')
    for d in range(2,12):
        for n in [1,2,5,20,200,2000]:
            logp=sum(m.log(i*2/(i*2+d-1)) for i in range(1,n+1))
            assert abs(logp-(gammaln(1+(d-1)/2)+gammaln(n+1)-gammaln(n+1+(d-1)/2)))<1e-10
    print('60 checks of the product against the gamma ratio.')

def figures():
    fig,ax=plt.subplots(figsize=(8.5,1.95))
    ax.set_xlim(-1.65,4.7);ax.set_ylim(-.46,2.84);ax.axis('off')
    for j in range(4):
        ax.text(j+.56,2.55,'Day '+str(j+1),ha='center',fontsize=10)
        ax.plot([j+.56]*2,[-.28,2.25],color='#c5d0df',lw=1,zorder=0)
        for k,color in [(2,navy),(0,red)]:ax.scatter(j+.56,k,s=155,c=color,zorder=3,edgecolors='white')
        ax.scatter(3.26+.20*j,1,s=142,c=teal,edgecolors='white',zorder=4)
    for r,caption,col in [(2,'Arrivals',navy),(1,'One release',teal),(0,'Daily release',red)]:
        ax.text(-1.6,r,caption,color=col,weight='bold',va='center',fontsize=11)
    ax.annotate('',xy=(3.15,1),xytext=(.38,1),arrowprops={'arrowstyle':'->','lw':1.4,'color':teal})
    ax.text(1.68,1.1,'wait',ha='center',fontsize=9,color=teal)
    ax.text(4.65,1,'5 / 9',ha='right',va='center',color=teal,weight='bold')
    ax.text(4.65,0,'128 / 315',ha='right',va='center',color=red,weight='bold')
    ax.text(4.65,2.55,'Pass all',ha='right',fontsize=10)
    save(fig,'front')
    fig,ax=plt.subplots(figsize=(7.6,2.52))
    x=np.arange(1,36)
    for vals,col,s in [((x+1)/(2*x+1),teal,'One release'),(np.cumprod(2*x/(2*x+1)),navy,'Daily, growing memory'),((2/3)**x,red,'Daily, no register')]:
        ax.plot(x,vals,label=s,lw=2.2,color=col)
    ax.legend(ncol=3,frameon=False,fontsize=9,loc='upper center',bbox_to_anchor=(.5,1.17))
    ax.set(xlabel='Number of qubits',ylabel='Joint pass probability',ylim=(-.025,.71),xlim=(1,35))
    save(fig,'calendar')
    fig,(l,r)=plt.subplots(1,2,figsize=(8.4,2.52))
    fig.subplots_adjust(wspace=.37)
    a=np.linspace(0,2,201)
    l.plot(a,np.tanh([seqcheck.size(t) for t in a]),color=teal,lw=2,label='Mean')
    l.plot(a,erf(np.sqrt(a/2)),color=navy,lw=2,label='Hard limit')
    l.set(xlabel='Charge  T',ylabel='Variation',ylim=(0,1));l.legend(frameon=False,fontsize=9)
    for odd,col,lab in [(1,teal,'Odd'),(0,red,'Even')]:
        x=np.array([4,6,8,12,16,24,32,64,128,256])+odd
        y=[jittercheck.one(1,int(n)) for n in x]
        r.semilogx(x,[v[0] for v in y],'.-',lw=1.5,color=col,label=lab)
        r.axhline(y[0][1],color=col,lw=1,linestyle='--')
    r.set(xlabel='Readings at unit charge',ylabel='Scaled deviation',ylim=(-.11,.2))
    r.legend(frameon=False,fontsize=9,ncol=2,loc='center')
    save(fig,'budget')
if __name__=='__main__':
    check_quantum();seqcheck.check_seq();jittercheck.main();statecheck.check_states();figures()

