import os
os.environ["SOURCE_DATE_EPOCH"]="1798416000"
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import itertools
from matplotlib.patches import Circle, FancyBboxPatch
ink='#152d42'
red='#aa4325'
grey='#d2dce0'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9.0,'text.color':ink,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':ink,'xtick.color':ink,'ytick.color':ink,'axes.labelcolor':ink,'axes.titlecolor':ink,'axes.titlesize':10,'axes.titleweight':'bold','axes.titlepad':9,'pdf.fonttype':42})
def frame(w=2.58):
    f,ax=plt.subplots(1,2,figsize=(7.25,w))
    f.subplots_adjust(left=.075,right=.974,top=.835,bottom=.20,wspace=.40)
    return f,*ax
def save(f,n):
    f.savefig(n+'.pdf',bbox_inches='tight',pad_inches=.09,metadata={'CreationDate':None,'ModDate':None})
    plt.close(f)
def line(a,x,y,label,col):
    a.plot(x,y,lw=2,c=col,label=label)
    a.grid(axis='y',color=grey,alpha=.75)
from noisycheck import test_noisy
import cyclecheck
sea='#49328a'
f,a,b=frame(2.46)
a.axis('off')
a.set(xlim=(0,10),ylim=(0,6))
a.add_patch(FancyBboxPatch((4.35,2.18),4.95,2.8,boxstyle='round,pad=.22',fc='#f2eff8',ec=sea))
a.text(6.8,5.64,'Laboratory',ha='center',color=sea,weight='bold')
a.text(6.8,3.59,'Specimen + probe',ha='center',size=9)
a.plot([1.45,4.32],[3.55,3.55],c=sea,lw=1.8)
a.plot(1.18,3.55,'o',ms=16,color=sea);a.text(1.18,3.55,'R',color='white',ha='center',va='center')
a.text(1.2,2.4,'Retained',ha='center',size=8)
a.annotate('',xy=(1.14,.83),xytext=(6.8,1.92),arrowprops=dict(arrowstyle='->',connectionstyle='angle,angleA=-90,angleB=0',color=red,lw=1.65))
a.text(4,.09,'Classical answer',color=red,ha='center')
k=np.arange(1,5)
b.plot(k,.75*(k-1)/(k+1),'o-',lw=1.7,ms=6,color=sea)
b.set(xticks=k,yticks=[0,.25,.375,.45],yticklabels=['0','1/4','3/8','9/20'],xlabel='Probe dimension',title='Joint trace error',ylim=(-.035,.49))
b.grid(axis='y',color=grey)
save(f,'front')
f,a,b=frame(2.18)
a.axis('off')
x=np.array([-.8,.8,0]);y=np.array([0,0,1])
for i in range(3):
    j=(i+1)%3
    a.annotate('',(x[j],y[j]),(x[i],y[i]),arrowprops=dict(arrowstyle='->',lw=1.8,color=sea,shrinkA=11,shrinkB=11))
    a.plot(x[i],y[i],'o',ms=18,color=ink);a.text(x[i],y[i],str(i+1),ha='center',va='center',color='white')
a.text(0,.33,r'$\theta=\pi/3$',ha='center',color=red,size=12)
a.set(xlim=(-1.03,1.03),ylim=(-.19,1.19))
n=np.arange(1,10)
b.bar(n,np.where(n%3,np.sqrt(3)/2,0),color=sea)
b.scatter([3,6,9],[0]*3,c=red,zorder=4)
b.set(xticks=n,xlabel='Copies per side',ylabel='Phase factor',ylim=(-.04,1.02))
save(f,'cycle')
f,a,b=frame(2.34)
n=np.arange(1,13)
for d,c in [(2,sea),(4,red)]:
    line(a,n,1-np.prod([(n+j)/(2*n+j) for j in range(1,d)],axis=0),f'd = {d}',c)
a.set(title='All pure states',xlabel='Copies per side',ylim=(.25,.95))
a.legend(loc='center right',frameon=False)
v=.4**(2*n)*np.where(n%3,np.sqrt(3)/2,0)
b.semilogy(n[v>0],v[v>0],'o',ms=5,color=sea)
b.scatter(n[v==0],[1e-11]*4,marker='x',c=red)
b.set(title='Three fixed states',xlabel='Copies per side',yticks=[1e-11,1e-8,1e-4,1],yticklabels=['zero',r'$10^{-8}$',r'$10^{-4}$','1'],ylim=(4e-12,2))
for aa in [a,b]:aa.set_xticks([1,3,6,9,12])
save(f,'limits')
for d in range(2,9):
    for k in range(1,d+1):
        swap=np.eye(k*k).reshape(k,k,k,k).transpose(1,0,2,3).reshape(k*k,k*k)
        score=np.eye(d*k)/(d*k)
        score[:k*k,:k*k]=(np.eye(k*k)+swap)/(d*(k+1))
        assert abs(np.trace(score)-1)<1e-12 and abs(np.linalg.eigvalsh(score)[-1]-2/(d*(k+1)))<1e-12
        for shift in range(k):
            for phase in range(k):
                u=np.roll(np.diag(np.exp(2j*np.pi*np.arange(k)*phase/k)),shift,axis=0)
                state=np.arange(1,k+1)*(1+.1j*np.arange(k));state=state/np.linalg.norm(state)
                out=np.einsum('ij,i,jr->r',u.conj(),state,np.eye(k))/k
                assert np.allclose(u@out,state/k)
print('35 dimension pairs tested for the score operator and all Bell corrections.')
test_noisy()
