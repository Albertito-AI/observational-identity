"""Check arbitrary nonorthogonality graph, phases, and corrected isometry."""
import numpy as np
from itertools import combinations
rng=np.random.default_rng(103773)
largest=trace_loss=ratio=0
for trial in range(150):
    N=3+trial%8
    E=[(i,j) for i,j in combinations(range(N),2) if j<3 or rng.random()<.55]
    M=len(E)
    w=np.exp(rng.uniform(-7,-.1,size=M))/(16*M)
    if trial%5==1: w[:]=1/(16*M)
    X=np.eye(N,dtype=complex)
    for e,(i,j) in enumerate(E):
        X[i,j]=w[e]*np.exp(1j*rng.uniform(-np.pi,np.pi))
        X[j,i]=np.conj(X[i,j])
    Q=X.conj()
    comps=[{v} for v in range(N)]
    F={}
    for e in np.argsort(-w):
        i,j=E[e]
        if comps[i]!=comps[j]:
            merged=comps[i]|comps[j]
            for v in merged: comps[v]=merged
            F[e]=(i,j)
    def path(u,v,prev=-1):
        if u==v:return []
        for b,(i,j) in F.items():
            if u in [i,j] and i+j-u!=prev:
                trail=path(i+j-u,v,u)
                if trail is not None:return [b]+trail
    def phase(i):
        root=min(comps[i])
        P=1
        for e in path(root,i):
            target=sum(E[e])-root
            P*=Q[root,target]/X[root,target]
            root=target
        return P
    g=np.array([phase(i) for i in range(N)])
    S=(g.conj()[:,None]*X)*g[None,:]
    W=np.zeros(M)
    H=np.zeros(M)
    cuts=np.zeros((N,M),dtype=int)
    for e,(i,j) in enumerate(E):
        b=min(path(i,j),key=lambda j:w[j])
        W[e]=w[b]
        H[e]=abs(S[i,j]/Q[i,j]-1)/2
        for l in comps[i]: cuts[l,e]=int(b in path(i,l))
    L=max(w*W*H)
    h=np.minimum(1.,L/W**2)
    z=64*M**2*L
    alpha=np.sqrt(1-z)
    Fdim=1+2*M+N
    V=np.zeros((N,Fdim))
    V[:,0]=np.sqrt(1-h.mean())
    for j in range(N):
        V[j,1+2*np.arange(M)+cuts[j]]=np.sqrt(h/M)
    Y=np.linalg.cholesky(Q).conj().T
    D=np.linalg.inv(Y.conj().T)
    T=[np.outer(Y[:,i],alpha*V[i]) for i in range(N)]
    for e,(i,j) in enumerate(E):
        c=np.conj(S[i,j]-(1-z)*Q[i,j]*np.vdot(V[i],V[j]))/alpha/np.sqrt(h[e]/M)
        T[i][:,1+2*e+cuts[j,e]]+=c*D[:,j]
    for i in range(N):
        left=1-np.linalg.norm(T[i])**2
        assert left>=-1.e-14
        T[i][:,-1-i]=Y[:,i]*np.sqrt(max(0,left))
        d=np.abs(np.linalg.eigvalsh(T[i]@T[i].conj().T-np.outer(Y[:,i],Y[:,i].conj()))).sum()/2
        assert d<=z+1.e-13
        trace_loss=max(trace_loss,d)
        ratio=max(ratio,d/z)
    actual=np.array([[np.vdot(a,b) for b in T]for a in T])
    err=np.max(np.abs(actual-S))
    assert err<1.e-13
    largest=max(largest,err)
print(trial+1,'graphs; max absolute Gram error',largest,'max trace loss',trace_loss,'max trace loss / z',ratio)
