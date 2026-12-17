import csv,gzip
import numpy as np
from scipy import sparse
from scipy.io import mmwrite

def csvwrite(path, header, rows):
    with open(path, 'w', newline='', encoding='utf-8') as f:
        w=csv.writer(f); w.writerow(header); w.writerows(rows)

def matrixwrite(path, X):
    with gzip.open(path, 'wb') as f: mmwrite(f, sparse.coo_matrix(X), precision=16)

def normalized(X):
    X=sparse.csr_matrix(X,dtype=float)
    norm=np.sqrt(np.asarray(X.multiply(X).sum(axis=1)).ravel())
    if np.any(norm==0): raise ValueError('Zero feature vector remains')
    return sparse.diags(1/norm)@X

def prim(F, H=None):
    """Exact dense-graph Prim, O(n) distance storage. Zero-distance edges retained.
    Row cost=2*(no observed citation)+1-cosine; column cost=1-cosine.
    Ties resolved by retained original index, never by labels.
    """
    F=sparse.csr_matrix(F); n=F.shape[0]
    used=np.zeros(n,bool); best=np.full(n,np.inf); par=np.full(n,-1,int)
    best[0]=0; edges=[]
    for t in range(n):
        v=int(np.argmin(np.where(used,np.inf,best)))
        if t: edges.append((par[v],v,float(best[v])))
        used[v]=True
        sim=(F@F.getrow(v).T).toarray().ravel()
        d=1-np.clip(sim,0,1)
        if H is not None:
            d+=2; d[H.indices[H.indptr[v]:H.indptr[v+1]]]-=2
        improve=(~used)&(d<best)
        best[improve]=d[improve]; par[improve]=v
        if (t+1)%2000==0: print('  tree',t+1,'/',n,flush=True)
    return edges

def orient(edges,n):
    adj=[[] for _ in range(n)]
    for a,b,_ in edges: adj[a].append(b); adj[b].append(a)
    # Tree center by simultaneous leaf stripping; fixed index breaks a two-center tie.
    degree=np.array([len(v) for v in adj]); left=n; leaves=list(np.flatnonzero(degree<=1))
    while left>2:
        left-=len(leaves); nxt=[]
        for v in leaves:
            degree[v]=0
            for u in adj[v]:
                if degree[u]>0:
                    degree[u]-=1
                    if degree[u]==1: nxt.append(u)
        leaves=nxt
    root=min(leaves); order=[root]; parent=np.full(n,-1,int); parent[root]=root
    for v in order:
        for u in sorted(adj[v]):
            if parent[u]<0: parent[u]=v; order.append(u)
    assert len(order)==n and len(edges)==n-1
    return root,[(int(parent[v]),int(v)) for v in order[1:]]

