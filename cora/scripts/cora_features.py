#!/usr/bin/env python3
"""Prepare the document–term matrix, graph features, and trees used in the Cora study."""
import hashlib, json
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.io import loadmat
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import svds
from tree_utils import csvwrite, matrixwrite, normalized, prim, orient

ROOT = Path(__file__).resolve().parents[1]

def checksum_files(out):
    files=sorted(p for p in out.iterdir() if p.is_file() and p.name!='checksums.csv')
    csvwrite(out/'checksums.csv',['file','md5'],[(p.name,hashlib.md5(p.read_bytes()).hexdigest()) for p in files])

def spectral(X, seed, rank=30):
    rank=min(rank,min(X.shape)-1)
    u,s,vt=svds(X,k=rank,which='LM',random_state=seed)
    ix=np.argsort(s)[::-1];u=u[:,ix];s=s[ix];v=vt[ix,:].T
    for k in range(rank):
        if u[np.argmax(np.abs(u[:,k])),k]<0: u[:,k]*=-1;v[:,k]*=-1
    residual=max(np.linalg.norm(X@v-u*s)/max(np.linalg.norm(u*s),1e-30),
                 np.linalg.norm(X.T@u-v*s)/max(np.linalg.norm(v*s),1e-30))
    return u,s,v,float(residual)

def prepare_cora(output):
    name='Cora';key='cora';seed=20261110;raw=ROOT/'raw'/(key+'.mat')
    manifest={v['dataset']:v for v in json.loads((ROOT/'raw/manifest.json').read_text())}
    digest=hashlib.sha256(raw.read_bytes()).hexdigest()
    if digest!=manifest[key]['sha256']:raise ValueError('Raw checksum mismatch: '+name)
    a=loadmat(raw);X=sparse.csr_matrix(a['fea'],dtype=float);X.eliminate_zeros()
    if not np.all(np.isin(X.data,[0,1])):raise ValueError('Expected binary observations')
    A=sparse.csr_matrix(a['W']);A=A.maximum(A.T);A.setdiag(0);A.eliminate_zeros();A.data[:]=1
    original_shape=X.shape
    rows=np.flatnonzero(np.asarray(X.sum(axis=1)).ravel()>0)
    X=X[rows].tocsr();A=A[rows][:,rows].tocsr()
    df=np.asarray((X>0).sum(axis=0)).ravel();cols1=np.flatnonzero(df>=1)
    X1=X[:,cols1].tocsr();df1=df[cols1]
    F1=normalized(X1@sparse.diags(np.log((len(rows)+1)/(df1+1))+1)).tocsr()
    print(name,': building frozen min_df=1 row tree',flush=True)
    root,edges=orient(prim(F1,A),len(rows))
    nc,_=connected_components(A,directed=False)
    row_edge_table=[(u+1,v+1,float(F1.getrow(u).multiply(F1.getrow(v)).sum()),int(A[u,v]>0),int(A[u,v]==0)) for u,v in edges]
    deg=np.asarray(A.sum(axis=1)).ravel();inv=np.divide(1,deg,out=np.zeros_like(deg,dtype=float),where=deg>0)
    P=sparse.diags(inv)@A
    u1,s1,v1,res1=spectral(X1,seed)
    # All structural decisions above and below use only X and A, not gnd.
    labels=np.asarray(a['gnd']).ravel()[rows].astype(int)
    threshold = 1
    cols=np.flatnonzero(df>=threshold);Y=X[:,cols].tocsr()
    if np.any(np.asarray(Y.sum(axis=1)).ravel()==0):
        raise ValueError('Cleaning creates zero documents; fixed-node protocol refuses silent row deletion.')
    F=normalized(Y@sparse.diags(np.log((len(rows)+1)/(df[cols]+1))+1)).tocsr()
    V=normalized(F.T).tocsr()
    cr,ce=orient(prim(V),len(cols))
    H=(Y+P@Y).tocsr()  # own attributes + mean neighbors; isolated rows retain Y
    u,s,v,res=u1,s1,v1,res1
    out=output/name/('df_'+str(threshold));out.mkdir(parents=True,exist_ok=True)
    matrixwrite(out/'Y.mtx.gz',Y);matrixwrite(out/'tree_features.mtx.gz',F)
    matrixwrite(out/'graph_smooth_features.mtx.gz',H)
    matrixwrite(out/'adjacency.mtx.gz',A)
    csvwrite(out/'rows.csv',['index','original_index','reference_label'],zip(range(1,len(rows)+1),rows+1,labels))
    csvwrite(out/'columns.csv',['index','original_index','feature_id','document_frequency'],
             zip(range(1,len(cols)+1),cols+1,['word_'+str(j+1) for j in cols],df[cols].astype(int)))
    csvwrite(out/'excluded_rows.csv',['original_index','reason'],[(i+1,'original_zero_feature_row') for i in range(original_shape[0]) if i not in set(rows)])
    csvwrite(out/'excluded_columns.csv',['original_index','document_frequency','reason'],
             [(j+1,int(df[j]),'df_below_threshold') for j in range(original_shape[1]) if df[j]<threshold])
    csvwrite(out/'row_tree.csv',['parent','child','cosine_similarity_at_df1','observed_edge','bridge'],row_edge_table)
    csvwrite(out/'col_tree.csv',['parent','child','cosine_similarity'],
             [(p+1,c+1,float(V.getrow(p).multiply(V.getrow(c)).sum())) for p,c in ce])
    tr=sparse.triu(A,k=1).tocoo();csvwrite(out/'graph_edges.csv',['from','to'],zip(tr.row+1,tr.col+1))
    np.savetxt(out/'svd_rows.csv',u,delimiter=',');np.savetxt(out/'svd_cols.csv',v,delimiter=',')
    np.savetxt(out/'svd_values.csv',s,delimiter=',');np.savetxt(out/'row_layout.csv',u1[:,:2],delimiter=',')
    info=dict(dataset=name,min_df=threshold,rows=Y.shape[0],columns=Y.shape[1],original_rows=original_shape[0],
              original_columns=original_shape[1],nnz=int(Y.nnz),zero_fraction=1-Y.nnz/np.prod(Y.shape),
              family='bernoulli',gaussian_scale=1,row_root=root+1,col_root=cr+1,row_tree_anchor_min_df=1,
              row_tree_rule='citation_priority_cosine_mst_frozen_at_df1',column_tree_rule='cosine_mst_on_retained_features',
              row_bridge_edges=int(sum(r[4] for r in row_edge_table)),graph_components=int(nc),
              graph_undirected_edges=int(tr.nnz),isolated_nodes=int(np.sum(deg==0)),svd_relative_residual=res,
              graph_smoothing='H = X + diag(1/degree) A X; isolated H=X; one step',
              source_sha256=digest,source_url=manifest[key]['url'],seed=seed)
    info={k:(v.item() if isinstance(v,np.generic) else v) for k,v in info.items()}
    (out/'metadata.json').write_text(json.dumps(info,indent=2))
    csvwrite(out/'metadata.csv',['key','value'],info.items());checksum_files(out)
    return info
