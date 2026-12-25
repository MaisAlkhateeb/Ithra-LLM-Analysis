"""Ithra observed-data diagnostics using pooled respondents with unit weights or allwt.
All outputs describe the six items, before any person-level threshold is applied.
"""
import os
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
from pathlib import Path
from math import pi
from itertools import combinations
import numpy as np
import pandas as pd
from scipy.special import ndtr,ndtri
from scipy.optimize import minimize
from scipy.integrate import quad
# Borrowed quadrature, sampling functions from the local independent M4F implementation.
# Bivariate normal CDF via Plackett's identity. Integrate from independence.
node,w=np.polynomial.legendre.leggauss(48)
node=(node+1)/2; w=w/2
def cut(m):
    assert (m>0).all()
    return ndtri(m.cumsum(axis=1)[:,:-1]/m.sum(axis=1,keepdims=True))
def corners(F):
    return np.diff(np.diff(F,axis=1),axis=2)
def cdf_derivatives(A,B,r):
    ab=A[:,:,None]*B[:,None,:]
    ss=A[:,:,None]**2+B[:,None,:]**2
    u=r[:,None,None,None]*node
    den=1-u*u
    density=np.exp((ab[:,:,:,None]*u-ss[:,:,:,None]/2)/den)/np.sqrt(den)
    R=r[:,None,None]
    F=ndtr(A)[:,:,None]*ndtr(B)[:,None,:]+(density@w)*R/(2*pi)
    d=1-R*R
    f=np.exp((ab*R-ss/2)/d)/(2*pi*np.sqrt(d))
    d2=f*(R/d+(ab*(1+R*R)-R*ss)/d**2)
    return F,f,d2
def moments(ts):
    v=np.arange(1,ts.shape[1]+1,dtype=float)
    p=ts/ts.sum((1,2),keepdims=True)
    x=v-(p.sum(axis=2)@v)[:,None]
    y=v-(p.sum(axis=1)@v)[:,None]
    cross=(p*(x[:,:,None]*y[:,None,:])).sum((1,2))
    return cross/np.sqrt((p.sum(2)*x*x).sum(1)*(p.sum(1)*y*y).sum(1))
def fit(ts,ternary=False):
    # Score root of the ordinal log likelihood, or direct inversion of a binary probability.
    A,B=cut(ts.sum(2)),cut(ts.sum(1))
    lo=np.full(len(ts),-.999)
    hi=np.full(len(ts),.999)
    row=ts/ts.sum((1,2),keepdims=True)
    r=np.clip(moments(ts)*1.08,-.9,.9)
    binary=ts.shape[1]==2
    if binary:r=np.sin(np.clip(r/1.08,-1,1)*pi/2)
    def residual(u):
        F,d1,d2=cdf_derivatives(A,B,u)
        if binary:
            return row[:,0,0]-F[:,0,0],d1[:,0,0],None
        M=np.zeros((len(ts),5,5))
        M[:,-1,-1]=1
        M[:,1:4,-1]=ndtr(A); M[:,-1,1:4]=ndtr(B)
        M[:,1:4,1:4]=F
        prob=corners(M)
        M.fill(0)
        M[:,1:4,1:4]=d1
        grad=corners(M)
        M[:,1:4,1:4]=d2
        hess=corners(M)
        ratio=np.divide(row,prob,out=np.zeros_like(row),where=prob>0)
        g=(ratio*grad).sum((1,2))
        info=(ratio*(np.divide(grad**2,prob,out=np.zeros_like(prob),where=prob>0)-hess)).sum((1,2))
        return g,info,prob
    for _ in range(65):
        g,H,prob=residual(r)
        done=(abs(g)<1.e-12)
        if done.all():break
        lo=np.where(g>0,r,lo);hi=np.where(g<=0,r,hi)
        rn=r+g/np.maximum(H,1e-18)
        rn=np.where((rn>lo)&(rn<hi)&(H>0),rn,(lo+hi)*.5)
        r=np.where(done,r,rn)
    assert np.max(np.abs(g))<1e-9 and np.max(np.abs(r))<.99899
    if not binary:
        assert np.min(prob)>0 and np.allclose(prob.sum((1,2)),1)
    return r,prob,A,B
def binary(ts):
    return ts.reshape(-1,2,2,2,2).sum(axis=(2,4))
def both(ts):
    return np.stack((fit(ts)[0],fit(binary(ts))[0]),axis=1)
def direct(a,b,rho):
    return quad(lambda x:np.exp(-x*x/2)*ndtr((b-rho*x)/np.sqrt(1-rho**2))/np.sqrt(2*pi), -np.inf,a,epsabs=1e-11,epsrel=1e-10)[0]
# Same integer sampling scheme as R's Mersenne Twister, including the post-3.6 rejection sampler.
def sampling(seed,k,n):
    for _ in range(51):seed=(69069*seed+1)&0xffffffff
    st=[]
    for _ in range(624):
        seed=(69069*seed+1)&0xffffffff
        st.append(seed)
    gen=np.random.RandomState()
    gen.set_state(('MT19937',np.array(st,dtype=np.uint32),624,0,0.))
    mask=(1<<(k-1).bit_length())-1
    z=(gen.randint(0,2**32,size=n*3+64,dtype=np.uint32)>>16)&mask
    ans=z[z<k][:n]
    assert len(ans)==n
    return ans.astype(int)
assert np.array_equal(sampling(1,10,10)+1,[9,4,7,1,2,7,2,3,1,5])
# One-factor MINRES from the local independent M4E implementation.
def minres(R):
    inds=np.triu_indices(6,k=1)
    def residual(v):
        return (R-np.outer(v,v))[inds]
    def fun(v):
        return np.sum(residual(v)**2)
    def grad(v):
        return np.array([(fun(v+dv)-fun(v-dv))/2e-5 for dv in np.eye(6)*1e-5])
    result=minimize(fun,np.full(6,.7),jac=grad,method='L-BFGS-B',bounds=[(-.999999,.999999)]*6,
                    options={'ftol':1e4*np.finfo(float).eps,'gtol':1e-10,'maxiter':500})
    assert result.success and np.max(np.abs(result.x))<.99999
    v=result.x*np.sign(np.sum(result.x))
    rms=np.sqrt(np.mean(residual(v)**2))
    om=np.sum(v)**2/(np.sum(v)**2+np.sum(1-v*v))
    errs=R-np.outer(v,v)
    np.fill_diagonal(errs,np.nan)
    return v,om,rms,errs

def alpha(x,wt):
    centered=x-np.average(x,axis=0,weights=wt)
    k=x.shape[1]
    return k/(k-1)*(1-(wt@np.sum(centered**2,axis=1))/(wt@centered.sum(axis=1)**2))
def correlation(x,y,wt):
    dx=x-np.average(x,weights=wt); dy=y-np.average(y,weights=wt)
    return (wt@(dx*dy))/np.sqrt((wt@(dx*dx))*(wt@(dy*dy)))
def check(z,r):
    np.testing.assert_allclose(z,r,atol=5e-8,rtol=0)
def save(dt,ph,file):
    frame=pd.DataFrame(dt)
    assert not frame.isna().any().any()
    frame.to_csv(final/ph/(file+'.csv'),index=False,encoding='utf-8-sig',float_format='%.14g')
def run_metrics():
    global final,x,ok,ctr,idx,allwt,items,names,ab
    final=Path('recomputed')

    raw=pd.read_csv('private.csv')
    assert len(raw)==raw.UniqueID.nunique()==40002
    items=['R'+str(i) for i in range(7,13)]
    rawitems=['Q2026_LLMDEPENDr'+str(i) for i in range(7,13)]
    use=raw.Q2023ET8_NEW.eq(1)&raw.QAGE.between(18,84)&raw[rawitems].isin([1,2,3,4]).sum(axis=1).ge(4)
    d=raw[use]
    assert d[rawitems].isin([1,2,3,4,5]).all().all()
    x=5-d[rawitems].to_numpy(dtype=np.int32)
    ok=np.all(x>0,axis=1)
    assert len(d)==32787 and ok.sum()==30075 and (x==0).sum()==3234 and np.all((x>0).sum(axis=1)>=4)
    countries=pd.read_csv('countries.csv').set_index('Country_code').Country
    geog=d.QCOUNTRY.map(countries)
    assert not geog.isna().any() and geog.nunique()==50
    ctr,idx=np.unique(geog.to_numpy(str),return_inverse=True)
    assert set(ctr)==set(geog[ok])
    allwt=d.allwt.to_numpy(dtype=float)
    assert np.min(allwt)>0 and np.isfinite(allwt).all()
    ab=list(combinations(range(6),2))
    names=[items[a]+'_'+items[b] for a,b in ab]
    valid=np.array([np.sum((x[:,a]>0)&(x[:,b]>0)) for a,b in ab])
    assert min(valid)==31344 and max(valid)==32171
    seed=20261222; reps=999
    samples=sampling(seed,50,reps*50).reshape(reps,50)
    mult=np.array([np.bincount(ix,minlength=50) for ix in samples])
    rels=[];diag=[];cpairs=[];pf=[];bootstrap={}
    for flag,wt in [('Unweighted',np.ones(len(x))),('Weighted',allwt)]:
        cube=np.zeros((50,15,4,4))
        tc=np.zeros((15,4,4))
        for k,(a,b) in enumerate(ab):
            sel=(x[:,a]>0)&(x[:,b]>0)
            np.add.at(cube[:,k,:,:],(idx[sel],x[sel,a]-1,x[sel,b]-1),wt[sel])
            np.add.at(tc[k],(x[ok,a]-1,x[ok,b]-1),wt[ok])
            check(cube[:,k].sum(),wt[sel].sum())
            check(tc[k].sum(),wt[ok].sum())
        assert (cube.sum((2,3))>0).all()
        for coding,y,t,kind in [('Ordinal',x[ok].astype(float),tc,'Polychoric'),('Binary',(x[ok]>=3).astype(float),binary(tc),'Tetrachoric')]:
            r=fit(t)[0]; ccweights=wt[ok]; mat=np.eye(6)
            total=y.sum(axis=1)
            for k,(a,b) in enumerate(ab):
                mat[a,b]=mat[b,a]=r[k]
            eig=np.linalg.eigvalsh(mat)
            assert min(eig)>0
            loads,omega,rms,errors=minres(mat)
            rels.append(dict(Coding=coding,Weighting=flag,Eligible=len(x),Complete=ok.sum(),Sum_weights=ccweights.sum(),Countries=50,Raw_alpha=alpha(y,ccweights),Latent_omega=omega,RMSR=rms,Correlation=kind))
            for i,item in enumerate(items):
                diag.append(dict(Coding=coding,Weighting=flag,Item=item,Complete=ok.sum(),Item_rest_r=correlation(y[:,i],total-y[:,i],ccweights),Alpha_if_removed=alpha(np.delete(y,i,axis=1),ccweights),Loading=loads[i],Residual_variance=1-loads[i]**2))
            for k,(a,b) in enumerate(ab):
                cpairs.append(dict(Coding=coding,Weighting=flag,Pair=names[k],Complete=ok.sum(),Sum_weights=ccweights.sum(),Method=kind,Correlation=r[k],Fitted=loads[a]*loads[b],Residual=errors[a,b]))
            if coding=='Binary':
                p=np.average(y,weights=ccweights,axis=0)
                check(alpha(y,ccweights),1.2*(1-(p*(1-p)).sum()/np.average((total-np.average(total,weights=ccweights))**2,weights=ccweights)))
        T=cube.sum(axis=0)
        poly,prob,A,B=fit(T)
        tetra,_,A2,B2=fit(binary(T))
        pearson=moments(T);phi=moments(binary(T))
        for k,(a,b) in enumerate(ab):
            mask=(x[:,a]>0)&(x[:,b]>0)
            va=x[mask,a];vb=x[mask,b];vr=wt[mask]
            check(pearson[k],correlation(va,vb,vr))
            check(phi[k],correlation((va>=3).astype(float),(vb>=3).astype(float),vr))
            interior=np.array([[direct(u,v,poly[k]) for v in B[k]] for u in A[k]])
            check(interior,prob[k].cumsum(axis=0).cumsum(axis=1)[:3,:3])
            check(direct(A2[k,0],B2[k,0],tetra[k]),binary(T)[k,0,0]/vr.sum())
        sampled=(mult@cube.reshape(50,-1)).reshape(-1,4,4)
        boot=np.concatenate([both(chunk) for chunk in np.array_split(sampled,15)]).reshape(reps,15,2)
        assert np.isfinite(boot).all()
        bootstrap[flag]=boot
        ci=np.quantile(boot,[.025,.975],axis=0,method='linear')
        for k,pair in enumerate(names):
            pf.append(dict(Pair=pair,Weighting=flag,Valid=valid[k],Sum_weights=T[k].sum(),Countries=50,Polychoric=poly[k],Polychoric_low95=ci[0,k,0],Polychoric_high95=ci[1,k,0],Tetrachoric=tetra[k],Tetrachoric_low95=ci[0,k,1],Tetrachoric_high95=ci[1,k,1],Pearson=pearson[k],Phi=phi[k],Bootstrap_draws=reps,Seed=seed))
        print('Validated',flag,flush=True)
    assert len(rels)==4 and len(diag)==24 and len(cpairs)==60 and len(pf)==30
    save(rels,'M4E','reliability')
    save(diag,'M4E','item_diagnostics')
    save(cpairs,'M4E','complete_pairs')
    save(pf,'M4F','pair_estimates')
    
    
    np.savez_compressed("recomputed/boot.npz", **bootstrap)

import random
def r_rng(seed):
    # R's Mersenne-Twister initialization advances the LCG 50 times, then
    # discards the first of 625 state words, using position 624 for a twist.
    x=seed
    for _ in range(51):
        x=(69069*x+1)&0xffffffff
    state=[]
    for _ in range(624):
        x=(69069*x+1)&0xffffffff
        state.append(x)
    r=random.Random()
    r.setstate((3,tuple(state+[624]),None))
    return r

def sample_column(x,draw,masks):
    # R sample.int uses rejection sampling of the low b bits of the high 16
    # bits of MT output when the population is at most 65536. Sample in full
    # without replacement. Unused indices are replaced by the last entry.
    pool=x.copy()
    out=[]
    append=out.append
    for n,mask in masks:
        j=draw(16)&mask
        while j>=n:
            j=draw(16)&mask
        append(pool[j])
        pool[j]=pool[n-1]
    return out


def dimensions(reps=500):
    """Parallel analysis on independently permuted input columns.
    Survey weights stay with people and enter each permuted weighted table.
    """
    seed=20261224
    C=x[ok]
    W=allwt[ok]
    ords=np.empty((2,reps,15,4,4))
    masks=[(n,(1<<(n-1).bit_length())-1) for n in range(len(C),0,-1)]
    draw=r_rng(seed).getrandbits
    cols=C.T.tolist()
    for i in range(reps):
        z=np.asarray([sample_column(col,draw,masks) for col in cols],np.int32)
        for j,(a,b) in enumerate(ab):
            binno=(z[a]-1)*4+z[b]-1
            ords[0,i,j]=np.bincount(binno,minlength=16).reshape(4,4)
            ords[1,i,j]=np.bincount(binno,weights=W,minlength=16).reshape(4,4)
    assert np.allclose(ords.sum(axis=(3,4)),np.array([len(C),W.sum()])[:,None,None])
    def matrices(data):
        m=np.broadcast_to(np.eye(6),(len(data),6,6)).copy()
        for k,(a,b) in enumerate(ab):m[:,a,b]=m[:,b,a]=data[:,k]
        return m
    cp=pd.read_csv(final/'M4E/complete_pairs.csv')
    for w,flag in enumerate(['Unweighted','Weighted']):
        tables=ords[w].reshape(-1,4,4)
        corr=np.concatenate([both(b) for b in np.array_split(tables,15)]).reshape(reps,15,2)
        for m,coding in enumerate(['Ordinal','Binary']):
            v='M'+str(m+1)+flag[0]
            target=Path('parts')/v/'output'/'M4E'
            target.mkdir(parents=True,exist_ok=True)
            def out(data,name):
                pd.DataFrame(data).to_csv(target/(name+'.csv'),index=False,encoding='utf-8-sig',float_format='%.13g')
            null=np.linalg.eigvalsh(matrices(corr[:,:,m]))[:,::-1]
            thresh=np.quantile(null,.95,axis=0)
            p=cp[(cp.Weighting==flag)&(cp.Coding==coding)]
            cm=matrices(p.Correlation.to_numpy()[None,:])[0]
            obs=np.linalg.eigvalsh(cm)[::-1]
            assert np.isclose(obs.sum(),6) and np.isfinite(null).all()
            out(dict(Rank=range(1,7),Eigenvalue=obs,Null_P95=thresh,Above_P95=obs>thresh,Permutations=reps,Seed=seed),'parallel_analysis')
            for field in ['reliability','item_diagnostics','complete_pairs']:
                dt=pd.read_csv(final/'M4E'/(field+'.csv'))
                out(dt[(dt.Weighting==flag)&(dt.Coding==coding)],field)
            for mm,fn in [(cm,'complete_'+p.Method.iloc[0].lower()),(matrices(p.Residual.to_numpy()[None,:])[0],'off_diagonal_residuals')]:
                if fn.startswith('off'):np.fill_diagonal(mm,np.nan)
                out(pd.DataFrame(mm,columns=items).assign(Item=items)[['Item']+items],fn)
            by=[];freq=[]
            for i,country in enumerate(ctr):
                take=(idx==i)&ok
                ww=allwt[take] if w else np.ones(take.sum())
                ratings=(x[take]>=3).astype(int) if m else x[take]
                by.append(dict(Country=country,Complete=len(ww),Sum_weights=ww.sum(),Raw_alpha=alpha(ratings,ww)))
                for k,it in enumerate(items):
                    for t in ([0,1] if m else [1,2,3,4]):
                        sel=ratings[:,k]==t
                        freq.append(dict(Country=country,Item=it,Score=t,Count=sel.sum(),Complete=len(ww),
                                         Weight_sum=ww[sel].sum(),Percentage=100*ww[sel].sum()/ww.sum()))
            out(by,'country_alpha')
            out(freq,'observed_category_counts')
            print(v,'complete cases and parallel analysis checked',flush=True)

if __name__=='__main__':
    run_metrics()
    dimensions()
