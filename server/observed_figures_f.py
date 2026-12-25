"""Run after observed_metrics.py. Rebuild all four M4F folders from paired observed responses and country-resampling draws."""
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor, Color
from reportlab.pdfbase import pdfmetrics as pm
from reportlab.pdfbase.ttfonts import TTFont
import math
from pathlib import Path
from itertools import combinations
from math import pi
import argparse
import numpy as np
import pandas as pd
import scipy
from scipy.special import ndtr,ndtri
from scipy.stats import t,chi2
from scipy.optimize import minimize_scalar
from scipy.integrate import quad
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
def holm(p):
    ix=np.argsort(p)
    ans=np.empty(len(p))
    ans[ix]=np.minimum(1,np.maximum.accumulate(np.asarray(p)[ix]*np.arange(len(p),0,-1)))
    return ans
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
names=['R'+str(j) for j in range(7,13)]
ab=list(combinations(range(6),2))
pairs=[names[i]+'_'+names[j] for i,j in ab]
partner=np.array([[k in p for k in range(6)] for p in ab])
D=partner/5-(~partner)/10
def estimate(tables):
    return np.stack([fit(tables)[0],moments(tables)],axis=1)
focus=pairs.index('R9_R12')
root=Path('.')
raw=pd.read_csv('private.csv')
fields=['Q2026_LLMDEPENDr'+str(i) for i in range(7,13)]
d=raw[raw.Q2023ET8_NEW.eq(1)&raw.QAGE.between(18,84)&raw[fields].isin([1,2,3,4]).sum(axis=1).ge(4)]
X=5-d[fields].to_numpy(dtype=int)
assert len(d)==32787 and (X>0).sum()==193488 and (X==0).sum()==3234
countries,gi=np.unique(d.QCOUNTRY.map(pd.read_csv('countries.csv').set_index('Country_code').Country).to_numpy(str),return_inverse=True)
G=len(countries)
assert G==50
boots=np.load(root/'recomputed/boot.npz')
base=pd.read_csv(root/'recomputed/M4F/pair_estimates.csv')
subs=np.asarray(list(combinations(range(10),5)))
sel=sampling(20261221,len(subs),120000).reshape(2,6,10000)
def cube_for(weights):
    a=np.zeros((G,15,4,4))
    for k,(i,j) in enumerate(ab):
        m=(X[:,i]>0)&(X[:,j]>0)
        np.add.at(a[:,k,:,:],(gi[m],X[m,i]-1,X[m,j]-1),weights[m])
    if binary_coding:a=binary(a).reshape(G,15,2,2)
    return a
def save(t0,stem):
    a=pd.DataFrame(t0).copy()
    assert not a.isna().any().any(),stem
    a.to_csv(out/(stem+'.csv'),index=False,encoding='utf-8-sig',float_format='%.14g')
def marginal_table():
    rows=[]
    for k,name in enumerate(names):
        a=X[:,k];m=a>0
        for j,desc in enumerate(cats):
            v=m&(((a>=3)==j) if binary_coding else (a==j+1))
            rows.append([name,j+offset,desc,v.sum(),m.sum(),wt[v].sum(),wt[m].sum(),100*wt[v].sum()/wt[m].sum()])
    return pd.DataFrame(rows,columns='Item Score Response Count Valid Cell_weight Sum_weights Percent'.split())
def counts_margin(z):
    z=np.column_stack([z,z.sum(axis=1)])
    return np.vstack([z,z.sum(axis=0)])
def blank_table(z):
    return pd.DataFrame(z,index=cats+['Total'],columns=cats+['Total']).rename_axis('R8_by_R12').reset_index()
def pair_calc():
    latent,prob,ca,cb=fit(T)
    obs=moments(T)
    assert np.allclose(latent,reference[method],atol=1e-10)
    assert np.allclose(obs,reference[observed],atol=1e-10)
    assert np.array_equal(N.sum((1,2)),reference.Valid)
    assert np.allclose(T.sum((1,2)),reference.Sum_weights)
    ranks=[];joint=[];errors=[]
    for k,pair in enumerate(pairs):
        q=T[k]/T[k].sum()
        if binary_coding:
            errors.append(abs(direct(ca[k,0],cb[k,0],latent[k])-q[0,0]))
        else:
            chk=np.array([[direct(a,b,latent[k]) for b in cb[k]] for a in ca[k]])
            errors.append(np.abs(chk-prob[k].cumsum(0).cumsum(1)[:3,:3]).max())
        a=q.sum(axis=1);b=q.sum(axis=0)
        x=a.cumsum()-.5*a-.5;y=b.cumsum()-.5*b-.5
        ranks.append((x@q@y)/np.sqrt((a@x**2)*(b@y**2)))
        for i in range(K):
            for j in range(K):
                row=[pair,i+offset,j+offset,N[k,i,j],N[k].sum(),T[k,i,j],T[k].sum(),q[i,j],a[i],b[j]]
                if not binary_coding:row.append(prob[k,i,j])
                joint.append(row)
    assert max(errors)<1e-9
    J=pd.DataFrame(joint,columns='Pair Left Right Count Valid Cell_weight Sum_weights Proportion Left_margin Right_margin'.split()+([] if binary_coding else ['Fitted_proportion']))
    save(J,'joint_'+coding)
    save(J[J.Pair=='R7_R8'].rename(columns={'Left':'R7','Right':'R8','Proportion':'Probability'}).drop(columns='Pair'),'Table_07_R7_R8_example')
    m=pairs.index('R8_R12')
    counts=counts_margin(N[m]);weighted=counts_margin(T[m]);pct=100*weighted/T[m].sum()
    save(blank_table(counts),'Table_06a_R8_R12_counts')
    save(blank_table(pct),'Table_06b_R8_R12_percent')
    if weighted_mode:save(blank_table(weighted),'Table_06c_R8_R12_weight_sums')
    cuts=pd.DataFrame(np.column_stack([ca,cb]),columns=[f'{side}_{j}' for side in ['First','Second'] for j in range(1,K)])
    cuts.insert(0,'Pair',pairs);save(cuts,'Table_08_pair_thresholds')
    f=pd.DataFrame({'Pair':pairs,'Valid':N.sum((1,2)),'Sum_weights':T.sum((1,2)),method:latent,observed:obs})
    if not binary_coding:f['Spearman']=ranks
    else:assert np.allclose(ranks,obs)
    f['Max_quadrature_error']=errors
    save(f,'pair_estimates')
    mats={};checks=[]
    for name in [method,observed]+([] if binary_coding else ['Spearman']):
        M=np.eye(6)
        for k,(i,j) in enumerate(ab):M[i,j]=M[j,i]=f[name].iloc[k]
        save(pd.DataFrame(M,index=names,columns=names).rename_axis('Item').reset_index(),name.lower()+'_matrix')
        checks.append([name,np.linalg.eigvalsh(M).min()]);mats[name]=M
    save(pd.DataFrame(checks,columns=['Method','Min_eigenvalue']),'matrix_checks')
    return f,mats,counts,pct
def uncertainty():
    analysis=[]
    for kind,keys,target,draws,file in [('Pair',pairs,r,boot,'pairs'),('Contrast',names,r@D,boot@D,'contrasts')]:
        se=draws.std(axis=0,ddof=1)
        lo,hi=np.quantile(draws,[.025,.975],axis=0)
        test=target/se
        p=2*t.sf(abs(test),G-1)
        b=pd.DataFrame(dict(Quantity=kind,Method=method,Target=keys,Estimate=target,Countries=G,Draws=999,Seed=20261222,Bootstrap_SE=se,Lower_95=lo,Upper_95=hi,Approx_t=test,df=G-1,Approx_p=p,Holm=holm(p)))
        save(b,'country_bootstrap_'+file)
        analysis.append(b)
    bounds,cont=analysis
    assert np.allclose(bounds.Lower_95,reference[method+'_low95'],atol=1e-10)
    assert np.allclose(bounds.Upper_95,reference[method+'_high95'],atol=1e-10)
    methods=pd.concat([point.drop(columns='Max_quadrature_error'),bounds[['Lower_95','Upper_95','Approx_p','Holm']]],axis=1)
    save(methods,'Table_09_pair_methods')
    q=[];bins=[];draws=[]
    for j,item in enumerate(names):
        own=r[partner[:,j]].mean()
        other=r[~partner[:,j]]
        z=other[subs].mean(1)
        y=z[sel[int(binary_coding),j]]
        draws.append(y)
        count=(y<=own).sum()
        q.append([method,item,own,other.mean(),own-other.mean(),10000,count,(count+1)/10001,len(z),(z<=own).mean()])
        h,edges=np.histogram(y,bins=np.arange(70,171)/200)
        assert h.sum()==10000
        bins.extend([[item,method,a,b,n] for a,b,n in zip(edges[:-1],edges[1:],h)])
    f=pd.DataFrame(q,columns='Method Item Mean_5 Mean_10 Difference Draws Hits MC_p Subsets Exact_lower_fraction'.split())
    f['MC_Holm']=holm(f.MC_p);f['Exact_Holm']=holm(f.Exact_lower_fraction)
    save(f,'relative_integration')
    save(pd.DataFrame(bins,columns='Item Method Left Right Draws'.split()),'Figure_08_resampling_bins')
    assert np.allclose(f.Difference,cont.Estimate)
    f['Boot_low']=cont.Lower_95;f['Boot_high']=cont.Upper_95;f['Boot_Holm']=cont.Holm
    save(f,('Table_11_binary' if binary_coding else 'Table_10_ordinal')+'_integration')
    return methods,f,draws
def country_estimates():
    tabs=cube[:,focus,:,:];sq=squared[:,focus,:,:];n=unit[:,focus,:,:].sum((1,2)).astype(int)
    mass=tabs.sum((1,2));pt=tabs/mass[:,None,None]
    pp=estimate(pt)
    u,j,k=np.nonzero(pt>0)
    probx=pt[u,j,k];h=np.minimum(.0001,probx/3)
    perturb=-pt[u].copy()
    perturb[np.arange(len(u)),j,k]+=1
    d=h[:,None,None]*perturb
    infl=(np.arctanh(estimate(pt[u]+d))-np.arctanh(estimate(pt[u]-d)))/(2*h[:,None])
    U=[]
    for q in range(G):
        mask=u==q
        mu=(infl[mask]*probx[mask,None]).sum(axis=0)
        # Fixed weights, independent people. Unit weights reduce to the multinomial delta variance.
        sw2=sq[q,j[mask],k[mask]]
        var=((infl[mask]-mu)**2*sw2[:,None]).sum(axis=0)/(mass[q]**2)
        assert np.isfinite(var).all() and np.min(var)>0
        for v,kind in enumerate([method,observed]):
            z=np.arctanh(pp[q,v]);se=np.sqrt(var[v]);limits=np.tanh(z+ndtri(.975)*se*np.array([-1,1]))
            U.append([countries[q],n[q],mass[q],kind,pp[q,v],z,se,*limits,(tabs[q]==0).sum()])
    ind=pd.DataFrame(U,columns='Country Paired Sum_weights Method r Fisher_z SE_z Lower_95 Upper_95 Empty_cells'.split())
    save(ind,'R9_R12_countries')
    results=[]
    for kind in [method,observed]:
        f=ind[ind.Method==kind]
        assert len(f)==50 and f.Paired.sum()==N[focus].sum()
        z=f.Fisher_z.values;v=f.SE_z.values**2
        def obj(tau2):
            weight=1/(v+tau2)
            center=np.average(z,weights=weight)
            return .5*(np.log(v+tau2).sum()+np.log(weight.sum())+(weight*(z-center)**2).sum())
        opt=minimize_scalar(obj,method='bounded',bounds=(0.,max(1.,10*z.var(ddof=1))),options={'xatol':1e-11})
        assert opt.success
        tau2=0 if obj(0)<=opt.fun else opt.x
        wgt=1/(v+tau2)
        center=np.average(z,weights=wgt)
        se=np.sqrt(max(1,(wgt*(z-center)**2).sum()/(G-1))/wgt.sum())
        width=t.ppf(.975,G-1)*se;pred=t.ppf(.975,G-2)*np.sqrt(tau2+se**2)
        Q=(((z-np.average(z,weights=1/v))**2)/v).sum()
        results.append([kind,G,n.sum(),point[kind].iat[focus],*np.tanh([center,center-width,center+width,center-pred,center+pred]),tau2,Q,G-1,chi2.sf(Q,G-1),100*max(0,1-(G-1)/Q)])
    res=pd.DataFrame(results,columns='Method Countries Paired Pooled_respondents Country_REML RE_lower_95 RE_upper_95 Prediction_lower_95 Prediction_upper_95 Tau2_z Cochran_Q Heterogeneity_df Q_p I2_pct'.split())
    save(res,'R9_R12_pooled_and_REML')
    rates=pd.DataFrame([100*(wt[gi==j]@(X[gi==j]>=3))/(wt[gi==j]@(X[gi==j]>0)) for j in range(G)],index=countries,columns=names)
    save(rates.rename_axis('Country').reset_index(),'country_item_rates')
    save(rates.corr().rename_axis('Item').reset_index(),'country_percentage_matrix')
    save(pd.DataFrame(dict(Country=countries,N_R9=np.bincount(gi[X[:,2]>0]),N_R12=np.bincount(gi[X[:,5]>0]),R9_pct=rates.R9.values,R12_pct=rates.R12.values)),'R9_R12_country_rates')
    save(pd.DataFrame([dict(Countries=G,Correlation_of_country_percentages=rates.R9.corr(rates.R12))]),'R9_R12_ecological')
    return ind[ind.Method==method].sort_values('r',ascending=False),res.iloc[0],rates.corr().to_numpy()
def set_fonts():
    try:
        from matplotlib.font_manager import findfont, FontProperties
        for font,weight in [('F','normal'),('B','bold')]:
            pm.registerFont(TTFont(font,findfont(FontProperties(family=['Lato','DejaVu Sans'],weight=weight))))
        return ('F','B')
    except (ImportError, OSError, ValueError):
        return ('Helvetica','Helvetica-Bold')
fonts=set_fonts()
navy='#142F45';teal='#08776F';muted='#435E70';pale='#EFF5F6';rule='#CCDADD';white='#FFFFFF';blue='#2A5891'
def color(col):return HexColor(col) if isinstance(col,str) else col
def rect(x,y,w,h,c):
 p.setFillColor(color(c));p.rect(x,H-y-h,w,h,fill=1,stroke=0)
def txt(x,y,t,sz=11,b=False,ink=navy,at='L',maxw=None):
 t=str(t);f=fonts[int(bool(b))]
 if maxw and pm.stringWidth(t,f,sz)>maxw:print('TOO WIDE',t,pm.stringWidth(t,f,sz),maxw)
 p.setFillColor(color(ink));p.setFont(f,sz)
 {'L':p.drawString,'R':p.drawRightString,'C':p.drawCentredString}[at](x,H-y,t)
def line(x,y,x1,y1,col=rule,w=.7):
 p.setStrokeColor(color(col));p.setLineWidth(w);p.line(x,H-y,x1,H-y1)
def blend(a,b,t):
 a=color(a);b=color(b); t=min(1,max(0,t));return Color(*[(1-t)*k+t*j for k,j in zip(a.rgb(),b.rgb())])
rust='#B14E29'
labels=['Intimate disclosure','Human-like interaction','Feeling less alone','Real-world interaction','Less need for conversation','Feeling understood']
def openpdf(stem,width,height):
    global p,W,H
    W,H=width,height
    p=canvas.Canvas(str(out/(stem+'.pdf')),pagesize=(W,H))
    p.setTitle('Ithra 2026 | '+code+' | '+stem.replace('_',' ').title())
def dot(x,y,radius,fill=teal):
    p.setFillColor(color(fill));p.circle(x,H-y,radius,fill=1,stroke=0)
def lab(pair):return pair.replace('_',' / ')
def head(seq,tag,title,sub):
    txt(30,31,tag.upper(),10.8,True,teal)
    txt(W-30,31,f'{code}    /    {note}    /    M4F    •    {seq}',10.5,True,muted,'R')
    txt(30,66,title,23,True,maxw=W-60)
    txt(30,90,sub,12,False,muted,maxw=W-60)
def foot(result,detail):
    line(30,H-76,W-30,H-76)
    txt(30,H-49,result,13.4,True,navy,maxw=W-60)
    txt(30,H-26,detail,11.2,False,muted,maxw=W-60)
    p.showPage()
def matrices(titles,arrays):
    for q,(title,M) in enumerate(zip(titles,arrays)):
        x=31+410*q
        txt(x,134,title,14,True,teal)
        for j,name in enumerate(names):
            txt(x+69+58*j,166,name,11.5,True,muted,'C')
            txt(x+14,203+47*j,name,11.5,True,muted,'C')
            for k in range(6):
                z=M[j,k];shade=(z-.25)/.75
                rect(x+40+58*k,176+47*j,56.7,45.7,pale if j==k else blend('#EFF9F8','#00574F',shade))
                txt(x+68+58*k,203+47*j,f'{z:.3f}',11.6,False,white if shade>.58 and j!=k else navy,'C')
    txt(432,482,'Darker cells indicate stronger positive correlations. The diagonal compares each item with itself.',10.5,False,muted,'C')
def seven():
    openpdf('association_figures',864,576)
    head(1,'Figure 3    /    Response distributions','Human-like interaction and feeling understood','Each percentage uses the valid responses to that item. Numbers in parentheses count the people who selected each answer.')
    shares=[]
    for q,nm in enumerate(['R8','R12']):
        a=marg[marg.Item==nm]
        x=30+q*410
        txt(x,139,f'{nm}     /     {int(a.Valid.iloc[0]):,} valid responses',14.6,True,teal)
        limit=70 if binary_coding else 50
        for i,row in enumerate(a.itertuples()):
            y=163+294*(i+.5)/K
            txt(x,y+4,row.Response,11.6)
            ink=teal if i>=K/2 else '#86A1B3'
            rect(x+112,y-11,163,22,pale);rect(x+112,y-11,163*row.Percent/limit,22,ink)
            txt(x+331,y+4,f'{row.Percent:.2f}%',11.8,True,navy,'R');txt(x+390,y+4,f'({row.Count:,})',10.8,False,muted,'R')
        line(x+112,458,x+275,458)
        txt(x+112,476,'0%',10.5,False,muted);txt(x+275,476,str(limit)+'%',10.5,False,muted,'R')
        shares.append(a.Percent.tail(K//2).sum())
    foot(f'Agreement reached {shares[0]:.2f}% for R8 and {shares[1]:.2f}% for R12.',weight_text+' Both agreement categories count as endorsements. “Don’t know” answers are excluded.')
    head(2,'Figure 4    /    Paired responses','How many respondents agreed with both statements?',f'Rows show R8 and columns show R12. All percentages use the same {counts[-1,-1]:,} respondents with valid answers to both items.')
    cw=655/(K+1);rh=320/(K+1)
    for j,name in enumerate(cats+['Total']):
        txt(177+cw*(j+.5),137,name,11.6,True,muted,'C')
        txt(31,153+(j+.5)*rh+4,name,12.2,True)
        for k in range(K+1):
            value=pct[j,k];shade=value/(25 if K==4 else 55)
            x=177+cw*k;y=153+rh*j
            total=max(j,k)==K
            rect(x,y,cw-2,rh-2,pale if total else blend('#F0F8F8','#00574F',shade))
            ink=navy if total or shade<.57 else white
            txt(x+cw/2,y+rh/2-3,f'{value:.2f}%',14.6,True,ink,'C')
            txt(x+cw/2,y+rh/2+15,f'{counts[j,k]:,}',11.3,False,ink,'C')
    mask=np.s_[K//2:K,K//2:K]
    foot(f'{counts[mask].sum():,} respondents endorsed both statements. Their share was {pct[mask].sum():.2f}%.',weight_text+' The inner cells total 100% before rounding. Paired and single-item percentages can differ.')
    head(3,'Figures 5 and 7    /    Correlation matrices','Observed scores and estimated underlying associations',f'Each pair uses the same people for both measures. Valid counts range from {point.Valid.min():,} to {point.Valid.max():,}.')
    matrices([observed+'   /   '+('binary endorsements' if binary_coding else 'four-category ratings'),method+'   /   underlying responses'],[mats[observed],mats[method]])
    k=int(r.argmax())
    top=pairs[k].replace('_',' and ')
    foot(f'{top} had the strongest estimated underlying correlation ({r[k]:.3f}). Their observed correlation was {point[observed].iloc[k]:.3f}.',method+' correlations assume underlying normal responses separated by thresholds. Figure 6 appears in item_associations.pdf.')
    head(4,'Table 9    /    Correlation methods','All 15 pairs on matched response sets',f'The 95% intervals and adjusted p-values apply to the {method.lower()} estimates. The other columns describe observed responses.')
    hdr=['Pair','Valid N','Sum of weights',method,observed]+([] if binary_coding else ['Spearman'])+['95% interval','Holm p']
    wid=[88,81,122,117,78]+([] if binary_coding else [93])+[140,85]
    if binary_coding:wid[3]+=40;wid[4]+=53
    for i in range(16):
        y=112+i*23.2
        a=methods.iloc[i-1]
        vals=hdr if not i else [lab(a.Pair),f'{a.Valid:,}',f'{a.Sum_weights:,.1f}',f'{a[method]:.3f}',f'{a[observed]:.3f}']+([] if binary_coding else [f'{a.Spearman:.3f}'])+[f'[{a.Lower_95:.3f}, {a.Upper_95:.3f}]','<0.001' if a.Holm<.001 else f'{a.Holm:.3f}']
        rect(30,y,804,23.2,navy if not i else '#D1ECE8' if i==focus+1 else (pale if i%2 else white))
        x=30
        for j,(val,span) in enumerate(zip(vals,wid)):
            txt(x+span/2,y+15.5,val,11.3,i in (0,focus+1),white if i==0 else navy,'C',span-4);x+=span
    foot('R9 and R12 appear in the highlighted row. The forest plot breaks this pair down by country.', 'Intervals use 999 country bootstrap samples. Approximate two-sided t tests use 49 degrees of freedom and Holm adjustment across 15 pairs.')
    head(5,'Figure 8    /    Comparing R11 with the other items','How R11 compares with the other five items','The histogram shows 10,000 draws of five distinct pairs from the ten pairs that exclude R11. Each draw contributes one mean.')
    a=contr.iloc[4]
    txt(60,132,f'Five pairs with R11     {a.Mean_5:.3f}',13.6,True,rust)
    txt(321,132,f'Ten pairs without R11     {a.Mean_10:.3f}',13.6,True,teal)
    txt(760,132,f'Difference     {a.Difference:+.3f}',13.6,True,navy,'R')
    h,edges=np.histogram(draws[4],bins=np.arange(110,145)/200)
    assert h.sum()==10000
    ymax=np.ceil(h.max()/300)*300
    xx=lambda x:82+702*(x-.55)/.17
    yy=lambda y:433-250*y/ymax
    for k in np.linspace(0,ymax,5):
        line(82,yy(k),784,yy(k),rule);txt(72,yy(k)+4,f'{k:,.0f}',10.3,False,muted,'R')
    for x0,val in zip(edges,h):rect(xx(x0),yy(val),xx(x0+.005)-xx(x0)-1,433-yy(val),teal)
    for x0 in np.arange(.55,.721,.025):txt(xx(x0),452,f'{x0:.3f}',10.5,False,muted,'C')
    txt(433,480,'Mean of five correlations',11.3,True,muted,'C')
    p.setDash(4,3);line(xx(a.Mean_5),184,xx(a.Mean_5),435,rust,1.8);p.setDash()
    txt(xx(a.Mean_5),173,'R11 mean',11.6,True,rust,'C')
    foot(f'{int(round(a.Exact_lower_fraction*a.Subsets))} of {int(a.Subsets)} possible five-pair subsets had a mean at or below the mean of the five R11 correlations.', 'The vertical axis counts draws per 0.005 bin. Pairs share items and respondents, so these subset comparisons are descriptive.')
    head(6,'Table '+('11' if binary_coding else '10')+'    /    Item contrasts','How closely does each item relate to the others?','Each point compares the five correlations involving one item with the ten that exclude it. Bars show the 95% country bootstrap intervals.')
    for x,nm in [(30,'Item'),(283,'Five'),(345,'Ten'),(541,'Difference in mean correlations'),(714,'Gap'),(791,'95% interval')]:
        txt(x,137,nm,11.6,True,muted,'L' if x==30 else 'C')
    xx=lambda v:532+v*1380
    for i in range(6):
        y=150+i*48
        if i%2==0:rect(30,y,804,48,pale)
    for tick in np.linspace(-.1,.1,5):
        line(xx(tick),150,xx(tick),438,muted if tick==0 else rule,1.1 if tick==0 else .7)
        txt(xx(tick),458,f'{tick:.2f}',10.5,False,muted,'C')
    for i,a in enumerate(contr.itertuples()):
        y=174+i*48;ink=teal if a.Difference>0 else rust
        txt(34,y+4,a.Item,12,True,ink);txt(69,y+4,labels[i],11.9)
        for xpos,v in [(283,a.Mean_5),(345,a.Mean_10)]:txt(xpos,y+4,f'{v:.3f}',11.5,False,navy,'C')
        line(xx(a.Boot_low),y,xx(a.Boot_high),y,ink,2.5);dot(xx(a.Difference),y,4.5,ink)
        txt(714,y+4,f'{a.Difference:+.3f}',11.5,True,ink,'C')
        txt(791,y+4,f'[{a.Boot_low:.3f}, {a.Boot_high:.3f}]',10.5,False,navy,'C')
    foot(f'{names[contr.Mean_5.argmin()]} had the lowest mean correlation with the other five items. {names[contr.Mean_5.argmax()]} had the highest.', 'Each of the 999 draws resamples 50 countries with replacement and keeps all their respondents together.')
    head(7,'Figure 9    /    Countries and individuals','Country percentages answer a different question','The left matrix correlates endorsement rates across 50 countries. The right matrix uses the paired responses of individuals.')
    matrices(['Countries   /   Pearson','Individuals   /   '+observed],[ecol,mats[observed]])
    foot(f'R9 and R12 correlated {ecol[2,5]:.3f} across country percentages and {mats[observed][2,5]:.3f} across individual responses.', 'Each country contributes one percentage per item on the left. Country-level associations cannot establish an individual relationship.')
    p.save()
def wheel():
    openpdf('item_associations',792,504)
    head('6','Figure 6    /    Correlation map','Associations between the six relational items',method+' correlations use observed responses for each pair. Wider lines indicate stronger associations.')
    cx,cy=225,274;radius=126
    pos=[(cx+radius*math.sin(i*pi/3),cy-radius*math.cos(i*pi/3)) for i in range(6)]
    for k in np.argsort(r):
        i,j=ab[k];shade=(r[k]-.48)/.25
        line(*pos[i],*pos[j],blend('#DBE9EB',teal,shade),.5+5.3*shade)
    for i,(x,y) in enumerate(pos):
        dot(x,y,18,white);dot(x,y,16,navy);txt(x,y+4,names[i],11,True,white,'C')
        dx=[0,12,8,0,-16,-12][i]
        ty=y+(-26 if i in [0,1,5] else 33)
        width=pm.stringWidth(labels[i],fonts[1],11.2)+6
        rect(x+dx-width/2,ty-10,width,14,white)
        txt(x+dx,ty,labels[i],11.2,True,navy,'C')
    for i,k in enumerate([-1]+list(np.argsort(-r))):
        y=109+i*21.2
        rect(443,y,319,21.2,navy if i==0 else '#D1ECE8' if k==focus else pale if i%2 else white)
        for x,v in zip([498,606,710],['Pair','Valid N','Correlation'] if i==0 else [lab(pairs[k]),f'{N[k].sum():,}',f'{r[k]:.3f}']):
            txt(x,y+14.5,v,11.0,i==0 or k==focus,white if i==0 else navy,'C')
    line(30,461,762,461)
    txt(30,483,f'R9 and R12 have {N[focus].sum():,} paired responses across {G} countries. These associations do not establish causation.',11.3,False,muted)
    p.showPage();p.save()
def forest():
    openpdf('R9_R12_forest',595,841)
    txt(21,24,'ITHRA 2026    /    '+code+'    /    '+note.upper()+'    /    M4F',9.3,True,teal)
    txt(21,49,'Feeling less alone and feeling understood',19.5,True)
    txt(21,67,f'R9 and R12   /   {summary.Paired:,} paired responses   /   50 countries   /   {method} correlations',10.3,False,muted)
    rect(21,79,553,19,navy)
    for x,label,align in [(25,'Country','L'),(166,'Paired N','R'),(310,'Correlation','C'),(567,'r   [95% interval]','R')]:txt(x,92,label,9.25,True,white,align)
    xx=lambda val:180+254*val
    for i in range(G):
        if i%2==0:rect(21,98+12.25*i,553,12.25,pale)
    for val in np.arange(0,1.05,.2):
        line(xx(val),98,xx(val),711,rule,.45)
        txt(xx(val),724,f'{val:.1f}',9,False,muted,'C')
    p.setDash(3,2);line(xx(summary.Country_REML),98,xx(summary.Country_REML),711,rust,1);p.setDash()
    for i,a in enumerate(country_rows.itertuples()):
        y=104+12.25*i
        txt(25,y+3,a.Country,9.1,False,navy,'L',99)
        txt(166,y+3,f'{a.Paired:,}',9.05,False,navy,'R')
        line(xx(a.Lower_95),y,xx(a.Upper_95),y,teal,1.25);dot(xx(a.r),y,2.2,navy)
        txt(567,y+3,f'{a.r:.3f}   [{a.Lower_95:.3f}, {a.Upper_95:.3f}]',9.15,False,navy,'R')
    s=summary
    txt(21,746,f'Random-effects mean    {s.Country_REML:.3f}   [{s.RE_lower_95:.3f}, {s.RE_upper_95:.3f}]',10.3,True,rust)
    txt(573,746,f'Pooled participants    {s.Pooled_respondents:.3f}',10.3,True,navy,'R')
    txt(21,764,f'Between-country heterogeneity    I² = {s.I2_pct:.1f}%',10,True,navy)
    txt(573,764,f'95% prediction interval    [{s.Prediction_lower_95:.3f}, {s.Prediction_upper_95:.3f}]',10,True,navy,'R')
    line(21,774,574,774)
    txt(21,789,'Bars show approximate 95% delta-method intervals on Fisher’s z scale, back-transformed to correlations.',9.3,False,muted)
    txt(21,803,'They assume independent people and fixed weights. The dashed line is the restricted maximum likelihood mean.',9.3,False,muted)
    txt(21,817,'The mean uses a modified Hartung–Knapp interval. These estimates do not establish measurement equivalence.',9.3,False,muted)
    p.showPage();p.save()
for code in ['M1U','M1W','M2U','M2W']:
    out=root/'parts'/code/'output'/'M4F';out.mkdir(exist_ok=True,parents=True)
    weighted_mode=code.endswith('W');binary_coding=code.startswith('M2')
    coding='binary' if binary_coding else 'ordinal'
    method='Tetrachoric' if binary_coding else 'Polychoric'
    observed='Phi' if binary_coding else 'Pearson'
    cats=['Disagree','Agree'] if binary_coding else ['Strongly disagree','Somewhat disagree','Somewhat agree','Strongly agree']
    K=len(cats);offset=int(not binary_coding)
    flag='Weighted' if weighted_mode else 'Unweighted'
    wt=d.allwt.to_numpy() if weighted_mode else np.ones(len(X))
    unit=cube_for(np.ones(len(X)));cube=cube_for(wt);squared=cube_for(wt**2)
    N=unit.sum(axis=0).astype(int);T=cube.sum(axis=0)
    boot=boots[flag][:,:,int(binary_coding)]
    reference=base[base.Weighting==flag].set_index('Pair').loc[pairs]
    marg=marginal_table()
    save(marg,'Table_05_item_marginals')
    point,mats,counts,pct=pair_calc();r=point[method].to_numpy()
    methods,contr,draws=uncertainty()
    country_rows,summary,ecol=country_estimates()
    print(code,'M4F estimates checked',flush=True)
    note=('Binary agreement' if binary_coding else 'Ordinal ratings')+'    /    '+('Weighted with allwt' if weighted_mode else 'Unweighted')
    weight_text='Percentages use allwt and counts are unweighted.' if weighted_mode else 'Every response has equal weight.'
    seven();wheel();forest()
