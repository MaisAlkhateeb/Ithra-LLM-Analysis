from pathlib import Path
import numpy as np,pandas as pd, shutil,io
r=Path('recomputed')
d=pd.read_csv('private.csv')
z=d[['Q2026_LLMDEPENDr'+str(k) for k in range(7,13)]].to_numpy()
v=(z>=1)&(z<=4)
elig=(d.QAGE.between(18,84)&d.Q2023ET8_NEW.eq(1)&(v.sum(1)>=4)).to_numpy()
x=np.where(v,5-z,np.nan)[elig]
assert len(x)==32787 and np.isfinite(x).sum()==193488 and np.isnan(x).sum()==3234
assert not np.isnan(z[elig]).any() and np.isin(z[elig],np.arange(1,6)).all()
w=d.allwt.to_numpy()[elig]
cc=np.isfinite(x).all(1)
assert cc.sum()==30075 and (w>0).all()

def read(f):return pd.read_csv(f,encoding='utf-8-sig')
def save(a,f):a.to_csv(r/f,encoding='utf-8-sig',index=False,float_format='%.13g')
countries=read('countries.csv').sort_values('Country')
co=d.QCOUNTRY[elig].map(countries.set_index('Country').Country_code.reset_index().set_index('Country_code').Country)
assert co.notna().all() and co.nunique()==50 and countries.Region.nunique()==7
vals,cid=np.unique(co.to_numpy(),return_inverse=True)
loc=countries.set_index('Country').loc[vals].reset_index()[['Region','Country']]
def grp(y): return np.bincount(cid,weights=y,minlength=50)
itemnames=['R'+str(i) for i in range(7,13)]
ag=np.array(['18-24','25-34','35-44','45-54','55-64','65-84'])[np.digitize(d.QAGE[elig],[25,35,45,55,65])]
gen=d.QGENDER[elig].map({1:'Male',2:'Female'}).to_numpy()
def total(seg,metrics):
 seg=seg.copy();seg['Level']='Country'
 sums=[c for c in seg if c in ['N','Agree_n','Strong_n','Cohort_n','DK_n','Countries_present','Countries_total']]
 spec={**{c:'mean' for c in metrics},**{c:'sum' for c in sums}}
 areas=seg.groupby('Region',as_index=False).agg(spec).assign(Country='All',Level='Region')
 allg=pd.DataFrame([seg.agg(spec)]).assign(Region='All',Country='All',Level='Overall')
 return pd.concat([seg,areas,allg],ignore_index=True)
def pct(a,b):return np.divide(100*a,b,where=b!=0,out=np.full_like(b,np.nan))
def rates(mask,grpA,grpS,base=None):
 z=loc.copy()
 z['N']=grp(mask); z['Countries_present']=(z.N>0).astype(int);z['Countries_total']=1
 if base is not None:
  z['Cohort_n']=grp(base);z['DK_n']=z.Cohort_n-z.N
 cs=[]
 for fld,which in [('Agree',grpA),('Strong',grpS)]:
  z[fld+'_n']=grp(mask&which)
  z[fld+'_unweighted_pct']=pct(z[fld+'_n'].to_numpy(),z.N.to_numpy())
  z[fld+'_weighted_pct']=pct(grp((mask&which)*w),grp(w*mask))
  z[fld+'_difference_pp']=z[fld+'_weighted_pct']-z[fld+'_unweighted_pct']
  cs.extend([fld+'_'+s for s in ('weighted_pct','unweighted_pct','difference_pp')])
 return total(z,cs)
def get(y):
 sc=loc.copy();sc['N']=grp(y)
 for typ,weight in [('Unweighted',np.ones_like(w)),('Weighted',w)]:
  sc[typ]=pct(grp(y*weight*np.nanmean(x,axis=1)),grp(y*weight))/100
 sc=total(sc,['Unweighted','Weighted'])
 aa=pd.concat([rates(y&np.isfinite(x[:,i]),x[:,i]>=3,x[:,i]==4,y).assign(Item=n) for i,n in enumerate(itemnames)])
 bb=rates(y,(x>=3).sum(1)>=4,(x==4).sum(1)>=4)
 return aa,bb,sc
key=['Level','Region','Country']
one=np.ones(len(x),bool)
def compare(mask,sample):
 a,b,s=get(mask);res=[]
 for m,typ in [(m,t) for m in (1,2) for t in ('Unweighted','Weighted')]:
  out=b[key+['N']].copy()
  for j,target in [('Agree','Agreement_pct'),('Strong','Strong_pct')]:
   name=j+'_'+typ.lower()+'_pct'
   if m==1:out=out.merge(a.groupby(key,as_index=False)[name].mean().rename(columns={name:target}),on=key,validate='1:1',sort=False)
   else:out[target]=b[name]
  out['Mean_rating']=s[typ] if m==1 else np.nan
  res.append(out.assign(Variant=f'M{m}'+typ[0],Weighting=typ,Model=m,Sample=sample))
 return pd.concat(res,ignore_index=True)[['Sample','Variant','Model','Weighting']+key+['N','Agreement_pct','Strong_pct','Mean_rating']]
q=compare(one,'Eligible');c=compare(cc,'Complete')
top=q[q.Level=='Overall']
assert len(top)==4 and top.N.eq(32787).all() and top.Agreement_pct.between(0,100).all()
save(top,'M4D/Four_models.csv');save(q,'M4D/Four_models_by_location.csv')
yr=q.drop(columns='Sample').merge(c.drop(columns='Sample'),on=['Variant','Model','Weighting']+key,suffixes=('_eligible','_complete'),validate='1:1')
for dest,f in [('Change_agreement_pp','Agreement_pct'),('Change_strong_pp','Strong_pct'),('Change_mean','Mean_rating')]:
 yr[dest]=yr[f+'_complete']-yr[f+'_eligible']
save(yr,'M4H/Observed_sensitivity.csv'); save(yr[yr.Level=='Overall'],'M4H/Overall_sensitivity.csv')
th=pd.concat([rates(one,(x>=3).sum(1)>=n,(x==4).sum(1)>=n).assign(Min_agreements=n,Primary=(n==4)) for n in range(1,7)])
save(th,'M4H/Observed_thresholds.csv')
print('Four observed estimates and complete-case checks computed.',flush=True)
A=[];B=[];S=[]
for sex in ['All','Female','Male']:
 for group in ['All']+sorted(set(ag)):
  m=one.copy()
  if sex!='All':m &= gen==sex
  if group!='All':m &= ag==group
  a,b,s=get(m)
  for L,z in [(A,a),(B,b),(S,s)]:L.append(z.assign(AgeGroup=group,Gender=sex))
save(S[0].drop(columns=['AgeGroup','Gender']),'M4D/participant_means.csv')
save(A[0].drop(columns=['AgeGroup','Gender']),'M4D/item_rates.csv');save(B[0].drop(columns=['AgeGroup','Gender']),'M4D/threshold_rates.csv')
for name,tab,k in [('paired_items_by_age_gender',A,['Item']),('paired_by_age_gender',B,[]),('mean_by_age_gender',S,[])]:
 zz=pd.concat(tab)
 assert len(zz)==(7308 if tab is A else 1218)
 save(zz,'M4D/'+name+'.csv')


def save(d,p):d.to_csv(r/p,index=False,encoding='utf-8-sig',float_format='%.12g')
def read(p):return pd.read_csv(r/p)
rates=read('M4D/item_rates.csv')
res=[]
for k in ('unweighted','weighted'):
 part=rates[rates.Level=='Country'].pivot(index=['Region','Country'],columns='Item',values='Agree_'+k+'_pct')[['R'+str(i) for i in range(7,13)]]
 part['Average_pct']=part.mean(axis=1)
 part['Country_rank']=part.Average_pct.rank(ascending=False,method='min')
 part['Within_region_rank']=part.groupby('Region').Average_pct.rank(ascending=False,method='min')
 part['Within_country_weight']=k
 res.append(part.sort_values('Country_rank').reset_index())
save(pd.concat(res),'M4D/Agreement_ranks.csv')
w=pd.read_csv('private.csv')
raw=w[['Q2026_LLMDEPENDr'+str(i) for i in range(7,13)]].to_numpy()
ix=(w.QAGE.between(18,84)&w.Q2023ET8_NEW.eq(1)&((raw>=1)&(raw<=4)).sum(axis=1).__ge__(4))
assert ix.sum()==32787
d=w.loc[ix,['QAGE','QCOUNTRY','QGENDER','QEDUCATION','allwt']].copy()
ct=pd.read_csv('countries.csv')
d['Country']=d.QCOUNTRY.map(ct.set_index('Country_code').Country);d['Region']=d.Country.map(ct.set_index('Country').Region)
labels=['18-24','25-34','35-44','45-54','55-64','65-84']
d['AgeGroup']=pd.cut(d.QAGE,[18,25,35,45,55,65,85],labels=labels,right=False)
d['Answered']=((raw[ix]>=1)&(raw[ix]<=4)).sum(1)
def demo(t,level,country='All',region='All'):
 row=dict(Level=level,Country=country,Region=region,Eligible=len(t),Complete=int((t.Answered==6).sum()),Partial=int((t.Answered<6).sum()),Age_mean=t.QAGE.mean(),Age_SD_population=t.QAGE.std(ddof=0),Age_median=t.QAGE.median(),Allwt_sum=t.allwt.sum(),Kish_effective_n=t.allwt.sum()**2/(t.allwt**2).sum())
 for col,groups in [('QGENDER',{1:'Male',2:'Female'}),('AgeGroup',{label:'Age_'+label for label in labels}),('QEDUCATION',{1:'Primary_lower',2:'Secondary',3:'Tertiary',4:'Advanced_tertiary',5:'Prefer_not_to_say'})]:
  assert t[col].isin(groups.keys()).all()
  for k,lab in groups.items():
   row[lab+'_n']=int((t[col]==k).sum())
   row[lab+'_pct']=100*row[lab+'_n']/len(t)
 return row
qq=pd.DataFrame([demo(d,'Overall')]+[demo(t,'Region',region=k) for k,t in d.groupby('Region')]+[demo(t,'Country',country=k,region=t.Region.iloc[0]) for k,t in d.groupby('Country')])
assert len(qq)==58 and qq.Complete.iloc[0]==30075
save(qq,'M4D/Table1_profiles.csv')

# Build a short, consistently labelled country file for each of the four variants.
z=read('M4D/Four_models_by_location.csv')
for v in ['M1U','M1W','M2U','M2W']:
 h=z[z.Variant==v].copy()
 assert len(h)==58
 if v.startswith('M2'):h=h.drop(columns='Mean_rating')
 save(h,'M4D/'+v+'.csv')
print('Number of country and region results', len(z))

# Descriptive comparisons, generated once from the observed country tables.
def geography(folder):
    import csv, itertools
    from statistics import mean
    def load(name):
        with (folder/name).open(encoding="utf-8-sig",newline="") as f:
            return list(csv.DictReader(f))
    def save(name,rows,n):
        if len(rows)!=n: raise ValueError("Unexpected row count in "+name)
        with (folder/name).open("w",encoding="utf-8-sig",newline="") as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
    models=load("Four_models_by_location.csv")
    items=load("paired_items.csv" if (folder/"paired_items.csv").exists() else "item_rates.csv")
    ct=sorted({r["Country"] for r in models if r["Level"]=="Country"})
    rg=sorted({r["Region"] for r in models if r["Level"]=="Region"})
    if len(ct)!=50 or len(rg)!=7: raise ValueError("Incomplete geography")
    views,comparisons,regions=[],[],[]
    for label in ["M1","M2"]+["R"+str(i) for i in range(7,13)]:
        model=label in ("M1","M2")
        for endpoint in ("Agreement","Strong"):
            def readmode(w):
                if model:
                    rows=[r for r in models if r["Variant"]==label+w]
                    fld=endpoint+"_pct"
                else:
                    rows=[r for r in items if r["Item"]==label]
                    fld=("Agree" if endpoint=="Agreement" else "Strong")+("_unweighted_pct" if w=="U" else "_weighted_pct")
                if len(rows)!=58: raise ValueError("Incomplete "+label)
                return {r["Country"] if r["Level"]=="Country" else r["Region"]:(float(r[fld]),int(r["N"]),r["Region"]) for r in rows}
            U,W=readmode("U"),readmode("W")
            for tag in rg+["All"]:
                group=[c for c in ct if tag=="All" or U[c][2]==tag]
                for z in [U,W]:
                    if abs(z[tag][0]-mean(z[c][0] for c in group))>1e-8 or z[tag][1]!=sum(z[c][1] for c in group):
                        raise ValueError("Country mean mismatch for "+tag)
                regions.append(dict(Measure=label,Outcome=endpoint,Region=tag,Countries=len(group),N=U[tag][1],
                    U_pct=U[tag][0],W_pct=W[tag][0],Weight_change_pp=W[tag][0]-U[tag][0],
                    U_gap_vs_all50_pp=U[tag][0]-U["All"][0],W_gap_vs_all50_pp=W[tag][0]-W["All"][0]))
            for c in ct:
                region=U[c][2]
                others=[k for k in ct if U[k][2]==region and k!=c]
                row=dict(Measure=label,Outcome=endpoint,Country=c,Region=region,N=U[c][1],
                         U_pct=U[c][0],W_pct=W[c][0],Weight_change_pp=W[c][0]-U[c][0])
                for prefix,z in (("U_",U),("W_",W)):
                    val=z[c][0]
                    row[prefix+"rank50"]=1+sum(z[k][0]>val for k in ct)
                    row[prefix+"region_rank"]=1+sum(z[k][0]>val for k in others)
                    for ref,b in (("region",z[region][0]),("other_region_members",mean(z[k][0] for k in others)),
                                  ("all50",z["All"][0]),("other49",mean(z[k][0] for k in ct if k!=c))):
                        row[prefix+ref+"_pct"]=b
                        row[prefix+"gap_vs_"+ref+"_pp"]=val-b
                views.append(row)
            for c,k in itertools.combinations(ct,2):
                comparisons.append(dict(Measure=label,Outcome=endpoint,Country_A=c,Country_B=k,Region_A=U[c][2],Region_B=U[k][2],
                    N_A=U[c][1],N_B=U[k][1],U_A_pct=U[c][0],U_B_pct=U[k][0],U_A_minus_B_pp=U[c][0]-U[k][0],
                    W_A_pct=W[c][0],W_B_pct=W[k][0],W_A_minus_B_pp=W[c][0]-W[k][0]))
    save("Prevalence_countries.csv",views,800)
    save("Prevalence_regions.csv",regions,128)
    save("All_country_pairs.csv",comparisons,19600)

geography(r/"M4D")
