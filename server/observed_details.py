"""Produce only aggregate observed results, split by endpoint and weighting."""
from pathlib import Path
import numpy as np
import pandas as pd
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
from reportlab.lib.utils import simpleSplit
from reportlab.pdfbase.pdfmetrics import stringWidth

R=Path('recomputed')
D=R/'M4D'
items=['R'+str(i) for i in range(7,13)]
fields=['Q2026_LLMDEPENDr'+str(i) for i in range(7,13)]
descriptions=['Intimate disclosure','Human-like interaction','Feeling less alone','Improved interactions','Less need to talk','Feeling understood']
codes=['M1U','M1W','M2U','M2W']
def save(z,path):
    path.parent.mkdir(exist_ok=True,parents=True)
    pd.DataFrame(z).to_csv(path,index=False,encoding='utf-8-sig',float_format='%.13g')
def read(name):
    return pd.read_csv(D/(name+'.csv'))

raw=pd.read_csv("private.csv")
geo=pd.read_csv('countries.csv')
country=raw.QCOUNTRY.map(geo.set_index('Country_code').Country)
region=country.map(geo.set_index('Country').Region)
a=raw[fields].to_numpy()
valid=(a>=1)&(a<=4)
nv=valid.sum(axis=1)
s=raw.Q2023ET8_NEW
age=raw.QAGE.between(18,84)
yes=s.eq(1)
asked=age&yes
use=asked&(nv>=4)
w=raw.allwt.to_numpy()
assert len(raw)==40002 and raw.UniqueID.is_unique and not raw.UniqueID.isna().any()
assert use.sum()==32787 and (use&(nv==6)).sum()==30075
assert np.all(yes==(np.isnan(a).sum(1)==0)) and np.all(np.isnan(a[~yes]))
assert country.nunique()==50 and region.nunique()==7 and not (country.isna()|region.isna()).any()
assert np.all(np.isfinite(w)) and np.all(w>0)
allmask=np.ones(len(raw),bool)
nums=[len(raw),int(age.sum()),int(asked.sum()),int((asked&(nv>0)).sum()),int(use.sum())]
flow=pd.DataFrame({'Step':['All','Age 18-84','AI use confirmed','At least one rating','At least four ratings'],
                   'Removed':[0]+list(-np.diff(nums)),'Retained':nums})
save(flow,R/'M4A/flow.csv')
masks=[('Overall','All','All',allmask)]+[('Region',g,'All',(region==g).values) for g in sorted(region.unique())]
masks+=[('Country',region[country==c].iloc[0],c,(country==c).values) for c in sorted(country.unique())]
eligibility=[];missing=[];audit=[];pooled=[]
for level,g,c,idx in masks:
    sel=idx&use.to_numpy()
    eligibility.append(dict(Level=level,Region=g,Country=c,Start=idx.sum(),Screen_No=(idx&s.eq(2)).sum(),
        Screen_DK=(idx&s.eq(3)).sum(),Screen_blank=(idx&s.isna()).sum(),Yes=(idx&yes).sum(),
        Age_outside_among_yes=(idx&yes&~age).sum(),Age_eligible_yes=(idx&asked).sum(),
        All_DK=(idx&asked&(nv==0)).sum(),One_to_three=(idx&asked&(nv>0)&(nv<4)).sum(),
        Eligible=sel.sum(),Complete=(sel&(nv==6)).sum(),Partial=(sel&(nv<6)).sum()))
    wt=w[sel]; group=a[sel]
    audit.append(dict(Level=level,Region=g,Country=c,N=sel.sum(),Allwt_min=wt.min(),Allwt_max=wt.max(),
                      Sum_weights=wt.sum(),Kish_effective_N=wt.sum()**2/(wt@wt)))
    for k,item in enumerate(items):
        missing.append(dict(Level=level,Region=g,Country=c,Item=item,Survey_n=idx.sum(),
            Survey_blank=np.isnan(a[idx,k]).sum(),Survey_DK=(a[idx,k]==5).sum(),
            Eligible_n=sel.sum(),Valid_n=valid[sel,k].sum(),Eligible_DK=(group[:,k]==5).sum(),
            Eligible_blank=np.isnan(group[:,k]).sum()))
    for code in codes:
        weights=wt if code[-1]=='W' else np.ones_like(wt)
        base=dict(Model=code,Level=level,Region=g,Country=c)
        values=[]
        for k,item in enumerate(items+['At least four']):
            if k<6:
                take=valid[sel,k]; y=group[take,k]
                aa=y<=2;ss=y==1
            else:
                take=np.ones(len(group),bool)
                aa=(group<=2).sum(1)>=4;ss=(group==1).sum(1)>=4
            v=weights[take]
            pa=100*(aa@v)/v.sum();ps=100*(ss@v)/v.sum()
            if k<6:values.append([pa,ps])
            if k<6 or code.startswith('M2'):
                pooled.append(dict(**base,Measure=item,Valid_n=len(v),Agree_n=aa.sum(),Strong_n=ss.sum(),
                    Denominator_weight=v.sum(),Agree_weight=v@aa,Strong_weight=v@ss,Agree_pct=pa,Strong_pct=ps))
        if code.startswith('M1'):
            m=np.mean(values,axis=0)
            pooled.append(dict(**base,Measure='Mean of item rates',Valid_n=np.nan,Agree_pct=m[0],Strong_pct=m[1]))
eligibility=pd.DataFrame(eligibility)
missing=pd.DataFrame(missing)
pooled=pd.DataFrame(pooled)
assert (eligibility.Start==eligibility[['Screen_No','Screen_DK','Screen_blank','Age_outside_among_yes','All_DK','One_to_three','Eligible']].sum(axis=1)).all()
assert (missing.Eligible_n==missing.Valid_n+missing.Eligible_DK).all()
allitems=read('paired_items_by_age_gender')
allcases=read('paired_by_age_gender')
models=read('Four_models_by_location')
means=read('mean_by_age_gender')
comparison=read('All_country_pairs')
benchmarks=read('Prevalence_countries')
regions=read('Prevalence_regions')
sensitivity=pd.read_csv(R/'M4H/Observed_sensitivity.csv')
cuts=pd.read_csv(R/'M4H/Observed_thresholds.csv')
for code in codes:
    p=Path('parts')/code/'output'
    v=code[-1];definition=code[:2]
    flag='Weighted' if v=='W' else 'Unweighted'
    is_item=definition=='M1'
    def emit(z,n):save(z,p/(n+'.csv'))
    emit(flow,'M4A/flow')
    emit(eligibility,'M4A/eligibility_by_country')
    emit(eligibility[eligibility.Country.isin(['China','Australia','Germany'])],'M4A/three_countries')
    emit(missing,'M4B/Blanks_and_DK')
    emit(geo,'M4B/countries')
    emit([dict(Item=it,Description=desc,Original_code=k,Score=5-k if k<=4 else None,
               Agree=int(k<=2) if k<5 else None,Strong=int(k==1) if k<5 else None,
               Meaning=['Strongly agree','Somewhat agree','Somewhat disagree','Strongly disagree','Don\'t know'][k-1])
          for it,desc in zip(items,descriptions) for k in range(1,6)],'M4B/item_coding')
    emit(audit,'M4D/Provider_weight_audit')
    emit(read('Table1_profiles'),'M4D/Table1_by_region_country')
    model=models[models.Variant==code].dropna(axis=1,how='all')
    emit(model,'M4D/Prevalence')
    for lev in ['Country','Overall','Region']:
        emit(model[model.Level==lev],'M4D/prevalence_'+lev.lower())
    pooledsub=pooled[pooled.Model==code]
    emit(pooledsub,'M4D/pooled_counts_and_weight_sums')
    assert len(pooledsub)==406
    target=pooledsub[(pooledsub.Level=='Country')&(~pooledsub.Measure.isin(items))].set_index('Country')
    by_ct=model[model.Level=='Country'].set_index('Country').loc[target.index]
    assert np.allclose(target[['Agree_pct','Strong_pct']].values,by_ct[['Agreement_pct','Strong_pct']].values,atol=1e-8)
    assert abs(target.Agree_pct.mean()-model[model.Level=='Overall'].Agreement_pct.iloc[0])<1e-8
    for a0,pre in [(allitems,'item_rates'),(allcases,'classification_rates')]:
        if is_item and pre=='classification_rates':continue
        def own(z):
            cols=[c for c in z if not c.endswith('_pct') and not c.endswith('_pp')]
            z=z.copy()
            for ep in ['Agree','Strong']:z[ep+'_pct']=z[ep+'_'+flag.lower()+'_pct']
            return z[cols+['Agree_pct','Strong_pct']].assign(Weighting=flag)
        o=own(a0)
        emit(o,'M4D/'+pre+'_by_age_gender')
        emit(o[(o.AgeGroup=='All')&(o.Gender=='All')],'M4D/'+pre)
        emit(o[(o.AgeGroup!='All')&(o.Gender=='All')],'M4D/'+pre+'_age')
        emit(o[(o.AgeGroup=='All')&(o.Gender!='All')],'M4D/'+pre+'_gender')
    if is_item:
        emit(means[['Level','Country','Region','N','AgeGroup','Gender',flag]],'M4D/participant_mean_scores')
    else:
        emit(own(cuts),'M4H/Observed_thresholds')
    b=benchmarks[benchmarks.Measure==definition]
    emit(b.sort_values(['Outcome',v+'_rank50','Country']),'M4D/country_ranks_and_comparisons')
    emit(b[b.Country.isin(['Egypt','India','Nigeria'])],'M4D/Egypt_India_Nigeria_check')
    emit(regions[regions.Measure==definition],'M4D/region_benchmarks')
    for name,frame in [('Country_pairs',comparison),('Benchmarks',benchmarks),('Regional_rates',regions)]:
        z=frame[frame.Measure.isin([definition]+items)]
        z=z[[k for k in z if not k.startswith(('U_' if v=='W' else 'W_','Weight_change'))]]
        emit(z,'M4D/'+name)
    ss=sensitivity[sensitivity.Variant==code].dropna(axis=1,how='all')
    emit(ss,'M4H/Observed_sensitivity')
    emit(ss[ss.Level=='Overall'],'M4H/Overall_sensitivity')
    emit(b[['Country','Region','N','Outcome','U_pct','W_pct','Weight_change_pp']],'M4H/Weight_sensitivity')
    print(code, 'cohort, weighted sums, 50 countries and 7 regions checked.')
