"""Create observed Tables.pdf in each model's output folder.
python observed_tables.py --input <M4D folder> --output <parts folder>
Uses pandas, numpy and reportlab. Optional M4A/flow.csv or M4D/flow.csv
with Step, Removed and Retained gives survey screening counts.
"""
from pathlib import Path
import argparse
from functools import lru_cache
import pandas as pd
import numpy as np
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase.pdfmetrics import stringWidth
from reportlab.lib.utils import simpleSplit
from reportlab.lib.colors import HexColor
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--input',type=Path,required=True)
p.add_argument('--output',type=Path,required=True)
a=p.parse_args()
def read(filename):
    tab=pd.read_csv(a.input/(filename+'.csv'))
    tab['area']=tab.Country.where(tab.Level=='Country',tab.Region)
    return tab
pr=read('Table1_profiles').set_index('area')
q=pr.loc['All']
mo=read('Four_models_by_location').set_index(['Variant','area'])
it=read('paired_items_by_age_gender').set_index(['area','AgeGroup','Gender','Item']).sort_index()
pair=read('paired_by_age_gender').set_index(['area','AgeGroup','Gender'])
mean=read('mean_by_age_gender').set_index(['area','AgeGroup','Gender'])
ages=sorted(set(pair.index.get_level_values(1))-{'All'})
ids=sorted(set(it.index.get_level_values(3)),key=lambda i:int(i[1:]))
names=['Intimate disclosure','Human-like interaction','Feeling less alone','Improved interactions','Less need to talk','Feeling understood']
ct=list(pr[pr.Level=='Country'].sort_values('Country').index)
rg=list(pr[pr.Level=='Region'].sort_values('Region').index)
grps=[(r,'All','All') for r in ['All']+rg]+[('All',t,'All')for t in ages]+[('All','All',g)for g in ['Female','Male']]
def title(g):
    if isinstance(g,tuple):g=next((s for s in g if s!='All'),'All')
    return 'All countries' if g=='All' else 'MENAAP' if g.startswith('Middle East') else g
ab=dict(zip(rg,['EAP','ECA','LAC','MENAAP','NA','SA','SSA']))
flow=next((pd.read_csv(path) for path in [a.input/'flow.csv',a.input.parent/'M4A'/'flow.csv']if path.exists()),None)
if flow is not None:assert flow.Retained.iloc[-1]==q.Eligible
n=lambda x:f'{x:,.0f}'
num=lambda x:f'{x:.2f}'
def pct(item,j=0):return item[('Agree','Strong')[j]+'_'+wt+'_pct']
def score(g):return f'{mean.loc[g,wt.title()]:.3f}'
@lru_cache(None)
def value(g,j=0):
    return np.mean([pct(it.loc[g+(id,)],j) for id in ids]) if m1 else pct(pair.loc[g],j)
def fmt(g):
    return [title(g),n(pair.loc[g,'N']),num(value(g)),num(value(g,1)),score(g)]
nav,teal,red,sl,wh,bg,hi,edge=map(HexColor,['#142F45','#08776F','#B14E29','#41586B','#FFFFFF','#EEF4F5','#DDF0EC','#BFCDD5'])
L,R,H=34,746,1010
def box(x,y,w,h,color):
    c.setFillColor(color);c.rect(x,H-y-h,w,h,stroke=0,fill=1)
def text(x,y,s,size=12,b=False,col=nav,rt=False,mw=712):
    s=str(s);f='Helvetica-Bold'if b else'Helvetica';w=stringWidth(s,f,size)
    if w>mw:size*=mw/w;w=mw
    c.setFillColor(col);c.setFont(f,size);c.drawString(x-(w if rt else 0),H-y,s)
def begin(i,t,sub):
    c.bookmarkPage('p'+str(i));c.addOutlineEntry(t,'p'+str(i))
    text(L,31,'ITHRA  /  DIGITAL WELLBEING  2026      /      OBSERVED RESPONSES',11,True,teal)
    text(R,31,code+'    /    '+wt.upper()+'    /    TABLES    '+str(i)+' OF 8',11,True,nav,True)
    box(L,43,712,1,nav)
    text(L,78,t,23,True)
    for j,s in enumerate(simpleSplit(sub,'Helvetica',12.8,712)):text(L,104+j*17,s,12.8,False,sl)
def end(*notes):
    box(L,908,712,1,teal)
    y=930
    for u in notes:
        for s in simpleSplit(u,'Helvetica',11.6,712):
            text(L,y,s,11.6,False,sl);y+=15
    assert y<=1006,(notes,y)
    c.showPage()
def tab(y,t,hd,rows,h=24,w=150,size=11.7,focus=(),first=False):
    if t:text(L,y,t,14,True,teal);y+=12
    cols=[L+6]+[L+w+(712-w)*i/(len(hd)-1)-6 for i in range(1,len(hd))]
    widths=[w-12]+[(712-w)/(len(hd)-1)-8]*(len(hd)-1)
    for j,r in enumerate([hd]+rows):
        assert len(r)==len(cols),(r,hd)
        tot=j==1 and first
        if j==0 or j%2==1 or tot:box(L,y,712,h,nav if j==0 else hi if tot else bg)
        for k,s in enumerate(r):
            text(cols[k],y+h/2+size*.34,s,size*.93 if j==0 else size,tot or j==0 or k in focus,wh if j==0 else teal if k in focus else nav,k>0,widths[k])
        y+=h
    box(L,y,712,.65,edge)
    assert y<901,(t,y)
    return y
def cohort():
    z=mo.loc[(code,'All')]
    begin(1,'Study population and observed outcomes',definition+' '+weighting)
    if flow is not None:
        rows=[[r.Step,n(r.Removed),n(r.Retained),num(100*r.Retained/flow.Retained.iloc[0])]for r in flow.itertuples()]
    else:rows=[['Eligible participants','0',n(q.Eligible),'100.00']]
    y=tab(149,'Participant selection',['Screen','Removed','Retained','% of initial'],rows,23,315)
    y=tab(y+36,'Observed ratings',['Available ratings','People','% of eligible'],[[s,n(v),num(100*v/q.Eligible)]for s,v in [('All six items',q.Complete),('Four or five items',q.Partial)]],22,315)
    lab=['Female','Male']+['Age_'+t for t in ages]+['Primary_lower','Secondary','Tertiary','Advanced_tertiary','Prefer_not_to_say']
    y=tab(y+36,'Participant characteristics',['Gender, age and education','People','% of eligible'],[[{'Primary_lower':'Primary or lower secondary','Secondary':'Secondary or equivalent','Advanced_tertiary':'Advanced tertiary','Prefer_not_to_say':'Preferred not to say'}.get(s,s.replace('_',' ')),n(q[s+'_n']),num(q[s+'_pct'])]for s in lab],21.8,315)
    tab(y+35,'Primary results',['Measure','Eligible','Agreement %','Strong %','Rating mean'],[['Item mean'if m1 else'At least four items',n(q.Eligible),num(z.Agreement_pct),num(z.Strong_pct),score(('All','All','All'))]],25,212,12,[2,3])
    end('Agreement includes ratings 3 and 4. Strong agreement requires 4. Each person rated at least four of six items. Missing ratings stay missing.',common,'The participant score is the mean of available ratings on the 1 to 4 scale. It is separate from both endorsement percentages.')
def profiles(j):
    keep=ct[j*25:j*25+25]
    begin(2+j,'Country profiles   /   '+keep[0]+' to '+keep[-1],'Alphabetical order. Counts, mean age and demographic percentages describe the unweighted sample. The last column uses the model weights.')
    rows=[]
    for g in keep:
        r=pr.loc[g]
        rows.append([g,ab[r.Region],n(r.Eligible),n(r.Complete),n(r.Partial),num(r.Age_mean),num(r.Female_pct),num(r['Age_18-24_pct']),num(r['Age_65-84_pct']),num(r.Tertiary_pct+r.Advanced_tertiary_pct),score((g,'All','All'))])
    tab(150,'Participant profile by country',['Country','Region','People','All six','Partial','Age','Female %','18-24 %','65-84 %','Higher %','Rating'],rows,26,140,11.5,[10])
    text(L,860,'“All six” counts participants with complete ratings. “Partial” counts those with four or five. Age is in years.',11.9,True)
    text(L,882,'Higher education includes tertiary and advanced tertiary qualifications. Rating is the average participant score.',11.7,False,sl)
    end('EAP = East Asia & Pacific. ECA = Europe & Central Asia. LAC = Latin America & Caribbean. NA = North America. SA = South Asia. SSA = Sub-Saharan Africa.',mena,'A smaller denominator gives less precision. Differences across countries can reflect differences in the composition of the sample.')
def region():
    begin(4,'Overall and regional estimates',definition+' '+weighting)
    gs=grps[:8]
    rows=[fmt(g)+[num(value(g)-value(gs[0])),num(value(g,1)-value(gs[0],1))] for g in gs]
    y=tab(149,'Outcome percentages and gaps from the overall mean',['Region','Eligible','Agree %','Strong %','Rating','Agree gap','Strong gap'],rows,25,182,11.8,[2,3],True)
    for j in range(2):
        rows=[[title(g)]+[num(pct(it.loc[g+(id,)],j))for id in ids]for g in gs]
        y=tab(y+36,('Agreement' if not j else 'Strong agreement')+' for each item (%)',['Region']+ids,rows,22.5,182,11.6,(),True)
    end('Gaps are percentage points calculated before rounding. Each regional average gives equal weight to its countries. The full comparison includes all countries.',mena,key)
def denoms():
    begin(5,'Item denominators and observed endorsements','Each item includes only the people who rated it. “Don’t know” answers (DK) are excluded for that item. Counts are raw headcounts, while the percentages give countries equal weight.')
    rows=[]
    for id,label in zip(ids,names):
        r=it.loc['All','All','All',id]
        rows.append([id+'    '+label,n(r.N),n(r.DK_n),n(r.Agree_n),num(pct(r)),n(r.Strong_n),num(pct(r,1))])
    y=tab(150,'Recorded ratings and endorsements',['Item','Valid','DK','Agree n','Agree %','Strong n','Strong %'],rows,29,195,12,[4,6])
    rows=[[title(g),n(pair.loc[g,'N'])]+[n(it.loc[g+(id,),'N']) for id in ids] for g in grps]
    tab(y+43,'Valid ratings by location, age and gender',['Group','Eligible']+ids,rows,26,173,11.8,(),True)
    end('Age and gender form separate breakdowns. The eligible column counts people before excluding item-specific DK responses.',weighting,mena)
def strat():
    begin(6,'Age and gender comparisons',definition+' Percentages describe separate age and gender groups. They do not adjust for other characteristics.')
    gs=[grps[0]]+grps[8:]
    rows=[fmt(g)+[n(pair.loc[g,'Countries_present'])] for g in gs]
    y=tab(145,'Observed outcomes by group',['Group','Eligible','Agree %','Strong %','Rating','Countries'],rows,23,155,11.9,[2,3],True)
    for j in range(2):
        rows=[[title(g)]+[num(pct(it.loc[g+(id,)],j))for id in ids]for g in gs]
        y=tab(y+34,('Agreement' if not j else 'Strong agreement')+' for each item (%)',['Group']+ids,rows,21,155,11.5,(),True)
    end('Only countries with data for a particular outcome contribute to its average. Some older age groups have few eligible respondents. Rating is the average participant score.',key)
def comparisons(j):
    order=sorted(ct,key=lambda g:-value((g,'All','All')))
    keep=order[j*25:j*25+25]
    begin(7+j,f'Country comparisons   /   Ranks {j*25+1} to {j*25+25}','Rank follows agreement in this model. Each gap compares the country percentage with its region or the mean of the other countries, in percentage points.')
    rows=[]
    for k,g in enumerate(keep):
        reg=pr.loc[g,'Region']
        v=lambda i:value((g,'All','All'),i)
        vals=[]
        for i in range(2):
            others=np.mean([value((u,'All','All'),i)for u in ct if u!=g])
            vals.extend([num(v(i)),f"{v(i)-value((reg,'All','All'),i):+.2f}",f'{v(i)-others:+.2f}'])
        rows.append([f'{j*25+k+1:02}    '+g,ab[reg],n(pr.loc[g,'Eligible'])]+vals)
    tab(151,'Country percentages and differences from comparison groups',['Rank and country','Region','People','Agree %','vs region','vs others','Strong %','vs region','vs others'],rows,26,165,11.8,[3,6])
    text(L,860,'Each regional mean includes the country in that row. The other-country mean excludes it.',12,True)
    text(L,883,'Positive values indicate a higher percentage than the comparison group. Regional abbreviations appear on pages 2 and 3.',11.7,False,sl)
    end(definition,weighting,'These comparisons are descriptive. Ranks reflect observed percentages and do not establish statistically significant differences.')
key='R7 intimate disclosure, R8 human-like interaction, R9 feeling less alone, R10 improved interactions, R11 less need to talk, R12 feeling understood.'
mena='MENAAP includes the Middle East, North Africa, Afghanistan and Pakistan.'
common='Country percentages receive equal weight within regions and overall. Counts remain unweighted.'
for code in ['M1U','M1W','M2U','M2W']:
    value.cache_clear()
    m1=code[1]=='1';wt='unweighted' if code[-1]=='U' else 'weighted'
    definition='Model 1 averages the six item percentages without classifying people.' if m1 else 'Model 2 counts people with at least four endorsements. Missing ratings add no endorsement.'
    weighting=('Unit weights give each respondent equal influence' if wt=='unweighted' else 'Survey weights apply')+' within countries. Each country counts equally.'
    dest=a.output/code/'output';dest.mkdir(parents=True,exist_ok=True)
    c=Canvas(str(dest/'Tables.pdf'),pagesize=(780,H),invariant=1,pageCompression=1)
    c.setTitle('Ithra 2026 | '+code+' | Observed results tables')
    cohort();profiles(0);profiles(1);region();denoms();strat();comparisons(0);comparisons(1);c.save()
