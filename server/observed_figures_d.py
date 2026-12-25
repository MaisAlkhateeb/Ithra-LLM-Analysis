"""Rebuild observed M4D PDFs for M1U, M1W, M2U and M2W from aggregate survey summaries.
Usage: python observed_figures_d.py --input path/to/M4D --output path/to/parts
Dependencies: pandas, numpy, reportlab. No respondent files or remote services.
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase.pdfmetrics import stringWidth
from reportlab.lib.colors import HexColor,Color
from reportlab.lib.utils import simpleSplit

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--input',type=Path,default=Path('recomputed/M4D'))
parser.add_argument('--output',type=Path,default=Path('parts'))
args=parser.parse_args()
def read(name):
    a=pd.read_csv(args.input/(name+'.csv'))
    a['geo']=np.where(a.Level=='Country',a.Country,a.Region)
    return a
items=read('paired_items_by_age_gender')
pairs=read('paired_by_age_gender')
models=read('Four_models_by_location')
ids=['R'+str(i) for i in range(7,13)]
labels=['Intimate disclosure','Human-like interaction','Feeling less alone','Improved interactions','Less need to talk','Feeling understood']
agelist=sorted(set(pairs.AgeGroup)-{'All'})
assert len(agelist)==6 and len(models)==232 and len(items)==7308 and len(pairs)==1218
def group(r):
    return r.AgeGroup if r.Gender=='All' else r.Gender
obs={(group(r),r.geo,r.Item):r for r in items.itertuples() if r.AgeGroup=='All' or r.Gender=='All'}
tot={(group(r),r.geo):r for r in pairs.itertuples() if r.AgeGroup=='All' or r.Gender=='All'}
assert len(obs)==58*9*6 and len(tot)==58*9
m={(r.Variant,r.geo):r for r in models.itertuples()}
assert tot['All','All'].N==models.loc[models.Level.eq('Overall'),'N'].max()
older=pairs.query("Level=='Country' and Gender=='All' and AgeGroup=='65-84'")
old_n=int(older.N.gt(0).sum())
assert tot['65-84','All'].Countries_present==old_n
few=int(older.N.between(1,4).sum())
cardinals=['None','One','Two','Three','Four','Five','Six','Seven','Eight','Nine','Ten']
few_text=cardinals[few] if few<len(cardinals) else str(few)
few_verb='has' if few==1 else 'have'
geo_order=pairs[(pairs.Level=='Country') & (pairs.Gender=='All') & (pairs.AgeGroup=='All')]
country_region=dict(zip(geo_order.Country,geo_order.Region))
area_names={x:x for x in set(country_region.values())}
area_names.update({'All':'All countries','Middle East, North Africa, Afghanistan & Pakistan':'MENAAP','UAE':'United Arab Emirates'})
def area(x):return area_names.get(x,x)
def pct(r,k=0):
    return getattr(r,('Agree','Strong')[k]+'_'+weight+'_pct')
def rate(geo,k=0,grp='All'):
    if itemmodel:
        return np.mean([pct(obs[grp,geo,id],k) for id in ids])
    return pct(tot[grp,geo],k)
def metric(q):return 'n/a' if not np.isfinite(q) else f'{q:.1f}'
def vals(grp,geo):
    return [obs[grp,geo,id] for id in ids]
ink,teal,rust,grey,white,grid,light,pale=map(HexColor,['#142F45','#08776F','#B14E29','#425C71','#FFFFFF','#CFDBDF','#F0F5F6','#DEEFEA'])
palette=list(map(HexColor,['#F0F6F6','#D9ECEA','#B9DFDA','#8CC8BF','#63B6AB','#36817E','#1E6B70','#115466','#123F57','#142F45']))
def color(v):
    if not np.isfinite(v):return (HexColor('#EDEEEF'),grey)
    return palette[min(9,int(v//10))],white if v>=50 else ink
W=850
L,R=32,W-32
def txt(x,y,s,size=11,b=False,cl=ink,align=0,mw=None):
    s=str(s)
    f='Helvetica-Bold' if b else 'Helvetica'
    sw=stringWidth(s,f,size)
    if mw and sw>mw:size*=mw/sw;sw=mw
    x-=align*sw
    assert x>16 and x+sw<W-16,(s,x,sw)
    c.setFillColor(cl);c.setFont(f,size);c.drawString(x,H-y,s)
def mid(x,y,s,size=11,b=False,cl=ink,mw=None):txt(x,y,s,size,b,cl,.5,mw)
def right(x,y,s,size=11,b=False,cl=ink,mw=None):txt(x,y,s,size,b,cl,1,mw)
def box(x,y,w,h,col):
    c.setFillColor(col);c.rect(x,H-y-h,w,h,stroke=0,fill=1)
def line(x,y,u,v,col=grid,s=.65):
    c.setStrokeColor(col);c.setLineWidth(s);c.line(x,H-y,u,H-v)
def dot(x,y,col=teal,sz=3):
    c.setFillColor(col);c.circle(x,H-y,sz,stroke=0,fill=1)
def doc(name,h):
    global c,H
    H=h
    c=Canvas(str(dest/(name+'.pdf')),pagesize=(W,h),pageCompression=1,invariant=1)
    c.setTitle('Ithra 2026 | '+code+' | '+name.replace('_',' '))
    c.setAuthor('Ithra analysis')
def start(role,title,sub,page='',legend=False):
    txt(L,29,'ITHRA   /   2026      /      M4D    /    '+role.upper(),10.7,True,teal)
    right(R,29,code+'    /    '+('ITEMS' if itemmodel else 'FOUR OF SIX')+'    /    '+weight.upper()+('    /    '+page if page else ''),10.7,True,ink)
    line(L,40,R,40,ink,1.1)
    txt(L,70,title,22,True,mw=550 if legend else 780)
    if legend:
        for j,col in enumerate(palette):box(R-186+18*j,51,18,9,col)
        for j in [0,25,50,75,100]:mid(R-186+1.8*j,73,str(j)+'%',9,False,grey)
    txt(L,93,sub,11.6,False,grey,mw=785)
def finish(*notes):
    y=H-76
    line(L,y,R,y,teal,1)
    for j,t in enumerate(notes):
        txt(L,y+17+j*14.5,t,10.6,False,grey,mw=785)
    c.showPage()
def defs():
    return ('Each item uses its valid ratings. The mean weights all six items equally. Agreement includes 3 and 4. Strong agreement requires 4.' if itemmodel else
        'A person meets the rule with four or more qualifying ratings. All eligible users count in the denominator, including partial responders.')
def foot():
    return ('Respondents receive equal weight within countries.' if weight=='unweighted' else 'Survey weights apply within countries.')+' Each country with valid data counts equally in region and overall averages.'
regionsnote='MENAAP covers the Middle East, North Africa, Afghanistan and Pakistan. The study uses seven regions.'
def draw_scale(y,h,x,w):
    for v in range(0,101,25):
        mid(x+v*w/100,y-7,str(v)+'%',9.4,False,grey);line(x+v*w/100,y,x+v*w/100,y+h)
def barpair(x,y,w,a,b,height=7):
    if np.isfinite(a):
        box(x,y-height-1,w*a/100,height,teal);box(x,y+1,w*b/100,height,rust)
def first():
    base=tot['All','All'];a=rate('All');b=rate('All',1)
    doc('Figure_1_item_agreement',568)
    start('Figure 1','Agreement with each relational item' if itemmodel else 'Agreement with at least four of the six items',
        (f'Across 50 countries, item percentages averaged {a:.2f}% for agreement and {b:.2f}% for strong agreement.' if itemmodel else f'Across 50 countries, {a:.2f}% met the agreement rule and {b:.2f}% met the strong agreement rule.'))
    rows=[(i+'   '+l,r)for i,l,r in zip(ids,labels,vals('All','All'))] if itemmodel else [(area(g),tot['All',g]) for g in ['All']+regions]
    h=294/len(rows)
    txt(32,127,'Item and short description' if itemmodel else 'Study region',10.7,True)
    for x,t,cl in [(542,'Agree',teal),(599,'Strong',rust),(665,'Agree n',ink),(736,'Strong n',ink),(812,'Valid n'if itemmodel else 'Eligible n',ink)]:
        right(x,127,t,10.5,True,cl)
    for j in range(len(rows)):
        if j%2==0:box(L,140+h*j,786,h,light)
    draw_scale(140,294,223,244)
    for j,(name,r) in enumerate(rows):
        y=140+(j+.5)*h
        txt(37,y+4,name,11.4,True,mw=174)
        barpair(223,y,244,pct(r),pct(r,1),8)
        for x,s,cl in [(542,f'{pct(r):.2f}%',teal),(599,f'{pct(r,1):.2f}%',rust),(665,f'{r.Agree_n:,}',ink),(736,f'{r.Strong_n:,}',ink),(812,f'{r.N:,}',ink)]:
            right(x,y+4,s,11.1,x<600,cl)
    line(L,434,R,434)
    txt(L,460,'Agreement includes ratings 3 and 4. Strong agreement requires 4. The counts are unweighted totals.',11.7,True)
    finish(defs(),foot(),'“Don’t know” supplies no endorsement. Percentages average countries and can differ from pooled counts divided by the total.' if itemmodel else regionsnote)
    c.save()
def heatcell(x,y,w,h,v,label,bold=False,sz=10.1,sub=''):
    col,tc=color(v)
    box(x+.35,y+.3,w-.7,h-.6,col);mid(x+w/2,y+h/2+sz*.34-(6 if sub else 0),label,sz,bold,tc)
    if sub:mid(x+w/2,y+h/2+9,sub,9.3,False,tc)
def header(y):
    box(L,y,786,25,ink)
    mid(52,y+16,'Rank',9.8,True,white);txt(75,y+16,'Country or region',10.1,True,white)
    right(257,y+16,'Eligible n',10,True,white)
    if itemmodel:
        for j in range(2):
            x0=265+j*278
            mid(x0+137,y-8,['Agreement (%)','Strong agreement (%)'][j],11.2,True,[teal,rust][j])
            for k,s in enumerate(ids+['Mean']):mid(x0+39.2*(k+.5),y+16,s,10,True,white)
    else:
        for x,t in [(320,'Agree n'),(393,'Strong n')]:right(x,y+16,t,10.3,True,white)
        mid(716,y+16,'Agree (%)',10.3,True,white);mid(785,y+16,'Strong (%)',10.3,True,white)
        for k in range(5):mid(424+59*k,y+16,str(25*k)+'%',9.6,False,white)
        mid(551,y-8,'Agreement in teal   /   Strong agreement in rust',10.5,True,grey)
def tabrow(y,h,idx,g,grp='All',rank=None):
    total=g not in country_region;r=tot[grp,g]
    if total or idx%2==0:box(L,y,786,h,pale if total else light)
    cy=y+h/2+3.5
    if rank: mid(52,cy,rank,9.7,False,grey)
    txt(75 if not total else 39,cy,area(g),10.2,total,ink,mw=135 if not total else 163)
    right(257,cy,f'{r.N:,}'+('*' if 0<r.N<5 else ''),10.3,total,rust if 0<r.N<5 else ink)
    if itemmodel:
        inputs=vals(grp,g)
        for j in range(2):
            x0=265+j*278
            for k,b in enumerate(inputs+[None]):
                v=pct(b,j) if b else rate(g,j,grp)
                heatcell(x0+k*39.2,y,39.2,h,v,metric(v),total or k==6,10.25)
    else:
        a,b=pct(r),pct(r,1)
        for x,s in [(320,r.Agree_n),(393,r.Strong_n)]:right(x,cy,f'{s:,}'if r.N else 'n/a',10.3,total)
        for k in range(5):line(428+k*62,y,428+k*62,y+h,grid,.5)
        if r.N:
            line(424+2.36*b,y+h*.5,424+2.36*a,y+h*.5,grey,.8)
            dot(424+2.36*a,y+h*.5,teal,3.5)
            box(424+2.36*b-2.5,y+h*.5-2.5,5,5,rust)
        heatcell(683,y,66,h,a,metric(a),True,10.6);heatcell(752,y,66,h,b,metric(b),True,10.6)
    if total:line(L,y,R,y,teal,1.05)
def countrychart(mode):
    heat=mode=='heat';rank=mode=='rank';regional=mode=='region'
    doc({'heat':'Agreement_heatmaps','rank':'Figure_A_global_ranking','region':'Figure_B_countries_by_region'}[mode],1150 if not rank else 1030)
    grps=['All','Male','Female']+agelist if heat else ['All']
    for i,grp in enumerate(grps):
        if heat:
            ttl='All eligible AI users' if grp=='All' else grp+' respondents' if grp in ['Male','Female'] else 'Ages '+grp
            k=tot[grp,'All']
            start('Agreement by group',ttl,f'{k.N:,} eligible participants across {k.Countries_present} countries with data. Country ranks follow agreement in the full eligible sample.',f'{i+1:02d} / 09',True)
        else:
            start('Figure A' if rank else 'Figure B','Agreement across 50 countries'if rank else'Countries ranked within seven regions',
                'Countries are ordered by '+('mean agreement across all six items.' if itemmodel else 'the share agreeing with at least four items.')+' Strong agreement is shown separately.',legend=True)
        header(125)
        seq=[('All',None)] if not heat else [('All',None)]+[(r,None) for r in regions]
        if regional:
            for r in regions:seq+=[(r,None)]+[(q,j+1) for j,q in enumerate([s for s in cts if country_region[s]==r])]
        else:seq+=[(q,j+1)for j,q in enumerate(cts)]
        assert len(seq)==(51 if rank else 58)
        h=(H-235)/len(seq)
        for j,(q,pos) in enumerate(seq):tabrow(150+j*h,h,j,q,grp,pos)
        line(L,H-85,R,H-85)
        note='R7 disclosure, R8 human-like interaction, R9 less alone, R10 improved interactions, R11 less need to talk, R12 feeling understood.' if itemmodel else 'Agreement requires ratings of 3 or 4 and strong agreement requires 4. Counts are raw totals. “Don’t know” adds no endorsement.'
        last='n/a means no valid denominator. * Fewer than five eligible participants. Interpret small groups cautiously. Ranks are descriptive.' if grp=='65-84' else regionsnote if not rank else 'Ranks describe survey responses. Small differences in rank need not reflect meaningful differences in the population.'
        finish(note,defs(),foot(),last)
    c.save()
def population():
    doc('Agreement_by_region_age_gender',1000)
    entries=[('All','All')]+[(g,'All')for g in regions]+[('All',a)for a in agelist+['Male','Female']]
    for k in range(2):
        t=['Agreement','Strong agreement'][k]
        start('Region, age and gender',t+' by group',
            ('Ratings of 3 or 4 count as agreement.' if not k else 'Only ratings of 4 count as strong agreement.')+' Counts are unweighted. Each age or gender row covers all participating countries with data.',f'0{k+1} / 02',itemmodel)
        box(L,115,786,27,ink)
        txt(39,133,'Group',11,True,white);right(230,133,'Eligible n',11,True,white)
        if itemmodel:
            for j,id in enumerate(ids):mid(239+96.5*(j+.5),133,id,11,True,white)
        else:
            right(315,133,'Met rule',11,True,white)
            for v in range(5):mid(350+v*91,133,str(v*25)+'%',10.4,True,white)
            right(802,133,'Strong (%)' if k else 'Agree (%)',10.5,True,white)
        y=142
        for j,(g,grp) in enumerate(entries):
            if j in [1,8,14]:
                txt(39,y+20,{1:'STUDY REGION',8:'AGE IN YEARS',14:'GENDER'}[j],10.7,True,teal);y+=27
            r=tot[grp,g]
            if j%2==0:box(L,y,786,42,light)
            txt(39,y+25,area(g) if grp=='All' else grp,11.3,j==0,mw=147)
            right(230,y+25,f'{r.N:,}',11.3,True)
            if itemmodel:
                for a,b in enumerate(vals(grp,g)):
                    n=b.Strong_n if k else b.Agree_n
                    heatcell(239+96.5*a,y,96.5,42,pct(b,k),f'{pct(b,k):.2f}%',True,11.4,f'{n:,} / {b.N:,}')
            else:
                right(315,y+25,f'{r.Strong_n if k else r.Agree_n:,}',11.3,True)
                for v in range(5):line(350+91*v,y,350+91*v,y+42)
                box(350,y+15,364*pct(r,k)/100,12,rust if k else teal)
                right(802,y+25,f'{pct(r,k):.2f}%',12,True,rust if k else teal)
            y+=42
        line(L,y,R,y)
        finish('Each cell shows the mean country percentage. Underneath are the raw count meeting the threshold and the valid count.' if itemmodel else defs(),
               foot(),regionsnote,f'At ages 65 to 84, {old_n} countries contribute. {few_text} {few_verb} fewer than five eligible users in this age group. Interpret their estimates cautiously.')
    c.save()
def comparison():
    doc('Prevalence_comparison',1090)
    for k in range(2):
        head=['Agreement','Strong agreement'][k]
        start('Country comparisons',head+' relative to other countries',
              'Gaps are percentage points above or below the comparison mean. The regional average includes this country. The other 49 exclude it.',f'0{k+1} / 02')
        box(L,116,786,26,ink)
        txt(39,133,'Country',10.5,True,white)
        for x,t in [(210,'Eligible n'),(281,'Country %'),(357,'Region %'),(428,'Other 49 %'),(737,'Region gap'),(807,'Other gap')]:
            right(x,133,t,10.3,True,white)
        for p in range(-40,41,20):mid(547+2.31*p,133,str(p),9.4,True,white)
        for j,g in enumerate(cts):
            y=142+j*17
            if j%2==0:box(L,y,786,17,light)
            q=rate(g,k);r=rate(country_region[g],k);o=np.mean([rate(b,k) for b in cts if b!=g])
            txt(39,y+12,area(g),10.6,False,ink,mw=124)
            right(210,y+12,f'{tot["All",g].N:,}',10.4)
            for x,v in [(281,q),(357,r),(428,o)]:right(x,y+12,f'{v:.2f}',10.5,x==281)
            for p in range(-40,41,20):line(547+2.31*p,y,547+2.31*p,y+17,grey if p==0 else grid)
            for a,b in enumerate([q-r,q-o]):
                assert abs(b)<40
                col=[teal,rust][a]
                right([737,807][a],y+12,f'{b:+.2f}',10.5,True,col)
                xx=547+2.31*b
                line(547,y+5.5+a*6,xx,y+5.5+a*6,col,1.6)
                dot(xx,y+5.5+a*6,col,2.4)
        line(L,992,R,992)
        finish('Teal compares each country with its own region. Rust compares it with all other surveyed countries. Gaps use unrounded values.',defs(),foot(),'Both pages use the agreement ranking. The differences are descriptive. Small samples yield less precise estimates.')
    c.save()
for code in ['M1U','M1W','M2U','M2W']:
    itemmodel=code[1]=='1'
    weight='unweighted' if code[2]=='U' else 'weighted'
    cts=sorted(country_region,key=lambda g:-rate(g))
    regions=sorted(set(country_region.values()),key=lambda g:-rate(g))
    for s in ['All']+regions+cts:
        assert np.allclose([rate(s),rate(s,1)],[m[code,s].Agreement_pct,m[code,s].Strong_pct])
    dest=args.output/code/'output'/'M4D'
    dest.mkdir(parents=True,exist_ok=True)
    first();population()
    for typ in ['rank','region','heat']:countrychart(typ)
    comparison()
    print(code,'six M4D PDFs prepared')
