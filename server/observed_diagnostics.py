"""Render model-specific reliability, dimensionality and observed sensitivity reports from aggregate CSVs."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor,Color
from reportlab.pdfbase import pdfmetrics as pm
from reportlab.pdfbase.ttfonts import TTFont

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
    txt(W-30,31,f'{code}    /    {note}    /    {phase}    •    {seq}',10.5,True,muted,'R')
    txt(30,66,title,23,True,maxw=W-60)
    txt(30,90,sub,12,False,muted,maxw=W-60)
def foot(result,detail):
    line(30,H-76,W-30,H-76)
    txt(30,H-49,result,12.6,True,navy,maxw=W-60)
    txt(30,H-26,detail,10.8,False,muted,maxw=W-60)
    p.showPage()
def table(y,rh,widths,header,rows,selected=None,fs=11.5):
    for i,row in enumerate([header]+rows):
        top=y+rh*i
        strong=(i==0 or i==selected)
        rect(30,top,sum(widths),rh,navy if i==0 else '#D2ECE9' if strong else pale if i%2 else white)
        x=30
        for k,(w,val) in enumerate(zip(widths,row)):
            txt(x+(7 if k==0 else w/2),top+rh*.5+fs*.33,val,fs,strong or k==0,white if i==0 else navy,'L' if k==0 else 'C',w-6)
            x+=w
    line(30,top+rh,x,top+rh)

def ribbon(data):
    w=804/len(data)
    for i,(label,val) in enumerate(data):
        x=30+i*w
        rect(x,111,w-2,63,pale)
        txt(x+12,132,label,11.5,True,muted)
        txt(x+12,160,val,20,True,teal)
def reliability():
    a=pd.read_csv(out/'reliability.csv').iloc[0]
    f=pd.read_csv(out/'item_diagnostics.csv').sort_values('Item',key=lambda x:x.str[1:].astype(int))
    assert f.Item.tolist()==['R'+str(i) for i in range(7,13)]
    q=pd.read_csv(out/'parallel_analysis.csv').sort_values('Rank')
    c=pd.read_csv(out/'country_alpha.csv').sort_values('Raw_alpha',ascending=False).reset_index(drop=True)
    assert a.Complete==c.Complete.sum() and len(c)==a.Countries
    assert a.Weighting==weight and a.Coding==('Binary' if binary else 'Ordinal')
    assert np.allclose(q.Eigenvalue.sum(),len(f)) and q.Permutations.nunique()==1
    assert np.array_equal(q.Above_P95,q.Eigenvalue>q.Null_P95)
    openpdf('reliability_and_dimension',864,576)
    metric='binary agreement indicators' if binary else 'four-category ratings'
    head(1,'Observed responses','Internal consistency and dimensionality',f'{a.Complete:,} people in {a.Countries} countries answered all six items. These estimates use their six {metric}.')
    ribbon([('Raw alpha',f'{a.Raw_alpha:.3f}'),('Latent omega',f'{a.Latent_omega:.3f}'),('Residual RMS',f'{a.RMSR:.3f}'),('Dimensions retained',str(q.Above_P95.sum()))])
    txt(30,208,'Item diagnostics',14.5,True);txt(514,208,'Parallel analysis',14.5,True)
    rows=[[row.Item+'   '+labels[i],f'{row.Item_rest_r:.3f}',f'{row.Loading:.3f}',f'{row.Alpha_if_removed:.3f}'] for i,row in enumerate(f.itertuples())]
    table(228,32,[195,82,71,108],['Item','Item-rest r','Loading','Alpha if omitted'],rows,fs=11.2)
    txt(31,473,'Item-rest r correlates each item with the sum of the other five.',10.7,False,muted)
    xs=np.linspace(548,822,len(q));ymax=np.ceil(q.Eigenvalue.max())
    yy=lambda val:438-174*val/ymax
    for k in range(int(ymax)+1):
        line(545,yy(k),824,yy(k));txt(536,yy(k)+4,str(k),10.3,False,muted,'R')
    for i,k in enumerate(q.Rank):txt(xs[i],454,k,10.5,False,muted,'C')
    txt(685,474,'Eigenvalue rank',10.8,True,muted,'C')
    for n,(name,col,arr) in enumerate([('Observed',teal,q.Eigenvalue),('Shuffled 95th percentile',rust,q.Null_P95)]):
        x=522+n*120;line(x,232,x+18,232,col,2);dot(x+9,232,3.2,col);txt(x+24,236,name,10.8,True,col)
        prev=None
        for x,value in zip(xs,arr):
            y=yy(value)
            if prev:line(*prev,x,y,col,2)
            dot(x,y,3.4,col);prev=(x,y)
    txt(xs[0]+9,yy(q.Eigenvalue.iloc[0])-5,f'{q.Eigenvalue.iloc[0]:.3f}',10.5,True,teal)
    raised=int((f.Alpha_if_removed>a.Raw_alpha).sum())
    result='No omission raised alpha.' if not raised else f'Omitting {raised} of the items individually raised alpha.'
    result+=f' Omega and the one-factor residuals use {a.Correlation.lower()} correlations.'
    detail=f'Each of {q.Permutations.iloc[0]} draws independently shuffled each item column. '
    detail+=('Weights stayed with respondents as the weighted frequency tables were rebuilt.' if weighted else 'At each rank, the benchmark is the 95th percentile of the shuffled eigenvalues.')
    foot(result,detail)
    head(2,'Complete responses by country','How consistent were the six items within each country?',f'Raw alpha uses the {metric} of complete respondents in each country. The vertical reference is the pooled alpha.')
    lo=np.floor(c.Raw_alpha.min()*10)/10;hi=min(1,np.ceil(max(c.Raw_alpha.max(),a.Raw_alpha)*10)/10)
    n=(len(c)+1)//2
    for block in range(2):
        x=30+410*block
        xx=lambda value:x+180+(value-lo)/(hi-lo)*153
        rect(x,111,394,21,navy)
        for pos,label,al in [(6,'Country','L'),(163,'N','R'),(256,'Raw alpha','C'),(386,'Alpha','R')]:txt(x+pos,125,label,10.6,True,white,al)
        rh=337/n
        for i in range(n):
            if i%2==0:rect(x,133+i*rh,394,rh,pale)
        line(xx(a.Raw_alpha),133,xx(a.Raw_alpha),470,rust,.9)
        for i,row in enumerate(c.iloc[block*n:(block+1)*n].itertuples()):
            y=133+(i+.5)*rh
            txt(x+6,y+3.4,row.Country,10.0,False,navy,'L',125)
            txt(x+163,y+3.4,f'{row.Complete:,}',10.0,False,navy,'R')
            line(xx(lo),y,xx(row.Raw_alpha),y,'#9AC6BD',1.2);dot(xx(row.Raw_alpha),y,2.75,teal)
            txt(x+386,y+3.4,f'{row.Raw_alpha:.3f}',10.2,True,navy,'R')
        for val in np.linspace(lo,hi,5):txt(xx(val),485,f'{val:.3f}',9.6,False,muted,'C')
    foot(f'Country alpha ranged from {c.Raw_alpha.min():.3f} to {c.Raw_alpha.max():.3f}. The pooled estimate was {a.Raw_alpha:.3f}.','N counts respondents who answered all six items. Country differences in alpha alone cannot establish measurement equivalence.')
    p.save()
def sensitivity(root):
    allh=pd.read_csv(root/'M4H'/'Observed_sensitivity.csv')
    h=allh[allh.Variant==code]
    a=h[h.Level=='Overall'].iloc[0]
    areas=h[h.Level=='Region'].sort_values('Region')
    overall=pd.read_csv(root/'M4D'/'Four_models.csv').set_index('Variant')
    assert np.isclose(a.Agreement_pct_eligible,overall.loc[code].Agreement_pct)
    openpdf('Observed_sensitivity',864,576)
    desc='The primary classification requires at least four observed endorsements.' if binary else 'Agreement averages the six item percentages.'
    head(1,'Observed sensitivity','What changed when all six answers were required?',desc+' Each country has equal influence under both sample definitions.')
    ribbon([('Eligible respondents',f'{a.N_eligible:,}'),('Complete respondents',f'{a.N_complete:,}'),('Excluded from this check',f'{a.N_eligible-a.N_complete:,}'),('Agreement change',f'{a.Change_agreement_pp:+.2f} pp')])
    txt(30,205,'Agreement and strong agreement by region',14.6,True)
    txt(834,205,'Change = complete minus eligible, in percentage points (pp)',10.9,False,muted,'R')
    def row(label,s):
        return [label,f'{int(s.N_eligible):,}',f'{s.N_complete:,}',f'{s.Agreement_pct_eligible:.2f}',f'{s.Agreement_pct_complete:.2f}',f'{s.Change_agreement_pp:+.2f}',f'{s.Strong_pct_eligible:.2f}',f'{s.Strong_pct_complete:.2f}',f'{s.Change_strong_pp:+.2f}']
    rows=[row(s.Region.replace('Middle East, North Africa, Afghanistan & Pakistan','MENA, Afghanistan & Pakistan'),s) for s in areas.itertuples()]
    rows.append(row('All countries',a))
    table(220,26,[190,73,77,79,82,61,85,93,64],['Region','Eligible N','Full N','Agree %','Full %','Change','Strong %','Full %','Change'],rows,len(rows),10.8)
    txt(30,477,'“Full” denotes complete respondents. MENA stands for the Middle East and North Africa. Both changes use unrounded percentages.',10.8,False,muted)
    result=f'Strong agreement changed from {a.Strong_pct_eligible:.2f}% to {a.Strong_pct_complete:.2f}% ({a.Change_strong_pp:+.2f} pp).'
    if not binary:result+=f' Mean rating changed from {a.Mean_rating_eligible:.3f} to {a.Mean_rating_complete:.3f}.'
    foot(result,'The samples overlap. These changes describe the effect of excluding partial responses and do not establish the direction of any bias.')
    if binary:
        q=pd.read_csv(root/'M4H'/'Observed_thresholds.csv')
        q=q[q.Level=='Overall'].sort_values('Min_agreements').reset_index(drop=True)
        pt=q.index[q.Primary].item()
        agree=q['Agree_'+weight.lower()+'_pct'];strong=q['Strong_'+weight.lower()+'_pct']
        assert np.isclose(agree.iloc[pt],a.Agreement_pct_eligible) and (q.N==a.N_eligible).all()
        head(2,'Observed sensitivity   /   Classification','How much does the threshold matter?',f'All {a.N_eligible:,} eligible respondents enter every comparison. Only observed endorsements count toward the required number.')
        for x,label,col in [(32,'Agreement',teal),(170,'Strong agreement',rust)]:
            rect(x,116,13,10,col);txt(x+19,126,label,11.8,True,col)
        txt(834,126,'Minimum number of endorsements     /     Percentage of eligible respondents',11,True,muted,'R')
        for i,v in enumerate(q.Min_agreements):
            y=151+51*i
            if i==pt:rect(30,y-2,804,50,pale)
            txt(43,y+26,f'At least {v}'+('   •   Primary' if i==pt else ''),12,True)
            for j,(values,col) in enumerate([(agree,teal),(strong,rust)]):
                val=values.iloc[i];y0=y+5+20*j
                rect(198,y0,570,14,'#E2ECEF')
                rect(198,y0,5.7*val,14,col)
                txt(822,y0+11,f'{val:.2f}%',11.4,True,col,'R')
        line(198,463,768,463)
        for v in range(0,101,20):txt(198+5.7*v,480,f'{v}%',10,False,muted,'C')
        foot(f'The primary rule required at least {q.Min_agreements.iloc[pt]} of six endorsements. Agreement was {agree.iloc[pt]:.2f}% and strong agreement was {strong.iloc[pt]:.2f}%.','Agreement includes somewhat or strongly agree. The separate strong agreement rule counts only strongly agree. Country rates are averaged equally.')
    else:
        d=pd.read_csv(root/'M4D'/'Four_models_by_location.csv')
        d=d[(d.Model==1)&(d.Level=='Country')]
        y=d.pivot(index='Country',columns='Variant',values='Agreement_pct')
        y['Weight_shift']=y.M1W-y.M1U
        y=y.join(h[h.Level=='Country'].set_index('Country')[['N_eligible','N_complete','Change_agreement_pp']])
        top=y.loc[y.Weight_shift.abs().nlargest(10).index]
        head(2,'Observed sensitivity   /   Weighting','Where did the provider weights matter most?',f'These ten countries had the largest absolute changes in mean item agreement among the {len(y)} countries, using the full eligible sample.')
        rows=[[name,f'{int(s.N_eligible):,}',f'{s.M1U:.2f}',f'{s.M1W:.2f}',f'{s.Weight_shift:+.2f}',f'{s.Change_agreement_pp:+.2f}'] for name,s in top.iterrows()]
        table(120,28,[194,89,122,124,130,145],['Country','Eligible N','Unit %','Weighted %','Weight shift (pp)','Complete shift (pp)'],rows,fs=11.6)
        txt(30,454,'Weight shift subtracts the unit-weight percentage from the allwt percentage while keeping the eligible sample fixed.',11.1,False,muted)
        txt(30,474,'Complete shift compares complete respondents with the eligible sample using '+('allwt.' if weighted else 'unit weights.'),11.1,False,muted)
        unit=overall.loc['M1U'].Agreement_pct;wt=overall.loc['M1W'].Agreement_pct
        foot(f'With equal country contributions, agreement moved from {unit:.2f}% to {wt:.2f}% ({wt-unit:+.2f} pp) after weighting.','Within each country, each item uses its own valid responses. The country result is the mean of its six agreement percentages.')
    p.save()
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    for code in ('M1U','M1W','M2U','M2W'):
        binary=code.startswith('M2');weighted=code.endswith('W')
        weight='Weighted' if weighted else 'Unweighted'
        note=('Binary agreement' if binary else 'Ordinal ratings')+'    /    '+('Weighted with allwt' if weighted else 'Unweighted')
        phase='M4E';out=args.output/code/'output'/phase
        reliability()
        phase='M4H';out=args.output/code/'output'/phase
        out.mkdir(exist_ok=True,parents=True)
        sensitivity(args.input)
        print(code,'M4E and M4H reports completed')
