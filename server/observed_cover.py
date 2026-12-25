"""Observed-only study overview and section index for each full report."""
from pathlib import Path
import pandas as pd
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase.pdfmetrics import stringWidth
from reportlab.lib.utils import simpleSplit
from pypdf import PdfReader,PdfWriter

SECTIONS=[
    ('Study overview','Overview.pdf'),
    ('Overall agreement','M4D/Figure_1_item_agreement.pdf'),
    ('Regions, ages and genders','M4D/Agreement_by_region_age_gender.pdf'),
    ('Global ranking','M4D/Figure_A_global_ranking.pdf'),
    ('Countries within regions','M4D/Figure_B_countries_by_region.pdf'),
    ('Geographic comparisons','M4D/Prevalence_comparison.pdf'),
    ('Reliability and dimension','M4E/reliability_and_dimension.pdf'),
    ('Detailed results tables','Tables.pdf'),
    ('Response patterns and correlations','M4F/association_figures.pdf'),
    ('Circular correlation plot','M4F/item_associations.pdf'),
    ('R9 and R12 across countries','M4F/R9_R12_forest.pdf'),
    ('Observed sensitivity checks','M4H/Observed_sensitivity.pdf'),
    ('Country heatmaps','M4D/Agreement_heatmaps.pdf')]

def cover(folder,code,index):
    def read(stem):return pd.read_csv(folder/(stem+'.csv'))
    obs=read('M4D/Prevalence')
    top=obs[obs.Level=='Overall'].iloc[0]
    ctry=obs[obs.Level=='Country'].sort_values('Agreement_pct')
    rel=read('M4E/reliability').iloc[0]
    cc=read('M4H/Overall_sensitivity').iloc[0]
    pairs=read('M4F/pair_estimates')
    weighted=code.endswith('W')
    items=code.startswith('M1')
    caption=('Without classification' if items else 'With classification')+'   /   '+('Survey weighted' if weighted else 'Unweighted')
    key='Mean of six item percentages' if items else 'People endorsing at least four items'
    p=Canvas(str(folder/'Overview.pdf'),pagesize=(864,648))
    p.setTitle(code+' | Relational AI use across 50 countries')
    ink='#142F45';green='#08776F';rust='#AD4D29';muted='#486075';pale='#F0F5F7'
    def box(x,y,w,h,col):
        p.setFillColor(HexColor(col));p.rect(x,648-y-h,w,h,stroke=0,fill=1)
    def t(x,y,s,size=11,b=False,col=ink,end=False,maxw=None):
        font='Helvetica-Bold' if b else 'Helvetica'
        if maxw:size=min(size,size*maxw/max(1,stringWidth(s,font,size)))
        p.setFillColor(HexColor(col));p.setFont(font,size)
        (p.drawRightString if end else p.drawString)(x,648-y,s)
    def para(x,y,s,width=387):
        for i,line in enumerate(simpleSplit(s,'Helvetica',11.2,width)):t(x,y+15*i,line,11.2,col=muted)
    box(0,0,864,6,green)
    t(37,35,'ITHRA   /   DIGITAL WELLBEING 2026',11,True,green)
    t(827,35,'OBSERVED RESPONSES     /     '+code,11,True,ink,True)
    t(37,81,'Relational use of AI across 50 countries',28,True)
    t(37,110,'Model '+code[1]+'     /     '+caption,15,True,muted)
    box(37,130,790,98,pale)
    for i,(name,val,desc,col) in enumerate([
            ('AGREEMENT',f'{top.Agreement_pct:.2f}%','Ratings of 3 or 4',green),
            ('STRONG AGREEMENT',f'{top.Strong_pct:.2f}%','Ratings of 4 only',rust),
            ('ELIGIBLE USERS',f'{top.N:,.0f}','Aged 18 to 84',ink),
            ('COMPLETE RESPONSES',f'{rel.Complete:,.0f}','All six items rated',ink)]):
        x=53+i*195
        t(x,154,name,10,True,muted);t(x,189,val,25,True,col);t(x,211,desc,10,col=muted)
    t(37,266,key,15,True)
    para(37,289,('Each item percentage uses the respondents who rated it. The overall estimate averages those six percentages. It describes responses to statements, rather than a percentage of people.' if items else
            'The denominator includes everyone who rated at least four items. A person must endorse at least four items to meet the rule. A missing answer contributes no endorsement.'))
    para(37,349,('Within countries, both numerator and denominator use the provider weight allwt.' if weighted else
            'Within countries, each contributing person has unit weight.')+' The international average gives each country equal weight.')
    t(37,414,'Country range',14,True)
    for j,(label,row) in enumerate([('Highest',ctry.iloc[-1]),('Lowest',ctry.iloc[0])]):
        y=440+23*j
        t(37,y,label,11,col=muted);t(115,y,row.Country,11.5,True,maxw=195)
        t(404,y,f'{row.Agreement_pct:.2f}%',12,True,green,True)
    t(37,508,'Measurement and sensitivity',14,True)
    para(37,532,f'Raw alpha was {rel.Raw_alpha:.3f} for the six '+('ordinal ratings.' if items else 'binary agreement indicators.')+
         f' Pair sizes ranged from {pairs.Valid.min():,} to {pairs.Valid.max():,}. Requiring all six responses changed agreement by {cc.Change_agreement_pp:+.2f} percentage points.')
    t(459,266,'Report guide',15,True)
    t(825,266,'PAGE',9,True,muted,True)
    for i,s in enumerate(index[1:]):
        yy=291+24*i
        if i%2==0:box(452,yy-14,375,22,pale)
        t(460,yy,s['title'],11,maxw=328)
        t(815,yy,str(s['page']),11,True,green,True)
    box(37,601,790,1,ink)
    t(37,623,'The results describe surveyed AI users. Agreement with a statement does not establish a clinical diagnosis.',10.3,col=muted)
    p.showPage();p.save()

def merge(folder,code):
    index=[];cursor=1
    for title,name in SECTIONS:
        n=1 if name=='Overview.pdf' else len(PdfReader(folder/name).pages)
        index.append(dict(title=title,path='output/'+name,page=cursor,pages=n))
        cursor+=n
    cover(folder,code,index)
    pd.DataFrame(index).to_csv(folder/'Report_order.csv',index=False,encoding='utf-8-sig')
    writer=PdfWriter()
    for title,name in SECTIONS:writer.append(str(folder/name),outline_item=title,import_outline=False)
    writer.add_metadata({'/Title':'Ithra 2026 | '+code+' | Full observed report','/Author':'Ithra analysis'})
    with (folder/'Ithra_Results.pdf').open('wb') as out:writer.write(out)
    writer.close()
    doc=PdfReader(folder/'Ithra_Results.pdf')
    assert len(doc.pages)==cursor-1 and len(doc.outline)==len(index)
    return cursor-1
