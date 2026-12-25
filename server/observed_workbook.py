"""Produce model-specific Ithra workbooks from aggregate M4D CSVs, without third-party packages."""
import csv, json, math, sys
from collections import defaultdict
from pathlib import Path
from statistics import mean
from zipfile import ZipFile, ZIP_DEFLATED
from xml.sax.saxutils import escape

REGIONS = {
    'East Asia & Pacific':'EAP', 'Europe & Central Asia':'ECA',
    'Latin America & Caribbean':'LAC', 'Middle East, North Africa, Afghanistan & Pakistan':'MENAAP',
    'North America':'NA', 'South Asia':'SA', 'Sub-Saharan Africa':'SSA', 'All':'All'
}
LABELS=['Intimate disclosure','Human-like interaction','Feeling less alone','Better interactions in the real world',
        'Less need to talk to other people','Feeling understood']
ITEMS=['R'+str(i) for i in range(7,13)]
AGES=['18-24','25-34','35-44','45-54','55-64','65-84']
CODES=['M1U','M1W','M2U','M2W']

def integer(x): return int(float(x))
def location(x):
    return x['Country'] if x['Level']=='Country' else REGIONS[x['Region']] if x['Level']=='Region' else 'All countries'
def key(x):return (location(x),x['AgeGroup'],x['Gender'])
def formula(expression,value):return {'f':expression,'v':value}
def gap(col1,col2,i,v1,v2):return formula(f'=({col1}{i}-{col2}{i})*100',100*(v1-v2))
def assemble(input_dir,code):
    if code not in CODES:raise ValueError(code)
    base=Path(input_dir)
    def read(filename):
        with (base/(filename+'.csv')).open(encoding='utf-8-sig',newline='') as stream:
            return list(csv.DictReader(stream))
    first=code[1]=='1'
    weight='weighted' if code[2]=='W' else 'unweighted'
    weight_note='Provider allwt gives each respondent their survey weight within country.' if weight=='weighted' else 'Every respondent receives unit weight within country.'
    title='Mean of six item percentages' if first else 'Prevalence of four or more endorsements'
    note='M1 gives equal weight to six statement percentages. Each statement uses the people who rated it.' if first else 'M2 counts people with at least four observed endorsements. Everyone eligible enters the denominator.'
    unit='ratings' if first else 'people'
    def rate(x):return [float(x[k+'_'+weight+'_pct'])/100 if x[k+'_'+weight+'_pct'] else 'n.a.' for k in ('Agree','Strong')]
    models={location(x):x for x in read('Four_models_by_location') if x['Variant']==code}
    thresholds={key(x):x for x in read('paired_by_age_gender')}
    scores={key(x):x[weight.capitalize()] for x in read('mean_by_age_gender')}
    items=defaultdict(dict)
    for x in read('paired_items_by_age_gender'):items[key(x)][x['Item']]=x
    if len(models)!=58 or len(thresholds)!=1218 or len(items)!=1218:raise ValueError('Expected 50 countries, 7 regions, 1 overall and 21 subgroup combinations.')
    def stats(k):
        ts=thresholds[k]
        rows=[items[k][it] for it in ITEMS]
        r=[rate(x) for x in rows]
        eligible=integer(ts['N'])
        valid=sum(integer(x['N']) for x in rows)
        dk=sum(integer(x['DK_n']) for x in rows)
        if valid+dk!=eligible*6:raise ValueError(('Inconsistent denominators',k))
        if first:
            ab=[mean(z) if 'n.a.' not in z else 'n.a.' for z in zip(*r)]
            numbers=[sum(integer(x[m]) for x in rows) for m in ('Agree_n','Strong_n')]
        else:
            ab=rate(ts);numbers=[integer(ts[m]) for m in ('Agree_n','Strong_n')]
        return [eligible]+ab+numbers+[valid if first else eligible,dk,integer(ts['Countries_present']),float(scores[k]) if scores[k] else 'n.a.']
    raw={k:stats(k) for k in thresholds}
    allkey='All countries'
    results={loc:raw[loc,'All','All'] for loc in models}
    if sum(results[c][0] for c in models if models[c]['Level']=='Country')!=results[allkey][0]: raise ValueError('Country totals disagree with the eligible count.')
    for l,x in models.items():
        for num,fld in zip([1,2],['Agreement_pct','Strong_pct']):
            if not math.isclose(results[l][num],float(x[fld])/100,abs_tol=1e-10):raise ValueError(('Rate mismatch',code,l,fld))
    order=lambda l:(-results[l][1],l)
    reg={l:REGIONS[x['Region']] for l,x in models.items()}
    countries=sorted([l for l,x in models.items() if x['Level']=='Country'],key=order)
    regions=sorted([l for l,x in models.items() if x['Level']=='Region'],key=order)
    members={a:[c for c in countries if reg[c]==a] for a in regions}
    ranked=sum([members[a] for a in regions],[])
    def rank(loc,ref,i):return 1+sum(results[c][i]>results[loc][i] for c in ref)
    sheets={}
    def add(name,caption,n1,n2,headers,body,widths,style,heat=None,fixed=3,role='output'):
        if len(widths)!=len(headers) or any(len(x)!=len(headers) for x in body):raise ValueError(name)
        sheets[name]=dict(title=code+'   '+caption+'   ('+weight+')',notes=[n1,n2],head=headers,body=body,widths=widths,style=style,heat=heat or [],fixed=fixed,role=role)
    ph=['Location','Eligible','Agree %','Strong %','Agree n','Strong n','Base n','DK cells','Countries','Score']
    widths=[24,13,14,14,13,13,13,13,14,13]
    fmt=dict(n='C,F-J',p='D-E',r='K')
    diag='Counts and base refer to '+unit+'. DK cells count missing ratings. Score is the mean observed rating on the 1–4 scale.'
    agg='Regional and overall rates average contributing countries equally. Raw counts pool respondents, so dividing counts can give different rates.'
    weight_line=weight_note+' '+agg
    add('Overview',title+' in 2026',note+' '+weight_note,agg,ph,
        [[l]+results[l] for l in [allkey]+regions],widths,fmt,[['D',0],['E',1]],0)
    for nm,locs,ix in [('Global ranking',countries,1),('Regional ranking',ranked,2)]:
        data=[]
        for c in locs:
            o=results[c];a=reg[c];m=members[a]
            data.append([c,a,o[0],o[1],rank(c,countries,1),rank(c,m,1),o[2],rank(c,countries,2),rank(c,m,2)]+[rate(items[c,'All','All'][it])[0] for it in ITEMS])
        add(nm,'Countries by '+('overall agreement rank' if ix==1 else 'agreement rank within each region'),
            'Rank 1 is the highest rate. A means agreement and S means strong agreement. World ranks cover all 50 countries. Area ranks use the study region.',
            'R7–R12 show individual agreement rates among valid respondents. The ranked measure is the first percentage column. '+weight_note,
            ['Country','Region','Eligible','Agree %','World A','Area A','Strong %','World S','Area S']+ITEMS,data,
            [24,13,13,14,13,12,14,13,12]+[11]*6,dict(n='D,F-G,I-J',p='E,H,K-P'),[['E',0],['H',1],['K-P',0]])
    data=[]
    for c in ranked:
        for ix,label in [(1,'Agreement'),(2,'Strong')]:
            row=len(data)+9
            v=results[c][ix];rr=results[reg[c]][ix];ww=results[allkey][ix]
            peers=mean(results[o][ix] for o in members[reg[c]] if o!=c)
            other=mean(results[o][ix] for o in countries if o!=c)
            data.append([c,reg[c],label,v,rr,gap('E','F',row,v,rr),peers,gap('E','H',row,v,peers),other,gap('E','J',row,v,other),ww,gap('E','L',row,v,ww)])
    add('Benchmarks','Country differences in percentage points','Region includes the country. Peers exclude it from the region. Other 49 excludes it worldwide. All 50 includes it.',
        'Each difference is the country minus the comparison mean. Blue indicates a higher country rate and orange a lower rate. The gaps are descriptive.',
        ['Country','Region','Outcome','Rate','Region %','Δ region','Peers','Δ peers','Other 49','Δ other 49','All 50','Δ all 50'],data,
        [24,13,16,12,13,13,12,12,13,14,12,13],dict(p='E-F,H,J,L',d='G,I,K,M'),[[z,2] for z in 'GIKM'],4)
    for name,caption,keys in [
        ('By region','Regional results',[(r,'All','All') for r in regions]),
        ('By age','Results by age',[(allkey,a,'All') for a in AGES]),
        ('By gender','Results by gender',[(allkey,'All',s) for s in ['Female','Male']]),
        ('By country','Country results',[(c,'All','All') for c in countries])]:
        rows=[]
        klabel=name[3:].capitalize()
        for k in keys:
            loc,a,g=k
            lab=loc if loc!=allkey else (a.replace('-','–') if a!='All' else g)
            eligible,pr,ps,na,ns,base_n,dk,ncountries,score=raw[k]
            t=len(rows)+9
            rows.append([lab,code,eligible,base_n,dk,ns,formula(f'=I{t}-G{t}',na-ns),na,pr,ps,ncountries])
            for it in ITEMS:
                x=items[k][it];n=integer(x['N']);na=integer(x['Agree_n']);ns=integer(x['Strong_n']);t=len(rows)+9
                rows.append([lab,it,eligible,n,integer(x['DK_n']),ns,formula(f'=I{t}-G{t}',na-ns),na]+rate(x)+[integer(x['Countries_present'])])
        detail=('The model row counts ratings across six items. Its rate averages six percentages.' if first else 'The model row counts people. A only counts those meeting the agreement rule but missing the strong rule.')
        add(name,caption+' and all six statements',detail+' Item rows count valid raters. DK counts missing ratings.',
            'A only is agreement minus strong agreement. Counts are unweighted. Percentages use the stated model and average contributing countries equally.',
            [klabel,'Measure','Eligible','Base n','DK cells','Strong n','A only','Agree n','Agree %','Strong %','Countries'],rows,
            [24,14,13,13,13,13,13,13,14,14,14],dict(n='D-I,L',p='J-K'),[['J',0],['K',1]])
    rows=[]
    for l in [allkey]+regions+ranked:
        for a in ['All']+AGES:
            for g in ['All','Female','Male']:
                rows.append([l,reg[l],a.replace('-','–'),g]+raw[l,a,g])
    add('Subgroups','Combined age and gender groups',diag,'Do not sum across overlapping totals. Missing rates appear as n.a. Examine small groups cautiously. N is the number eligible.',
        ['Location','Region','Age','Gender','N','Agree %','Strong %','Agree n','Strong n','Base n','DK cells','Countries','Score'],rows,
        [24,13,12,13,12,13,13,13,13,12,12,14,12],dict(n='F,I-M',p='G-H',r='N'),[],3,'input')
    sheets['Overview']['guide']=[
        [18,'How to read this model'],[19,diag],
        [20,'Agreement includes ratings of 3 or 4. Strong agreement requires 4. A DK response adds no endorsement. No responses were imputed.'],
        [21,f'Eligible AI users were aged 18–84 and rated at least four statements. All {results[allkey][0]:,} were retained. Counts are unweighted.'],
        [22,'A small subgroup may provide an unstable estimate. A missing rate is marked n.a. and never treated as zero.'],
        [23,'The four analysis choices use either the six-item mean (M1) or a threshold (M2), with unit weights (U) or survey weights (W).'],
        [25,'Study regions and item labels'],
        *[[i+26,ab,area] for i,(area,ab) in enumerate(list(REGIONS.items())[:-1])],
        *[[i+34,it,l] for i,(it,l) in enumerate(zip(ITEMS,LABELS))],
        [41,'Ithra/Sync 2026. The four M4D sources are Four_models_by_location.csv, paired_by_age_gender.csv,'],
        [42,'paired_items_by_age_gender.csv and mean_by_age_gender.csv. Age and gender detail uses the eligible sample.']
    ]
    return sheets


def _sheet_values(name, sheet):
    """Map the nine sheet definitions into their fixed layout addresses."""
    data = {'B2': sheet['title'], 'B3': name, 'B5': sheet['notes'][0], 'B6': sheet['notes'][1]}
    def place(row, values):
        for col, value in enumerate(values, start=ord('B')):
            data[chr(col) + str(row)] = value
    place(8, sheet['head'])
    for i, values in enumerate(sheet['body'], start=9):
        place(i, values)
    for i, *values in sheet.get('guide', []):
        if i in (18,25):
            data['A'+str(i)] = 'x'
        place(i, values)
    return data


def _cell(address, style, value):
    """Keep user-provided labels as text. Only generated arithmetic is executable."""
    tag = f'<x:c r="{address}" s="{style}"'
    if value is None:
        return tag + '/>'
    if isinstance(value, str):
        return tag + ' t="inlineStr"><x:is><x:t>' + escape(value) + '</x:t></x:is></x:c>'
    expression = ''
    if isinstance(value, dict):
        expression = '<x:f>' + escape(value['f'][1:]) + '</x:f>'
        value = value['v']
    if not math.isfinite(value):
        raise ValueError('Non-finite value at ' + address)
    return tag + ' t="n">' + expression + f'<x:v>{value}</x:v></x:c>'


def _worksheet(layout, values):
    """Fill a data-free layout. Each block identifies first row, last row and style number."""
    rows = ['<x:sheetData>']
    for first, last, style in layout['blocks']:
        height, columns = layout['styles'][style]
        for i in range(first, last+1):
            ht = f' ht="{height}" customHeight="1"' if height is not None else ''
            rows.append(f'<x:row r="{i}"{ht}>')
            for col, fmt in columns.items():
                address = col + str(i)
                rows.append(_cell(address, fmt, values.pop(address, None)))
            rows.append('</x:row>')
    rows.append('</x:sheetData>')
    if values:
        raise ValueError('Unexpected cells beyond workbook layout ' + str(list(values)[:3]))
    return layout['shell'].replace('<!--REPLACE_ROWS-->', ''.join(rows))


def build_workbook(input_dir, model_code, output_filename):
    """Use only the four aggregate CSV inputs and the bundled observed_layout.json. Return the output path."""
    out = Path(output_filename)
    if out.suffix.lower() != '.xlsx':
        raise ValueError('Please supply an .xlsx output filename.')
    sheets = assemble(input_dir, model_code)
    layout = json.loads(Path(__file__).with_name('observed_layout.json').read_text(encoding='utf-8'))
    for i, (name, sheet) in enumerate(sheets.items(), start=1):
        part = f'xl/worksheets/sheet{i}.xml'
        layout[part] = _worksheet(layout[part], _sheet_values(name, sheet))
    out.parent.mkdir(exist_ok=True, parents=True)
    with ZipFile(out, 'w', ZIP_DEFLATED) as book:
        for path, payload in layout.items():
            book.writestr(path, payload.encode('utf-8'))
    return out


if __name__ == '__main__':
    if len(sys.argv) != 4:
        raise SystemExit('Usage: python observed_workbook.py INPUT_DIR M1U|M1W|M2U|M2W OUTPUT.xlsx')
    print(build_workbook(*sys.argv[1:]))
