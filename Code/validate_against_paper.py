import csv, re, os, json
from docx import Document

ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REPO=ROOT
DOC=os.path.join(os.path.dirname(ROOT),'Draft','Draft_1119_reviewed.docx')

def num(s):
    if s is None: return None
    s=str(s).strip().replace('\u2212','-').replace('−','-').replace(',','')
    s=re.sub(r'\s+','',s)
    if s in ('','-','—','not annotated','NA','n/a'): return None
    try: return float(s)
    except: return s

def norm(s): return re.sub(r'\s+',' ',str(s)).strip()

def read_csv(p):
    with open(p,encoding='utf-8-sig') as f: return list(csv.DictReader(f))

doc=Document(DOC)
checks=[]

def add(cat,item,field,paper,comp,tol=0.0,note=''):
    p=num(paper); c=num(comp)
    if isinstance(p,(int,float)) and isinstance(c,(int,float)):
        ok=abs(p-c)<=tol
    else:
        ok=str(paper).strip()==str(comp).strip()
    checks.append(dict(category=cat,item=item,field=field,paper=paper,computed=comp,status='PASS' if ok else 'FAIL',note=note))

# Table 1
t=doc.tables[0]
rows=read_csv(os.path.join(REPO,'results/Table1_gene_organization.csv'))
by={r['Gene']:r for r in rows}
name_map={'12S rRNA':'12S','16S rRNA':'16S','CR':'CR','Control region':'CR'}
for r in t.rows[1:]:
    cells=[c.text.replace('\n',' ').strip() for c in r.cells]
    gene=name_map.get(cells[0],cells[0])
    o=by.get(gene)
    if not o:
        checks.append(dict(category='Table 1',item=gene,field='row',paper='present',computed='missing',status='FAIL',note='')); continue
    pos=cells[1].replace(',','')
    m=re.match(r'(\d+)[–-](\d+)',pos)
    if m:
        add('Table 1',gene,'start',float(m.group(1)),o['Start'])
        add('Table 1',gene,'end',float(m.group(2)),o['End'])
    add('Table 1',gene,'length',cells[2],o['Length_bp'])
    add('Table 1',gene,'strand',cells[3],o['Strand'])
    ss=cells[4]
    if ss and '/' in ss:
        a,b=ss.split('/',1)
        add('Table 1',gene,'start codon',a,o['Start_codon'])
        add('Table 1',gene,'stop codon',b,o['Stop_codon'])
    add('Table 1',gene,'anticodon',cells[5],o['Anticodon'])
    add('Table 1',gene,'spacer (after gene)',cells[6],o['Spacer_after_nt'])

# Table 2
t=doc.tables[1]
rows=read_csv(os.path.join(REPO,'results/Table2_base_composition.csv'))
by={r['Region']:r for r in rows}
region_map={'PCGs':'PCGs (all)','1st codon position':'PCGs 1st codon','2nd codon position':'PCGs 2nd codon','3rd codon position':'PCGs 3rd codon'}
for r in t.rows[1:]:
    cells=[c.text.replace('\n',' ').strip() for c in r.cells]
    reg=region_map.get(cells[0],cells[0]); o=by.get(reg)
    if not o: checks.append(dict(category='Table 2',item=reg,field='row',paper='present',computed='missing',status='FAIL',note='')); continue
    for field,idx,tol in [('Length',1,0),('A',2,0.01),('T',3,0.01),('G',4,0.01),('C',5,0.01),('AT',6,0.01),('AT_skew',7,0.001),('GC_skew',8,0.001)]:
        add('Table 2',reg,field,cells[idx],o[field],tol)

# Table 3
t=doc.tables[2]
rows=read_csv(os.path.join(REPO,'results/mitogenome_summary.csv'))
by={re.sub(r'\.\d+$','',r['Accession']):r for r in rows}
by['QB030438']=rows[0]
for r in t.rows[1:]:
    cells=[c.text.replace('\n',' ').strip() for c in r.cells]
    acc=re.sub(r'\.\d+$','',cells[1])
    o=by.get(acc)
    if not o: checks.append(dict(category='Table S1',item=acc,field='row',paper='present',computed='missing',status='FAIL',note='')); continue
    add('Table S1',acc,'length',cells[2],o['Length'])
    add('Table S1',acc,'A+T',cells[3],o['AT'],0.01)
    add('Table S1',acc,'AT-skew',cells[4],o['AT_skew'],0.001)
    add('Table S1',acc,'GC-skew',cells[5],o['GC_skew'],0.001)
    cr=cells[6]
    if cr=='not annotated':
        add('Table S1',acc,'CR length','',o['CR_length'] or '',0)
    elif o['CR_length'] in ('',None):
        checks.append(dict(category='Table S1',item=acc,field='CR length',paper=cr,computed='missing from features.txt',status='FAIL',note='D-loop not annotated in GenBank record'))
    else:
        add('Table S1',acc,'CR length',cr,o['CR_length'])

# Table 4
t=doc.tables[3]
rows=read_csv(os.path.join(REPO,'results/TableS2_tRNA_GU_by_arm.csv'))
by={r['tRNA']:r for r in rows}
for r in t.rows[1:]:
    cells=[c.text.replace('\n',' ').strip() for c in r.cells]
    name=cells[0]
    if name.startswith('Total'):
        vals=[sum(int(x[k] or 0) for x in rows) for k in ('acceptor_GU','DHU_GU','anticodon_GU','TPsiC_GU','total_GU')]
        for field,idx,val in zip(('acceptor','DHU','anticodon','TPsiC','total'),(2,3,4,5,6),vals):
            add('Table S2','Total (22 tRNAs)',field,cells[idx],val)
        continue
    o=by.get(name)
    if not o: checks.append(dict(category='Table S2',item=name,field='row',paper='present',computed='missing',status='FAIL',note='')); continue
    for field,idx,col in [('acceptor',2,'acceptor_GU'),('DHU',3,'DHU_GU'),('anticodon',4,'anticodon_GU'),('TPsiC',5,'TPsiC_GU'),('total',6,'total_GU')]:
        add('Table S2',name,field,cells[idx],o[col])

# Table 5
t=doc.tables[4]
rows=read_csv(os.path.join(REPO,'results/TableS3_variable_sites.csv'))
by={r['gene']:r for r in rows}
for r in t.rows[1:]:
    cells=[c.text.replace('\n',' ').strip() for c in r.cells]
    gene=cells[0]; o=by.get(gene)
    if not o: checks.append(dict(category='Table S3',item=gene,field='row',paper='present',computed='missing',status='FAIL',note='')); continue
    for field,idx,col in [('alignment length',1,'aligned_length'),('conserved',2,'conserved'),('variable',3,'variable'),('parsimony informative',4,'parsimony_informative'),('Pi %',5,'Pi_%'),('mean p',6,'Megophryinae_mean_p_%')]:
        add('Table S3',gene,field,cells[idx],o[col])

fails=[c for c in checks if c['status']=='FAIL']
from collections import Counter
print('total checks',len(checks),'pass',len(checks)-len(fails),'fail',len(fails))
print(Counter(c['category'] for c in fails))
for c in fails:
    print(c['category'],'|',c['item'],'|',c['field'],'| paper=',c['paper'],'| computed=',c['computed'],'|',c['note'])
