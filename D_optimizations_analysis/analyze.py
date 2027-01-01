"""Reproduce the equal-weight geometric means and compare with each same-core control."""
import csv, sys, math, collections, statistics as stats
from pathlib import Path
root=Path(__file__).parent.resolve()
metrics=['seconds','cycles','instructions','branches','misses']
def getdata(name):
    rows=[]
    for f in sorted((root/name).glob('*.csv')):
        rows.extend(csv.DictReader(f.open()))
    return rows
def stats_table(rows):
    bygroup=collections.defaultdict(list)
    for r in rows:
        key=tuple(r[t] for t in ('compiler','cpu','x','alpha','threads','group'))
        bygroup[key].append(r)
    results=[]
    for key,rs in bygroup.items():
        base=[r for r in rs if r['variant']=='base']
        if len(base)<2:continue
        assert len(set(r['value'] for r in rs))==1
        for var in sorted(set(r['variant'] for r in rs)-{'base'}):
            trials=[r for r in rs if r['variant']==var]
            if len(trials)+1!=len(base): continue
            row=dict(zip(('compiler','cpu','x','alpha','threads','group'),key))
            row.update(variant=var,n=len(trials),value=rs[0]['value'])
            for metric in metrics:
                reference=stats.median(float(r[metric]) for r in base)
                sample=stats.median(float(r[metric]) for r in trials)
                row[metric+'_base']=reference
                row[metric+'_var']=sample
                row[metric]=sample/reference
                row[metric+'_base_spread']=max(float(r[metric]) for r in base)/min(float(r[metric]) for r in base)-1
                row[metric+'_var_spread']=max(float(r[metric]) for r in trials)/min(float(r[metric]) for r in trials)-1
            results.append(row)
    return results
def gain(vals):
    if not vals:return float('nan')
    return 100*(1-stats.geometric_mean(vals))
def write(path,rows):
    if not rows:return
    with path.open('w') as f:
        out=csv.DictWriter(f,fieldnames=rows[0].keys(),lineterminator='\n')
        out.writeheader()
        out.writerows(rows)
def aggregate(results):
    groups=collections.defaultdict(list)
    for r in results:
        groups[r['variant']].append(r)
    summary=[]
    xs=sorted(set(r['x'] for r in results))
    for v,rs in groups.items():
        row=dict(variant=v,pairs=len(rs))
        for m in ['cycles','seconds','instructions','branches','misses']:
            row[m]=gain([r[m] for r in rs])
        for c in ['gcc','clang']:
            row[c]=gain([r['cycles'] for r in rs if r['compiler']==c])
        for x in xs:
            row[x]=gain([r['cycles'] for r in rs if r['x']==x])
        summary.append(row)
    return sorted(summary,key=lambda r:-r['cycles'])
if __name__=='__main__':
    for name in sys.argv[1:]:
        data=getdata(name)
        results=stats_table(data)
        summary=aggregate(results)
        if not summary:continue
        write(root/(name+'-details.csv'),results)
        write(root/(name+'-summary.csv'),summary)
        print(name,len(data),'runs',len(results),'comparisons')
        print('max seconds',max(float(r['seconds']) for r in data))
        for m in ['cycles','seconds']:
            for field in ['_base_spread','_var_spread']:
                values=sorted(r[m+field] for r in results)
                print(m+field,*(round(100*v,2) for v in [stats.median(values),values[int(.9*len(values))],values[-1]]))
        print('%-14s'% 'variant', *('%7s'%x for x in list(summary[0])[1:]))
        for r in summary:
            print('%-14s'%r['variant'],'%7d'%r['pairs'],*('%7.2f'%v for v in list(r.values())[2:]))
