from analyze import *
def paired(name):
    rows=getdata(name)
    bygroup=collections.defaultdict(list)
    for r in rows:
        key=tuple(r[t] for t in ('compiler','cpu','x','alpha','threads','group'))
        bygroup[key].append(r)
    results=[]
    for key,rs in sorted(bygroup.items(),key=lambda i:(int(i[0][5]),i[0][2],i[0][0])):
        assert len(set(r['value'] for r in rs))==1
        for var in sorted(set(r['variant'] for r in rs)-{'base'}):
            trials=[r for r in rs if r['variant']==var]
            base=[r for r in rs if r['variant']=='base']
            if not base or len(base)!=len(trials):continue
            row=dict(zip(('compiler','cpu','x','alpha','threads','group'),key))
            row.update(variant=var,n=len(trials),value=rs[0]['value'])
            for metric in metrics:
                reference=stats.median(float(r[metric]) for r in base)
                sample=stats.median(float(r[metric]) for r in trials)
                row[metric+'_base']=reference
                row[metric+'_var']=sample
                row[metric]=100*(1-sample/reference)
            results.append(row)
    write(root/(name+'-summary.csv'),results)
    for r in results:
        print('%s %3s %s %7s %16s %d %6.3f %6.3f %6.2f %6.2f %6.2f' % (r['compiler'],r['threads'],r['x'],r['alpha'],r['variant'],r['n'],r['seconds_base'],r['seconds_var'],r['seconds'],r['cycles'],r['instructions']))
if __name__=='__main__': paired('check')
