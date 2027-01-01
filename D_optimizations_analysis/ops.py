from pathlib import Path
import subprocess as sp, csv
d=Path(__file__).parent.resolve()
td=d/'ops'
td.mkdir(exist_ok=True)
header=(d/'metrics.txt').read_text().strip().split(',')
with (td/'summary.csv').open('w') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['x','alpha','D']+header)
    for x,alpha,expected in [('1e15','default',23953707671980),('1e16','default',226714531534979),('1e17','default',2139075378616157),('1e15','1',41372956888234),('1e16','100',189633485939292)]:
        cmd=['taskset','-c','13',str(d/'profile-gcc/primecount'),x,'--D','-t1']
        if alpha!='default':cmd.append('-a'+alpha)
        cp=sp.run(cmd,capture_output=True,text=True,check=True,timeout=19)
        assert int(cp.stdout)==expected
        chunks=[list(map(int,l.split(','))) for l in cp.stderr.splitlines()]
        assert all(len(r)==len(header) for r in chunks)
        with (td/(x+'-'+alpha+'.csv')).open('w') as raw:
            rw=csv.writer(raw,lineterminator='\n')
            rw.writerow(header)
            rw.writerows(chunks)
        totals=list(map(sum,zip(*chunks)))
        w.writerow([x,alpha,expected]+totals)
        f.flush()
        print(x,alpha,dict(zip(header,totals)),flush=True)
