"""Zen 2 screen, launch after compiling and testing the variants."""
import csv, subprocess as sp, concurrent.futures as cf, time, sys, os, re, statistics as stats
from pathlib import Path
root=Path(__file__).parent.resolve()
groups=[
    ['recount','initwords','u16','perhit'],
    ['quarters','simdquarters','masks','scalarblock'],
    ['lazym','lazyq','exactm','direct'],
    ['bounds','totalonly','total','trim'],
    ['segfixed','single','seg64','fixed64'],
    ['sign','fuse','window16','window32'],
    ['presieve','qindex','forwardq','rankpolicy']]
fields=['compiler','cpu','x','alpha','threads','group','seq','variant','value','seconds','cycles','instructions','branches','misses','duration_ns']
def launch(comp,cpu,x,alpha,nt,k,i,var):
    bin=root/(var+'-'+comp)/'primecount'
    args=[str(bin),x,'--D','-t'+str(nt),'--time']
    if alpha!='default':args.append('-a'+str(alpha))
    cmd=['taskset','-c',str(cpu),'perf','stat','-x,','-e','cycles:u,instructions:u,branches:u,branch-misses:u,duration_time','--','timeout','-k','0.3','19']+args
    cp=sp.run(cmd,capture_output=True,text=True,env={**os.environ,'LC_ALL':'C'})
    if cp.returncode:
        raise RuntimeError([cmd,cp.returncode,cp.stdout[-150:],cp.stderr[-350:]])
    rows=[line.split(',') for line in cp.stderr.splitlines() if ',' in line]
    perf={r[2].split(':')[0]:int(r[0]) for r in rows if len(r)>3 and r[0].isdigit()}
    v,tm=cp.stdout.strip().splitlines()[-2:]
    return [comp,cpu,x,alpha,nt,k,i,var,int(v),float(tm.split()[1])]+[perf[e] for e in ('cycles','instructions','branches','branch-misses','duration_time')]
def run(out,comp,cpu,nt,k,variants,inputs,twice=True):
    out.mkdir(exist_ok=True)
    file=out/(comp+'-'+str(k)+'.csv')
    with file.open('x') as f:
        writer=csv.writer(f,lineterminator='\n')
        writer.writerow(fields)
        for ix,(x,alpha) in enumerate(inputs):
            vs=variants if (ix+k+(comp=='clang'))%2==0 else variants[::-1]
            order=['base']+vs+['base']
            if twice:order+=vs[::-1]+['base']
            expected=None
            for i,var in enumerate(order):
                row=launch(comp,cpu,x,alpha,nt,k,i,var)
                if expected==None:expected=row[8]
                assert row[8]==expected,(row,expected)
                writer.writerow(row)
                f.flush()
            print(time.strftime('%H-%M-%S'),comp,k,x,alpha,'OK',flush=True)
def main():
    out=root/sys.argv[1]
    inputs=[('1e15','default'),('1e16','default'),('1e17','default')]
    with cf.ThreadPoolExecutor(14) as pool:
        jobs=[pool.submit(run,out,comp,cpu+k*3,1,k,vs,inputs) for comp,cpu in [('gcc',4),('clang',52)] for k,vs in enumerate(groups)]
        for job in cf.as_completed(jobs):
            job.result()
if __name__=='__main__':main()
