from pathlib import Path
import subprocess as sp, concurrent.futures as cf, sys, os, re, time
root=Path(__file__).parent.resolve()
logs=root/'verify'
logs.mkdir(exist_ok=True)
def verify(worker, jobs):
    # Keep every verification job in a separate set of physical cores.
    mask=f'{worker*16}-{worker*16+15}'
    for job in jobs:
        path=root/job
        if not (path/'primecount').is_file():
            print(job, 'NO BUILD',flush=True)
            continue
        try:
            for tag,cmd in [('ctest',['ctest','-j','4','--output-on-failure']),('self',['./primecount','--test']),('pi',['./primecount','1e18','-s'])]:
                log=logs/(job+'-'+tag+'.log')
                with log.open('wb') as f:
                    r=sp.run(['taskset','-c',mask]+cmd,cwd=path,timeout=60 if tag!='pi' else 19,stdout=f,stderr=sp.STDOUT)
                data=log.read_text()
                if r.returncode or (tag=='pi' and '24739954287740860' not in data.splitlines()):
                    print(job,tag,'FAILED',r.returncode, data[-150:], flush=True)
                    break
            else:
                print(job,'OK', flush=True)
        except Exception as e: print(job,repr(e),flush=True)
jobs=[x+'-'+c for x in sys.argv[1:] for c in ('gcc','clang')]
with cf.ThreadPoolExecutor(6) as pool:
    fs=[pool.submit(verify,i,jobs[i::6]) for i in range(6)]
    for f in fs:f.result()
