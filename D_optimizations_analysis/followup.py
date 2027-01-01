"""Small cross-checks for the final patch, on the same host as bench.py."""
from bench import *
def paired(job):
    comp, cpu, nt, k, alt, control, inputs, passes=job
    out=root/'check'
    out.mkdir(exist_ok=True)
    file=out/(comp+'-'+str(k)+'.csv')
    with file.open('x') as f:
        writer=csv.writer(f,lineterminator='\n')
        writer.writerow(fields)
        for ix,(x,alpha) in enumerate(inputs):
            vs=[control,alt]
            if ((comp=='clang')+ix+k)%2:vs.reverse()
            if passes==2:vs+=vs[::-1]
            expected=None
            for i,var in enumerate(vs):
                row=launch(comp,cpu,x,alpha,nt,k,i,var)
                if expected is None:expected=row[8]
                assert row[8]==expected,(row,expected)
                if var==control:row[7]='base'
                writer.writerow(row)
                f.flush()
            print(time.strftime('%H-%M-%S'),comp,k,alt,x,nt,alpha,'OK',flush=True)
def main():
    with cf.ThreadPoolExecutor(12) as pool:
        jobs=[]
        for comp,cpu in [('gcc',0),('clang',48)]:
            main=[('1e15','default'),('1e16','default'),('1e17','default')]
            jobs.append((comp,cpu+19,1,1,'inlinepm','base',main,1))
            jobs.append((comp,cpu+10,1,2,'inlinepm','base',[('1e15','1'),('1e16','100')],2))
            jobs.append((comp,cpu+13,1,3,'inlinepm-native','base-native',[('1e16','default')],2))
            jobs.append((comp,cpu+16,1,4,'plainpm-scalar','base-scalar',[('1e16','default')],2))
        list(pool.map(paired,jobs))
        for nt,inputs,passes in [(16,[('1e18','default')],2),(48,[('1e19','default')],2),(48,[('1e20','default')],1)]:
            jobs=[(comp,f'{cpu}-{cpu+nt-1}',nt,int(inputs[0][0][2:]),'inlinepm','base',inputs,passes) for comp,cpu in [('gcc',0),('clang',48)]]
            list(pool.map(paired,jobs))
        # One wider-input spot check for changes that may help in the sparse tail.
        vs=['initwords','lazym','lazyq','direct','totalonly','bounds','total','recount','simdquarters','trim']
        jobs=[pool.submit(run,root/'sparse',comp,f'{cpu}-{cpu+47}',48,20,vs,[('1e19','default')],False) for comp,cpu in [('gcc',0),('clang',48)]]
        for j in jobs:j.result()
if __name__=='__main__':main()
