from bench import *
def main():
    with cf.ThreadPoolExecutor(6) as pool:
        jobs=[]
        for c,cpu in [('gcc',0),('clang',48)]:
            jobs.append(pool.submit(run,root/'finalcheck',c,cpu+19,1,1,['final'],[('1e16','default')],False))
            jobs.append(pool.submit(run,root/'alpha',c,cpu+4,1,2,['recount','initwords','u16','perhit','segfixed'],[('1e15','1')],False))
            jobs.append(pool.submit(run,root/'alpha',c,cpu+7,1,3,['lazym','lazyq','direct','totalonly','bounds'],[('1e15','1')],False))
        for job in jobs:
            job.result()
if __name__=='__main__':main()
