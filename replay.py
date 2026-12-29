"""Generate two schedules at a time. Stream each spool through three checks."""
from concurrent.futures import ThreadPoolExecutor,as_completed
from pathlib import Path
import subprocess as sp
import sys, re
from audit import check,cases,main
tmp=Path(sys.argv[1])
output=tmp/'audit'
output.mkdir()
python=sys.executable
def run(label,argv,src=None,dest=None):
    log=tmp/(label+'.log')
    with open(src or '/dev/null','rb') as i,open(dest or '/dev/null','wb') as o,log.open('wb') as e:
        code=sp.call(['/usr/bin/time','-l',*argv],stdin=i,stdout=o,stderr=e)
    msg=log.read_text()
    if code:raise RuntimeError(label+'\n'+msg)
    rss=int(re.search(r'(\d+)\s+maximum resident set size',msg)[1])
    check(0<rss<=2000000000,'RSS')
    print(label,'rss',rss,flush=True)
    return rss
def produce(job):
    return run(job,[python,'-IB','propose.py',*job.split('-')],dest=tmp/job)
def verify(job):
    r,l,h,mode=job.split('-')
    args=[job,f'results/{r}-{l}.init']
    peak=0
    for name,args0 in [('cpp',[tmp/'fast']),('san',[tmp/'san']),('pyout',[python,'-IB','interval.py'])]:
        path=tmp/(job+'.'+name)
        peak=max(peak,run(job+'-'+name,args0+args,tmp/job,path))
    check((tmp/(job+'.cpp')).read_bytes()==(tmp/(job+'.san')).read_bytes(),'SAN_PARITY')
    if job==cases[0]:
        with open(tmp/job,'rb') as f:(tmp/'sample').write_bytes(f.read(24+7*64*800))
    (tmp/job).unlink()
    return peak
def replay():
    mem=[];ver=0
    with ThreadPoolExecutor(max_workers=2) as pool:
        tasks={pool.submit(produce,job):job for job in [cases[i] for i in [7,5,6,4,3,1,2,0]]}
        for task in as_completed(tasks):
            mem.append(task.result())
            ver=max(ver,verify(tasks[task]))
    rss=sum(sorted(mem)[-2:])+ver
    print('Upper bound on simultaneous numerical child RSS',rss)
    check(rss<=1950000000,'RSS_SUM')
    main(tmp,output)
    probe=tmp/'probe.txt'
    with probe.open('wb') as out:
        for i in ['4','8']:
            path=tmp/('probe'+i)
            run('probe'+i,[python,'-B','probe.py',i],dest=path)
            out.write(path.read_bytes())
    check(probe.read_bytes()==Path('results/probe.txt').read_bytes(),'PROBE')
    for f in output.iterdir():
        check(f.read_bytes()==(Path('results')/f.name).read_bytes(),'DIFF '+f.name)
    print('PASS regenerated all bounds, summary and probe')
if __name__=='__main__':replay()
