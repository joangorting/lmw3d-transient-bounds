"""Mutation tests exercise the parsers, signed inequalities and scalar gates."""
from pathlib import Path
import copy, json, struct, subprocess, sys, tempfile
from collections import Counter
import audit
from audit import check

def edit(raw,offset,value,fmt='d'):
    buf=bytearray(raw)
    struct.pack_into('<'+fmt,buf,offset,value)
    return bytes(buf)
def suite(exe,stream):
    seen=Counter()
    def mark(group,tag,name):
        seen[group]+=1
        print(group,tag,name)
    ident='1-40-5-nom'
    n=800
    size=64*n
    with open(stream,'rb') as f:raw=f.read(24+7*size)
    init=Path('results/1-40.init').read_bytes()
    with tempfile.TemporaryDirectory() as d:
        path=Path(d)/'data'
        def reject(group,tag,name,b=raw,w=init,job=ident):
            path.write_bytes(w)
            result=subprocess.run([exe,job,str(path)],input=b,capture_output=True)
            check(result.returncode==1 and result.stderr==f'REJECT {tag}\n'.encode(),f'{name} {result.stderr!r}')
            mark(group,tag,name)
        for i,k in enumerate([3,8,7,9]):reject('header','HEADER',f'field{i}',edit(raw,4*i,k,'i'))
        reject('header','SHORT','header cut',raw[:11])
        reject('header','CASE','identity',job='4-40-5-nom')
        reject('header','TRUNCATED','state cut',raw[:100])
        reject('header','SHORT','no end tick',raw[:16+size])
        for i,v in enumerate([0,2,float('nan'),float('inf')]):
            reject('static','Q',f'q{i}',w=edit(init,0,v))
        reject('static','EXTRA','suffix',w=init+b'x')
        reject('static','TRUNCATED','witness cut',w=init[:-1])
        reject('static','INITIAL','flux',w=edit(init,16,2.0))
        for i in range(4):
            addr=16+(i+1)*16*n
            reject('static','ANCHOR',f'anchor{i}',w=edit(init,addr+8*380,.9))
            reject('static','STATIC_POS',f'positive{i}',w=edit(init,addr,0.0))
            reject('static','STATIC_SIGN',f'sign{i}',w=edit(init,addr,4 if i%2==0 else 1e-12))
        for k,t in enumerate([-1,0,6*audit.T,61*audit.T,2**63-1]):
            reject('time','TIME',f'end{k}',edit(raw,16+size,t,'q'))
        addr=24+size
        reject('path','TRUNCATED','last byte',raw[:-1])
        for k,x in enumerate([float('nan'),float('inf'),-1,100]):
            reject('path','VALUE',f'control{k}',edit(raw,addr,x))
        reject('path','INERT','reflector',edit(raw,addr+16*n,.001))
        reject('path','INIT_GAP','initial source',edit(raw,16+8*(2*n+80),.5))
        for j in [0,1,3,5]:
            reject('path','CONTROL',f'zero{j}',edit(raw,addr+j*size,0))
            reject('path','DEFECT',f'spike{j}',edit(raw,addr+j*size,2))
        # First upper layer (z=180) has 20 orbit representatives at R=1.
        # Remove equilibrium sources in all three rod orbits, then add one
        # at (1,0), a composition-4 neighbor. Exercise both implementations.
        flags=['-O','-IB'] if sys.flags.optimize else ['-IB']
        for index,label,value in [(0,'center',0.),(5,'diagonal',0.),(6,'axis',0.),(1,'neighbor',.001)]:
            cell=36*20+index
            altered=edit(raw,16+8*(2*n+cell),value)
            reject('parked','INIT_GAP','cpp '+label,altered)
            result=subprocess.run([sys.executable,*flags,'interval.py',ident,str(path)],
                                  input=altered,capture_output=True)
            check(result.returncode==1 and result.stderr.splitlines()[-1:]==[b'ValueError: INIT_GAP'],
                  f'python {label} {result.stderr!r}')
            mark('parked','INIT_GAP','python '+label)
    def failure(category,name,tag,fn):
        try:fn()
        except ValueError as e:
            check(str(e)==tag,f'wrong tag {name} {e}')
            mark(category,tag,name)
        else: raise ValueError('accepted '+name)
    sample=[0,audit.T*60,1000]+[1000000,1000001]*8
    def fmt(x):return ' '.join(map(str,x))
    def bad(name,tag,new):
        failure('parity',name,tag,lambda:list(audit.merge([fmt(sample)],new)))
    bad('empty','COUNT',[])
    bad('short','FIELDS',[fmt(sample[:-1])])
    bad('end','PARTITION',[fmt([0,1]+sample[2:])])
    bad('negative','COST',[fmt(sample[:2]+[-1]+sample[3:])])
    bad('cost delta','COST_PARITY',[fmt(sample[:2]+[102000]+sample[3:])])
    bad('power delta','POWER_PARITY',[fmt(sample[:3]+[999990,999991]+sample[5:])])
    bad('reversed','PAIR',[fmt(sample[:3]+[2,1]+sample[5:])])
    data=json.loads(Path('results/summary.json').read_text())
    for name in audit.cases:data[name]['power']={int(t):v for t,v in data[name]['power'].items()}
    for t in audit.ref:
        changed=copy.deepcopy(data)
        changed[audit.cases[4]]['power'][t][1]=2*audit.S
        failure('threshold',str(t),'ANTS_'+str(t),lambda:audit.conclusions(changed))
    for j,key,value,tag in [(4,'k',[0,0],'K_GATE'),(5,'peak',[0,0],'OLD_WIDTH'),
                            (3,'peak',[0,0],'CUSP'),(7,'peak',[0,0],'FAMILY')]:
        changed=copy.deepcopy(data)
        changed[audit.cases[j]][key]=value
        failure('threshold',key,tag,lambda:audit.conclusions(changed))
    check(seen==dict(header=8,static=19,time=5,path=15,parked=8,parity=7,threshold=11),'COUNT')
    print('PASS',sum(seen.values()),dict(seen))
if __name__=='__main__':suite(*sys.argv[1:])
