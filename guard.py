"""Fail closed on inventory drift or unexpected kernel dependencies."""
import hashlib, json, os, re, sys
from pathlib import Path
def need(test,tag):
    if not test:raise ValueError(tag)
def inventory():
    files=[]
    for p in sorted(Path('.').rglob('*')):
        need(not p.is_symlink(),'LINK')
        if p.is_dir():continue
        need(p.is_file(),'SPECIAL')
        if str(p)!='MANIFEST.sha256':
            files.append(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+p.as_posix()+'\n')
    return ''.join(files).encode()
def exported(path):
    names={0:''};ax=set();decls=set()
    for line in open(path):
        d=json.loads(line)
        if 'str' in d:
            s=d['str'];pre=names.get(s['pre'],'?')
            names[d['in']]=(pre+'.' if pre else '')+s['str']
        for field in ('axiom','thm','def'):
            if field in d:
                obj=d[field]
                name=names.get(obj['name'],'?')
                if field=='axiom':ax.add(name)
                decls.add(name)
    need(ax<={'propext','Quot.sound'},'AXIOMS')
    goals=set(re.findall(r'^(?:theorem|instance) (\w+)',Path('lean/Transient.lean').read_text(),re.M))
    need(goals and all('TD.'+k in decls for k in goals),'EXPORT '+str([k for k in goals if 'TD.'+k not in decls]))
    print('PASS',len(goals),'roots, axioms',sorted(ax))
if __name__=='__main__':
    if sys.argv[1]=='manifest':
        need(Path('MANIFEST.sha256').read_bytes()==inventory(),'MANIFEST')
        print('PASS inventory')
    elif sys.argv[1]=='export':exported(sys.argv[2])
    else:raise ValueError('ARGS')
