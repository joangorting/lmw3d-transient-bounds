"""Generate and cross-check the explicit statements tied to the integer summary."""
from pathlib import Path
import json,sys
from audit import check,cases,ref,S,B
prefix='/- Checked decimal summaries. All interval endpoints here are integers. -/'
def expressions(d):
    def theorem(name,body):
        return f'theorem {name} :\n    {body} := by decide +kernel\n'
    s=prefix+'\n'
    for i,name in enumerate(cases):
        a,b=d[name]['peak']
        c,e=d[name]['k']
        y=d[name]['budget']
        s+=theorem(f'peak{i}',f'0 < {a} ∧ {a} ≤ {b} ∧ {b} < {a}+{S//1000} ∧\n    0 < {c} ∧ {c} ≤ {e} ∧ {e} < {c}+10 ∧ {y} < {B//1000}')
    fine=d[cases[4]]
    a,b=fine['k']
    s+=theorem('criticality',f'999160000000 ≤ {a} ∧ {b} ≤ 1000160000000')
    for t,target in ref.items():
        a,b=fine['power'][str(t)]
        r=10 if t==5 else 6
        s+=theorem(f'checkpoint{t}',f'(1000-{r})*{target}*{S} ≤ 1500000*{a} ∧ {a} ≤ {b} ∧\n    1500000*{b} ≤ (1000+{r})*{target}*{S}')
    z=d['effects']
    l,h=z['peak_family']
    x,y=fine['peak']
    u,v=z['original']
    s+=theorem('wideFamily',f'{l} ≤ {x} ∧ {y} ≤ {h} ∧ {h} ≤ {l}+{S//5}')
    s+=theorem('durationHull',f'{u} ≤ {v} ∧ {v} < {u}+{S//100}')
    a,b=z['total'];c,e=z['overlap_second'];x,y=z['overlap_share_ppm']
    s+=theorem('cusping',f'0 < {a} ∧ {a} ≤ {b} ∧ 0 < {c} ∧ {c} ≤ {e} ∧\n    {x}*{b} ≤ 1000000*{c} ∧ 1000000*{e} ≤ {y}*{a} ∧ {y} < 1000000')
    return s+'end TD\n'
def table(d):
    def number(x,scale=S):
        return f'{x//scale}.{x%scale:0{len(str(scale))-1}d}'
    def pair(values,scale=S):
        return '['+', '.join(number(x,scale) for x in values)+']'
    def row(*fields):return ' & '.join(map(str,fields))+r' \\'+'\n'
    out=''
    for i,label in enumerate(['$1$, 40, 5','$2$, 40, 5','$4$, 10, 20','$4$, 40, 20','$4$, 40, 5','26.7 s','Lower corner','Upper corner']):
        x=d[cases[i]]
        out+=row(label,pair(x['peak']),pair(x['power']['60']),x['pieces'])
    fine=d[cases[4]]
    values=''
    for t,num in ref.items():
        a,b=fine['power'][str(t)]
        worst=max(abs(1500*i-num*S) for i in [a,b])
        error=(100000*worst+num*S-1)//(num*S)
        values+=row(t,number(num,10),pair([a,b]),number(error,1000)+r'\%')
    z=d['effects']
    effects=''.join(row(label,pair(z[key])) for label,key in [
      ('Total peak increase','total'),('Flux grid first','diffusion_first'),('Rod resolution second','overlap_second'),
      ('Rod resolution first','overlap_first'),('Flux grid second','diffusion_second')])
    defs={'nomPeak':pair(fine['peak']),'timeSpan':pair(fine['time_ms'],1000),'eigen':pair(fine['k'],B),
          'familyPeak':pair(z['peak_family']),'familyWidth':number(z['max_width']),
          'oldPeak':pair(z['original']),'rodShare':pair(z['overlap_share_ppm'],10**6),
          'peakRows':out,'powerRows':values,'cuspRows':effects}
    # Keep the uncertified spatial diagnostic separate from the Lean data.
    probes=[line.split() for line in Path('results/probe.txt').read_text().splitlines()]
    for r,key in [('4','probeFour'),('8','probeEight')]:
        for suffix,fields in [('K',[r,'k']),('P',[r,'t','60','P'])]:
            value,=[row[-1] for row in probes if row[:-1]==fields]
            defs[key+suffix]=value
    return ''.join('\\newcommand{\\'+k+'}{'+v+'}\n' for k,v in defs.items())
def sync(write):
    d=json.loads(Path('results/summary.json').read_text())
    path=Path('lean/Transient.lean')
    s=path.read_text()
    expected=s.split(prefix)[0].removesuffix('end TD\n')+expressions(d)
    tex=Path('paper/tables.tex')
    if write:
        path.write_text(expected);tex.write_text(table(d))
    else:
        check(s==expected,'LEAN_SUMMARY')
        check(tex.read_text()==table(d),'PAPER_SUMMARY')
        check('import Init' in s and not any(i in s for i in ['sorry','axiom ','native_decide','Classical.choice','Mathlib']),'LEAN_SOURCE')
if __name__=='__main__':sync(sys.argv[1:]==['--write'])
