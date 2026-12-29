"""Illustration only. Sample Bernstein functions at quarter-second intervals."""
from pathlib import Path
from audit import T,S,split,ref,check
import sys
def series(label):
    rows=[list(map(int,line.split())) for line in Path('results/4-40-5-'+label+'.bounds').read_text().splitlines()]
    result=[]
    for j in range(241):
        t=j*T//4
        while t>rows[0][1]:rows.pop(0)
        a,b,_,_,_,*x=rows[0]
        u=(t-a)/(b-a)
        lo=split(x[:8],u)[0][-1]/S
        hi=split(x[8:],u)[0][-1]/S
        y={'low':lo,'nom':(lo+hi)/2,'high':hi}[label]
        result.append(f'({j/4:g},{y:.6f})')
    return result
def check_legend():
    # Bound every upper Bernstein piece intersecting the legend's time range.
    # Its left edge is a quarter-second sample, so the plotted chords also fit.
    box=r'\fill[white] (39.5,1.30) rectangle (60,1.80);'
    check(box in Path('paper/main.tex').read_text(),'LEGEND_POSITION')
    for line in Path('results/family.bounds').read_text().splitlines():
        a,b,*controls=map(int,line.split())
        if b>=79*T//2:
            check(max(controls[8:])<13*S//10,'LEGEND_OVERLAP')
def plot():
    check_legend()
    band=series('low')+series('high')[::-1]
    result='\\fill[band] '+' -- '.join(band)+' -- cycle;\n'
    result+='\\draw[sea,very thick] '+' -- '.join(series('nom'))+';\n'
    for t,x in ref.items():
        result+=f'\\fill[ember] ({t},{x/1500:.6f}) circle (1.7pt);\n'
    return result
path=Path('paper/curve.tex')
if sys.argv[1:]==['--write']:path.write_text(plot())
else:check(path.read_text()==plot(),'FIGURE')
