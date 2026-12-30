"""Rebuild both Figure 2 panels without modifying the source tables.

Python 3, ReportLab, Arial (or DejaVu Sans), Poppler pdftocairo.
Usage: python3 plot_figure_2.py --out /path/to/an/empty/folder
Default input: ../data/R2_3_corrected_states.tsv relative to this script.
Figure 2 shows the 26 main states; the four additional trimming states are in Table S3.
"""
import argparse
import csv
import hashlib
import math
from pathlib import Path
import subprocess
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor

ROOT = Path(__file__).resolve().parent
SOURCE_SHA = '921d22643f35b16c95cbc38fbb9d97beee3f2f3715a3672c5f1be55e8f0da466'
PEOPLE = ('ORT15', 'ORT16')
ORDER = {'fu': ('raw', 'trim5', 'rescale5', 'rescale12', 'bamrefine5'),
         'nu': ('raw', 'trim5', 'trim10', 'rescale5', 'rescale10', 'rescale12',
                'bamrefine5', 'bamrefine10')}
LABELS = {'raw':'No correction', 'trim5':'Trim-5', 'trim10':'Trim-10',
          'rescale5':'Rescale-5', 'rescale10':'Rescale-10', 'rescale12':'Rescale-12',
          'bamrefine5':'bamRefine-5', 'bamrefine10':'bamRefine-10'}
BLUE, RED = '#2B6CB0', '#C43D3D'
COLORS = (BLUE, RED)
PALE = ('#D7E6F5', '#F6DADA')
INK, GREY = '#18232C', '#49535E'
W,H = 510.24, 331.2
Y0,Y1 = 85.5, 303.5
LAYOUT = [('a', 'fu', 'Full-UDG libraries', 48., 210.),
          ('b', 'nu', 'Non-UDG libraries', 241., 474.)]
def yd(x):
    return Y0+(x+2)*(Y1-Y0)/4

def yr(x):
    return Y0+x*(Y1-Y0)/110

def ensure(condition, message):
    if not condition:
        raise ValueError(message)

def source(path):
    ensure(hashlib.sha256(path.read_bytes()).hexdigest() == SOURCE_SHA, 'Unexpected input version')
    data = {}
    with path.open(encoding='utf-8',newline='') as f:
        for r in csv.DictReader(f, delimiter='\t'):
            if r['scheme'] != 'loco' or r['scope'] != 'primary':
                continue
            name = r['id']
            ensure(name not in data and r['n_blocks']=='22', name)
            data[name] = r
    required = {f'{i}_{lib}_{t}' for i in PEOPLE for lib in ORDER for t in ORDER[lib]}
    extra = {f'{i}_nu_trim3p{n}' for i in PEOPLE for n in (5,10)}
    ensure(set(data) == required | extra and len(required)==26, 'Unexpected panel membership')
    selected = []
    for panel,lib,_,_,_ in LAYOUT:
        for j,t in enumerate(ORDER[lib],1):
            for person in PEOPLE:
                k = f'{person}_{lib}_{t}'
                row = data[k]
                num = {s:float(v) for s,v in row.items() if s not in ('id','scheme','scope')}
                denominator = data[f'{person}_{lib}_raw']['covered']
                d,lo,hi = (num[f] for f in ['delta_pp','delta_lo','delta_hi'])
                ensure(-2 < lo <= d <= hi < 2 and 0 < num['retention_pct'] <= 100, k)
                ensure(abs(100*(num['Dsum']/num['D']-num['Tsum']/num['T'])-d) < 1e-10, k)
                ensure(abs(100*num['covered']/int(denominator)-num['retention_pct']) < 1e-10, k)
                # Retain the primary unweighted analysis's actual endpoints,
                # not a symmetric error bar around the plotted point or an AF-matched CI.
                for sign,endpoint in ((-1,lo),(1,hi)):
                    expected = num['delta_bias_corrected']+sign*num['t_critical']*num['delta_se']
                    ensure(abs(expected-endpoint)<1e-10, k)
                selected.append(dict(panel=panel,order=j,individual=person,library=lib,
                                     treatment=LABELS[t],raw_covered=denominator,**row))
    return selected

def font_setup():
    for folder,normal,bold in [('/System/Library/Fonts/Supplemental','Arial.ttf','Arial Bold.ttf'),
                                ('C:/Windows/Fonts','arial.ttf','arialbd.ttf'),
                                ('/usr/share/fonts/truetype/dejavu','DejaVuSans.ttf','DejaVuSans-Bold.ttf')]:
        if (Path(folder)/normal).exists() and (Path(folder)/bold).exists():
            for tag,fn in [('Regular',normal),('Bold',bold)]:
                font = TTFont(tag, str(Path(folder)/fn))
                ensure(all(ord(c) in font.face.charWidths for c in 'Δ→−'), 'Missing glyph')
                pdfmetrics.registerFont(font)
            return
    raise FileNotFoundError('Arial or DejaVu Sans fonts required')

def draw(path, rows):
    font_setup()
    c = canvas.Canvas(str(path), pagesize=(W,H), invariant=1, pageCompression=1)
    c.setTitle('Figure 2. Damage-associated allele support and covered-site retention')
    c.setAuthor('')
    c.setSubject('Unweighted ΔALT, 95% autosome jackknife intervals and covered-site retention')
    def label(x,y,s,size=8.5,anchor='mid',bold=False,color=INK,angle=0):
        c.saveState()
        c.translate(x,y)
        c.rotate(angle)
        c.setFont('Bold' if bold else 'Regular',size)
        c.setFillColor(HexColor(color))
        {'mid':c.drawCentredString, 'end':c.drawRightString,'start':c.drawString}[anchor](0,0,s)
        c.restoreState()
    def line(x,y,X,Y,col=INK,weight=.65,dash=()):
        c.setLineWidth(weight)
        c.setStrokeColor(HexColor(col))
        c.setDash(list(dash))
        c.line(x,y,X,Y)
    def mark(x,y,i):
        c.setFillColor(HexColor(COLORS[i]))
        if i==0:
            c.circle(x,y,2.06,stroke=0,fill=1)
        else:
            a=c.beginPath()
            a.moveTo(x,y+2.6)
            a.lineTo(x-2.39,y-1.80)
            a.lineTo(x+2.39,y-1.80)
            a.close()
            c.drawPath(a,fill=1,stroke=0)
    def whisker(x,lo,hi,color):
        line(x,lo,x,hi,color,.84)
        for end in (lo,hi):
            line(x-1.96,end,x+1.96,end,color,.86)
    def bar(x,y,w,h,i):
        c.setFillColor(HexColor(PALE[i]))
        c.rect(x-w/2,y,w,h,stroke=0,fill=1)
    rec = {r['id']:r for r in rows}
    for panel,lib,title,left,right in LAYOUT:
        step = (right-left)/len(ORDER[lib])
        bw = 9.15
        groups = [left+(j+.5)*step for j in range(len(ORDER[lib]))]
        label(left-15,315,panel,12,'start',True)
        label((left+right)/2,315,title,10.6,'mid',True)
        series = [[],[]]
        for x,t in zip(groups,ORDER[lib]):
            for i,person in enumerate(PEOPLE):
                r = rec[f'{person}_{lib}_{t}']
                center = x + (i-.5)*bw
                bar(center,Y0,bw-.25,yr(float(r['retention_pct']))-Y0,i)
                series[i].append([x + (i-.5)*5.85]+[yd(float(r[f])) for f in ('delta_pp','delta_lo','delta_hi')])
            label(x+1.5,Y0-8.3,LABELS[t],8.35,'end',angle=34)
        for tick in range(-4,5):
            v=tick/2
            y=yd(v)
            if tick==0:
                line(left,y,right,y,'#454D55',.8,(3.2,2.25))
            elif abs(tick)<4:
                line(left,y,right,y,'#C6CDD2',.39,(1,1.95))
            line(left-2.7,y,left,y)
            if lib=='fu':
                label(left-4.8,y-2.9,('0' if v==0 else f'{v:.1f}'.replace('-','−')),8.2,'end')
        for v in range(0,101,20):
            line(right,yr(v),right+2.6,yr(v),GREY,.55)
            label(right+4.5,yr(v)-2.65,str(v),7.9,'start',color=GREY)
        line(left,Y0,right,Y0)
        line(left,Y0,left,Y1)
        line(right,Y0,right,Y1,GREY,.55)
        for x in groups:
            line(x,Y0,x,Y0-2.4)
        for i,pts in enumerate(series):
            for (x,y,*_), (xp,yp,*_) in zip(pts,pts[1:]):
                line(x,y,xp,yp,COLORS[i],1.02)
        for i,pts in enumerate(series):
            for x,y,lo,hi in pts:
                whisker(x,lo,hi,COLORS[i])
                mark(x,y,i)
    label(10.4,(Y0+Y1)/2,'ΔALT: C→T/G→A SNPs minus transversions',8.95,angle=90)
    label(21.5,(Y0+Y1)/2,'(percentage points)',8.95,angle=90)
    label(W-5.8,(Y0+Y1)/2,'Covered-site retention (%)',9.2,color=GREY,angle=90)
    for i,x in enumerate([89,155]):
        line(x-9,26,x+9,26,COLORS[i],1.15)
        mark(x,26,i)
        label(x+13,23,PEOPLE[i],8.6,'start')
    for i in [0,1]:
        bar(223+8*i,21,7.6,10,i)
    label(240,23,'Covered-site retention',8.6,'start')
    whisker(350,21,31,GREY)
    label(359,23,'95% CI for ΔALT',8.6,'start')
    line(121,9.2,141,9.2,'#454D55',.8,(3.2,2.25))
    label(146,6.3,'Equal mean ALT fractions at C→T/G→A SNPs and transversions',8.6,'start')
    c.showPage()
    c.save()

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',type=Path,default=ROOT.parent/'data'/'R2_3_corrected_states.tsv')
    p.add_argument('--out',type=Path,required=True)
    args=p.parse_args()
    rows=source(args.input)
    args.out.mkdir(parents=True,exist_ok=True)
    base=args.out/'Figure_2'
    pdf=base.with_suffix('.pdf')
    tsv=args.out/'Figure_2_source_data.tsv'
    ensure(not any(a.exists() for a in [pdf,base.with_suffix('.png'),tsv]), 'Choose a fresh output directory')
    draw(pdf,rows)
    with tsv.open('x',encoding='utf-8',newline='') as out:
        writer=csv.DictWriter(out,delimiter='\t',fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    subprocess.run(['pdftocairo','-singlefile','-png','-r','600',str(pdf),str(base)],check=True)
    print('Wrote 26 states, 22-autosome intervals and retention:',args.out)

if __name__ == '__main__':
    main()
