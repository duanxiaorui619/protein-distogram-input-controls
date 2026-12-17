from pathlib import Path
import zipfile, shutil, csv, json, math, hashlib
from xml.etree import ElementTree as ET
import sys
import numpy as np
import pymupdf as fitz

import argparse
parser=argparse.ArgumentParser(description="Rebuild enlarged manuscript and supplementary figures from saved inputs.")
parser.add_argument('--out',type=Path,required=True)
args=parser.parse_args()
SRC=Path(__file__).resolve().parent
FIG=args.out.resolve()
if FIG==SRC or SRC in FIG.parents:
    parser.error('--out must be outside the supplied source directory')
QA=FIG/'diagnostics'
for p in [FIG,QA]: p.mkdir(parents=True,exist_ok=True)
sys.path.insert(0,str(SRC))
from figure_canvas import Canvas,tw,audit,BLUE,ORANGE,PURPLE,INK,GRAY,GRID,BAND_FILL,BAND_EDGE,FRAME,tint
with (SRC/'source_data/Figure3_seed_data.csv').open(encoding='utf-8',newline='') as f:
    seedrows=list(csv.reader(f))[1:]
results={r['family']:r for r in csv.DictReader((SRC/'source_data/PRIMARY_RESULTS.csv').open(encoding='utf-8-sig'))}
data=list(csv.DictReader((SRC/'source_data/Figure2_data.csv').open(encoding='utf-8-sig')))
reports=[]
def txt(c,x,y,s,size=10.5,bold=False,**kw): return c.text(x,y,s,size=size,style='bold' if bold else 'reg',**kw)
def arrow(c,pts):
    for a,b in zip(pts,pts[1:]): c.line(*a,*b,color=INK,width=.8)
    (x,y),(xx,yy)=pts[-2:];a=math.atan2(yy-y,xx-x);v=4
    c.polyline([(xx,yy),(xx-v*math.cos(a-.5),yy-v*math.sin(a-.5)),(xx-v*math.cos(a+.5),yy-v*math.sin(a+.5))],color=INK,fill=INK,close=True)
def save(c,n):
    report=audit(c,f'Figure {n}')
    assert not report['overlaps'] and not report['out_of_page'],report
    c.doc.subset_fonts();c.doc.set_metadata({'title':f'Figure {n}: enlarged labels','creator':'Saved-data figure revision'})
    # Content-sized PDF removes the large margins responsible for reduced review-PDF artwork.
    p=FIG/f'Figure {n}.pdf';c.doc.save(p,deflate=True,garbage=3)
    (FIG/f'Figure {n}.svg').write_text(c.content_svg(),encoding='utf-8')
    pm=c.doc[0].get_pixmap(matrix=fitz.Matrix(3600/c.W,3600/c.W),alpha=False);pm.save(FIG/f'Figure {n}.png')
    c.doc[0].get_pixmap(matrix=fitz.Matrix(1.5,1.5)).save(QA/f'Figure{n}_preview.png')
    sizes=[s['size'] for b in c.doc[0].get_text('dict')['blocks'] if 'lines' in b for l in b['lines'] for s in l['spans']]
    report.update(min_font_pt=min(sizes),max_font_pt=max(sizes),width_pt=c.W,height_pt=c.H)
    reports.append(report)

def fig1():
    c=Canvas(552,758)
    def box(x,y,w,h,title,lines):
        c.rect(x,y,x+w,y+h,fill=(.93,.97,.99),stroke=BLUE,width=.8)
        txt(c,x+8,y+18,title,11,True)
        for j,line in enumerate(lines):
            assert tw(line,10.5)<=w-16,(title,line)
            txt(c,x+8,y+36+14*j,line)
    txt(c,8,18,'A  Common architecture; models trained independently',12,True)
    box(8,34,166,92,'Input representation',['Token contribution +','chain-start embedding +','sinusoidal position; L × 64'])
    box(193,34,175,92,'Transformer encoder ×2',['Width 64; four heads','FFN: 64 → 128 → 64; GELU','Pre-LayerNorm; padding mask'])
    box(387,34,157,92,'Residue states',['Final LayerNorm','H = (h_1, ..., h_L)','L × 64'])
    arrow(c,[(174,80),(193,80)]);arrow(c,[(368,80),(387,80)])
    arrow(c,[(466,126),(466,140),(276,140),(276,150)])
    box(8,150,536,78,'Pair features f_ij: 209 dimensions',[
        'h_i + h_j (64)  |  abs(h_i − h_j) (64)  |  h_i × h_j elementwise (64)',
        'Clipped separation embedding (16) + same-chain indicator (1)'])
    arrow(c,[(276,228),(276,242),(105,242),(105,254)])
    arrow(c,[(276,242),(386,242),(386,254)])
    box(8,254,199,138,'Base: 88,362 parameters',[
        'Pair MLP: 209 → 64 → 90','GELU between linear layers','90 distance logits per pair','Distance loss only'])
    box(227,254,317,138,'Pair-track: 203,597 parameters',[
        'Added separation embedding: 33 × 209','Two blocks: f ← f + MLP(LayerNorm(f))','MLP: 209 → 128 → 209; GELU',
        'Distance head: 209 → 90; aux. head: 209 → 1','Loss: distance loss + 0.1 × contact BCE'])
    arrow(c,[(105,392),(105,404),(276,404),(276,418)])
    arrow(c,[(386,392),(386,404),(276,404)])
    box(8,418,536,75,'Distance output: L × L × 90',[
        'Symmetrise logits: z_ij ← (z_ij + z_ji) / 2; softmax over 90 bins.',
        'Score resolved same-chain pairs with i < j and separation ≥ 4.'])
    txt(c,8,515,'B  Five input variants; independently trained pair-track models',12,True)
    txt(c,8,534,'All add chain-start + position; each model has its own trained weights.')
    rows=[('FullAA','Native tokens; embedding lookup'),('Constant','One token per valid position; embedding lookup'),
          ('Matched composition','20-AA composition × token dictionary; broadcast over L'),
          ('Matched position','Zero token contribution; dictionary bypassed, no gradient'),
          ('Shuffled training','Re-permute each epoch; embedding lookup; native evaluation')]
    for i,(a,b) in enumerate(rows):
        y=546+i*30;c.rect(8,y,544,y+27,stroke=(.6,.65,.7),fill=(.96,.98,1),width=.6)
        txt(c,15,y+18,a,10.5,True);txt(c,152,y+18,b,10.5)
    txt(c,8,717,'Position retains the unused 21 × 64 dictionary in its nominal count.',10.5)
    txt(c,8,734,'Frozen perturbations alter inputs to trained fullAA predictors.',10.5)
    txt(c,8,751,'Reported contacts use the distogram marginal; the aux. head is for training.',10.5,color=BLUE)
    save(c,1)

families=[('A','P1_FHS_fullAA_constant','FHS','constant − fullAA',BLUE),('B','P2_FHS_whole_shuffle','FHS (frozen predictors)','shuffle − original',ORANGE),('C','P3_recentPDB300_fullAA_constant','recent-PDB','constant − fullAA',PURPLE)]
fidelity=[]
def fig2():
    c=Canvas(552,750);left,gap,width=44,24,146
    for i,(letter,family,label,contrast,color) in enumerate(families):
        vals=np.array([float(r['mean_difference']) for r in data if r['family']==family]);s=results[family]
        mean,low,high=[float(s[k]) for k in ['mean','ci_low','ci_high']]
        assert abs(vals.mean()-mean)<1e-12 and len(vals)==int(s['n'])
        x0=left+i*(width+gap);x1=x0+width
        txt(c,x0,18,letter+'  '+label,10.5,True);txt(c,x0,35,contrast)
        txt(c,x0,52,f'n = {len(vals)}')
        txt(c,x0,69,f'range [{vals.min():.3f}, {vals.max():.3f}]',10)
        edges=np.linspace(-.3,.3,31);counts,_=np.histogram(vals,edges)
        ticks,ymax={'A':([0,30,60,90,120],130),'B':([0,50,100,150],190),'C':([0,20,40,60],70)}[letter]
        X=lambda v:x0+(v+.3)/.6*width;Y=lambda v:360-v/ymax*274
        c.rect(X(low),86,X(high),360,fill=BAND_FILL)
        for v in ticks:
            c.line(x0,Y(v),x1,Y(v),color=GRID,width=.5);txt(c,x0-5,Y(v)+3,str(v),10,anchor='end')
        for k,n in enumerate(counts):
            if n: c.rect(X(edges[k])+.1,Y(n),X(edges[k+1])-.1,360,fill=tint(color,.68))
        for v in [low,high]: c.line(X(v),86,X(v),360,color=BAND_EDGE,width=.8,dashes=[3,2])
        c.line(X(mean),86,X(mean),360,color=INK,width=1.4);c.rect(x0,86,x1,360,stroke=FRAME)
        for v in [-.3,0,.3]: txt(c,X(v),377,f'{v:g}',10,anchor='middle')
        lo=math.floor(vals.min()/.2)*.2;hi=math.ceil(vals.max()/.2)*.2
        if hi<=lo: hi=lo+.2
        full_edges=np.arange(lo,hi+1e-9,.2);full_counts,_=np.histogram(vals,full_edges);assert full_counts.sum()==len(vals)
        XX=lambda v:x0+(v-lo)/(hi-lo)*width
        YY=lambda v:690-(math.log10(v)-math.log10(.5))/(math.log10(600)-math.log10(.5))*230
        txt(c,x0,442,letter+' (full range)',11,True)
        for v in [1,10,100]: c.line(x0,YY(v),x1,YY(v),color=GRID);txt(c,x0-5,YY(v)+3,str(v),10,anchor='end')
        for k,n in enumerate(full_counts):
            if n:c.rect(XX(full_edges[k])+.1,YY(n),XX(full_edges[k+1])-.1,690,fill=tint(color,.68))
        c.rect(x0,460,x1,690,stroke=FRAME)
        for v in [lo,0,hi]: txt(c,XX(v),707,f'{v:.1f}' if v else '0',10,anchor='middle')
        fidelity.append({'family':family,'n':len(vals),'focused_count':int(counts.sum()),'mean':mean,'ci_low':low,'ci_high':high,'focused_counts':counts.tolist(),'full_edges':full_edges.tolist(),'full_counts':full_counts.tolist()})
    txt(c,12,223,'count',11,rot=90);txt(c,12,570,'count (log10 scale)',11,rot=90)
    txt(c,294,406,'Saved per-protein (per-chain) effect (nats)',11,anchor='middle')
    c.line(95,730,95,741,color=INK,width=1.5);txt(c,106,740,'Saved mean',10.5)
    c.rect(235,729,248,742,fill=BAND_FILL,stroke=BAND_EDGE);txt(c,258,740,'95% percentile interval (Table 2)',10.5)
    save(c,2)

def fig3():
    c=Canvas(552,410);x0,x1=214,530;X=lambda v:x0+v/.095*(x1-x0)
    for v in [0,.02,.04,.06,.08]:
        x=X(v);c.line(x,25,x,257,color=GRID);txt(c,x,277,f'{v:.2f}',11,anchor='middle')
    shapes=['circle','square','triangle'];seeds=['20261023','20261024','20261025']
    def marker(x,y,k,col,filled):
        fill=col if filled else (1,1,1)
        if k==0: c.circle(x,y,4.8,fill=fill,stroke=col,width=1.2)
        elif k==1: c.rect(x-4.5,y-4.5,x+4.5,y+4.5,fill=fill,stroke=col,width=1.2)
        else:c.polyline([(x,y-5.3),(x-5,y+4.2),(x+5,y+4.2)],fill=fill,color=col,width=1.2,close=True)
    for i,(letter,family,label,contrast,color) in enumerate(families):
        y=61+i*78;s=results[family];lo,hi,mean=[float(s[k]) for k in ['ci_low','ci_high','mean']]
        txt(c,8,y-6,letter+'  '+label,11,True);txt(c,8,y+12,contrast,11)
        c.rect(X(lo),y-8,X(hi),y+8,fill=BAND_FILL)
        for v in [lo,hi]: c.line(X(v),y-9,X(v),y+9,color=BAND_EDGE,width=.9)
        c.line(X(mean)-4,y-17,X(mean)+4,y-17,color=INK,width=1.5)
        rows={r[1]:float(r[2]) for r in seedrows if r[0]==family};assert set(rows)==set(seeds)
        for k,seed in enumerate(seeds):marker(X(rows[seed]),y,k,color,i<2)
    c.line(x0,257,x1,257,color=FRAME)
    txt(c,(x0+x1)/2,304,'Saved per-seed / per-pass effect (nats)',11,anchor='middle')
    for k,seed in enumerate(seeds):marker(35+k*175,334,k,INK,True);txt(c,47+k*175,338,seed,11)
    txt(c,8,365,'Filled: recorded training seeds; open: inferred saved passes',11)
    c.line(12,391,25,391,color=INK,width=1.6);txt(c,34,395,'Mean',11)
    c.rect(115,384,133,397,fill=BAND_FILL);txt(c,144,395,'Conditional 95% interval (Table 2)',11)
    save(c,3)


def figS4():
    c=Canvas(468,540)
    txt(c,8,15,'Supplementary Figure S4  Final-objective discrepancy',11,True)
    txt(c,8,31,'Methods have different units; no common physical scale.',10.5)
    with (SRC/'source_data/FigureS4_data.csv').open(encoding='utf-8-sig') as f:
        rows=list(csv.DictReader(f))
    assert len(rows)==2016
    bins=np.linspace(-19,2,55)
    for j,method in enumerate(['A','B']):
        offset=j*258
        label='objective in squared angstroms' if method=='A' else 'dimensionless weighted objective'
        txt(c,8,53+offset,method+'  Method '+method+' — '+label,11,True)
        sub=[r for r in rows if r['method']==method]
        q=[float(r['abs_delta']) for r in sub if r['sid'].startswith('PDB__1QGP')]
        oth=[float(r['abs_delta']) for r in sub if not r['sid'].startswith('PDB__1QGP')]
        assert (len(oth),len(q))==((1260,180) if method=='A' else (504,72))
        pale=(.63,.81,.87) if method=='A' else (1,.71,.60)
        dark=(.30,.52,.75) if method=='A' else (.77,.22,.31)
        for k,(color,label,n) in enumerate([(pale,'other 7 proteins',len(oth)),(dark,'1QGP mixed reference',len(q))]):
            yy=72+offset+17*k;c.rect(45,yy-9,58,yy,fill=color)
            txt(c,67,yy,label+f' (n = {n})',10.5)
        zeros=sum(v==0 for v in q+oth)
        assert zeros==(151 if method=='A' else 0)
        txt(c,45,106+offset,f'Zeros at 1e-18 display floor: {zeros}',10.5)
        x0,x1=45,455;y0,y1=117+offset,237+offset
        X=lambda v:x0+(v+20)/23*(x1-x0)
        ymax=190 if method=='A' else 84
        Y=lambda v:y1-v/ymax*(y1-y0)
        for v in ([0,50,100,150] if method=='A' else [0,20,40,60,80]):
            c.line(x0,Y(v),x1,Y(v),color=GRID,width=.5)
            txt(c,x0-6,Y(v)+3,str(v),10.5,anchor='end')
        for values,color in [(oth,pale),(q,dark)]:
            counts,_=np.histogram(np.log10(np.maximum(values,1e-18)),bins)
            assert counts.sum()==len(values)
            for k,n in enumerate(counts):
                if n:c.rect(X(bins[k]),Y(n),X(bins[k+1]),y1,fill=color)
        c.rect(x0,y0,x1,y1,stroke=FRAME)
        txt(c,12,(y0+y1)/2,'records',10.5,rot=90)
        for v in [-20,-15,-10,-5,0]:txt(c,X(v),254+offset,str(v),10.5,anchor='middle')
        txt(c,250,272+offset,'log10 |direct final objective − recorded step return|',10.5,anchor='middle')
    save(c,'S4')

fig1();fig2();fig3();figS4()
assert [r['focused_count'] for r in fidelity]==[501,506,287]
(QA/'FIGURE_FONT_QA.json').write_text(json.dumps({'layout':reports,'data_fidelity':fidelity,'no_model_inference':True},indent=2),encoding='utf-8')
print(json.dumps(reports,indent=2))
