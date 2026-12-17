from pathlib import Path
import csv, os, math, sys
import numpy as np
K = Path(__file__).resolve().parent / 'figures'
F = K.parent / 'rendered'
F.mkdir(exist_ok=True)
names = ['FHS-512','Holdout']
def rows(path):
    with (K / path).open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont
from xml.sax.saxutils import escape
locations = [Path(os.environ.get('FIGURE_FONT_DIR',str(K.parent/'fonts'))), Path(os.environ.get('WINDIR','Windows'))/'Fonts',Path('/usr/share/fonts/truetype/liberation2'),Path('/usr/share/fonts/truetype/dejavu')]
for folder in locations:
    choices = [('arial.ttf','arialbd.ttf'),('Arial.ttf','Arial Bold.ttf'),('LiberationSans-Regular.ttf','LiberationSans-Bold.ttf'),('DejaVuSans.ttf','DejaVuSans-Bold.ttf')]
    found = next((fs for fs in choices if all((folder/f).is_file() for f in fs)),None)
    if found:break
if not found:
    raise RuntimeError('Set FIGURE_FONT_DIR to a directory with Arial, Liberation Sans or DejaVu Sans regular and bold fonts.')
for tag,fn in zip(['A','B'],found):
    fm.registerFont(TTFont(tag,str(folder/fn)))
print('Typefaces:',found)
W=166/25.4*72
ink='#191D24';mut='#363D47';line='#D3D8DF';pale='#F1F3F6';slate='#606977'
cols=['#394F84','#158778'];faint=['#E5EAF5','#DDF1EB']
def init(num,h):
 global c,s,H,stem,fs
 stem='Figure'+str(num);H=h;fs=[]
 c=canvas.Canvas(str(F/(stem+'.pdf')),pagesize=(W,H),invariant=1)
 c.setTitle('Protein distogram evaluation | Figure '+str(num));c.setAuthor('')
 s=[f'<svg xmlns="http://www.w3.org/2000/svg" width="166mm" height="{H*25.4/72:.4f}mm" viewBox="0 0 {W} {H}">','<rect width="100%" height="100%" fill="white"/>']
def done():
 c.showPage();c.save()
 (F/(stem+'.svg')).write_text('\n'.join(s+['</svg>']),encoding='utf-8')
 print(stem,'size',W,H,'type',min(fs),max(fs))
def txt(x,y,t,z=11,b=False,col=ink,a='l'):
 if z<11:z=10.75
 fs.append(z);f='B' if b else 'A'
 t=str(t);tw=fm.stringWidth(t,f,z);x-=tw*{'l':0,'c':.5,'r':1}[a]
 if x<0 or x+tw>W or y<z*.72 or y>H-1:print('overflow!',x,y,tw,t)
 c.setFillColor(HexColor(col));c.setFont(f,z);c.drawString(x,H-y,t)
 s.append(f'<text x="{x}" y="{y}" font-family="Arial, sans-serif" font-weight="{700 if b else 400}" font-size="{z}" fill="{col}">{escape(t)}</text>')
 return x+tw
def path(pts,clr=ink,wd=1,fill=None,dash=None):
 p=c.beginPath();p.moveTo(pts[0][0],H-pts[0][1])
 for x,y in pts[1:]:p.lineTo(x,H-y)
 if fill:p.close();c.setFillColor(HexColor(fill))
 c.setLineWidth(wd);c.setStrokeColor(HexColor(clr));c.setLineJoin(1);c.setDash(dash or [])
 c.drawPath(p,stroke=int(wd>0),fill=int(bool(fill)))
 st=' '.join('%.4f,%.4f'%xy for xy in pts)
 d=' stroke-dasharray="'+' '.join(str(q) for q in dash)+'"' if dash else ''
 tag='polygon' if fill else 'polyline'
 s.append(f'<{tag} points="{st}" stroke="{clr}" stroke-width="{wd}" stroke-linejoin="round" fill="{fill or "none"}"{d}/>')
def ln(x,y,x1,y1,clr=line,wd=.7,dash=None):path([(x,y),(x1,y1)],clr,wd,None,dash)
def box(x,y,w,h,fill=pale):path([(x,y),(x+w,y),(x+w,y+h),(x,y+h)],fill,0,fill)
def sym(x,y,j,r=4):
 clr=cols[j]
 if j==1:
  r*=1.24;path([(x,y-r),(x+r,y),(x,y+r),(x-r,y)],clr,0,clr)
 else:
  c.setFillColor(HexColor(clr));c.circle(x,H-y,r,stroke=0,fill=1)
  s.append(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{clr}"/>')
def arr(x,y,x1):
 ln(x,y,x1-4,y,slate,1.15);path([(x1-5,y-3),(x1,y),(x1-5,y+3)],slate,0,slate)
def hdr(k,y,name):
 txt(4,y,k,15,True);txt(25,y,name,13,True)
def fmt(x,n=3):return (('%+.*f'%(n,x)) if x else '0').replace('-','−')
def fig1():
 init(1,419)
 hdr('A',16,'Input conditions')
 txt(466,16,'Same positions and chain boundaries',10.5,False,mut,'r')
 for j,(label,seq,desc) in enumerate([('Native','MKTLGA','Residue identities retained'),('Constant','111111','One token at every position')]):
  y=37+29*j
  txt(25,y+4,label,11.5,True)
  for i,lett in enumerate(seq):
   x=92+i*26;box(x,y-11,23,22,faint[j]);ln(x+1,y+10.8,x+22,y+10.8,cols[j],1.15,[3.5,2] if j else None);txt(x+11.5,y+4,lett,12,True,ink,'c')
  arr(256,y,279);txt(291,y+4,desc,10.8)
 ln(4,89,466,89)
 hdr('B',110,'Predictors trained separately for each input')
 for j,label in enumerate(['Base','Pair-track']):
  y=135+35*j;txt(25,y+4,label,11.5,True)
  for l,r,q in [(92,176,'Encoder'),(200,334,['Pair features','Pair features + 2 blocks'][j]),(358,466,'90 distance bins')]:
   box(l,y-13,r-l,26,pale if l!=200 or j==0 else '#E1E6EF')
   txt((l+r)/2,y+3.7,q,10.5,l==200 and j==1,ink,'c')
  for x in [179,337]:arr(x,y,x+18)
 ln(267,183,267,194,slate,1);ln(267,194,279,194,slate,1)
 txt(286,198,'Auxiliary contact loss',10.6,False,mut)
 txt(25,216,'Same encoder design, separate weights',10.5,False,mut)
 ln(4,228,466,228)
 hdr('C',249,'Evaluation sets')
 txt(466,249,'Epochs 20 and 40',10.5,False,mut,'r')
 for x,t in [(25,'Predictor'),(149,'Training size')]:txt(x,274,t,10.7,True)
 for j,(x,lab,desc) in enumerate([(292,'FHS-512','512 proteins'),(413,'Holdout','300 chains')]):
  sym(x-29,270,j,3.5);txt(x+5,274,lab,11,True,ink,'c')
  txt(x,291,desc,10.5,False,mut,'c')
 txt(183,291,'Proteins',10.5,False,mut,'c')
 for i,(q,n,use) in enumerate([('Base','1,024',[1,0]),('Pair-track','1,024',[1,1]),('Pair-track','1,536',[0,1])]):
  y=311+i*29
  if i==1:ln(292,y,413,y,slate,1.15)
  txt(25,y+4,q,11.3,False);txt(183,y+4,n,11.3,False,ink,'c')
  for j,x in enumerate([292,413]):
   if use[j]:sym(x,y,j,4.5)
   else:txt(x,y+3,'—',11,False,mut,'c')
 ln(5,297,466,297);ln(5,384,466,384)
 txt(25,405,'The linked symbols denote the same 12 Pair-track checkpoints.',11,False)
 done()
def fig2():
 init(2,291)
 rr=rows(K/'Figure2.csv')
 hdr('A',16,'Sequence advantage by endpoint')
 txt(368,37,'Mean',11,True,ink,'r');txt(424,37,'95% interval',11,True,ink,'c')
 lo=-.066;hi=.102
 X=lambda q:123+(q-lo)*196/(hi-lo)
 def panel(yi,yf,labels,ys):
  ticks=[-.06,-.03,0,.03,.06,.09]
  for xx in ticks:
   x=X(xx);ln(x,yi,x,yf,ink if not xx else line,1 if not xx else .65,None if xx else [3,2.5])
   txt(x,yf+14,fmt(xx,2).replace('+',''),10.5,not xx,mut,'c')
  for k,(ep,y) in enumerate(zip(labels,ys)):
   j=k%2;v=next(e for e in rr if e['endpoint']==ep and e['set']==names[j])
   m,l,h=[float(v[i]) for i in ['estimate','low95','high95']]
   txt(5,y+3.7,names[j],11.3,False,ink)
   if ep!='change':txt(91,y+3.7,ep,11.3,False,ink,'c')
   ln(X(l),y,X(h),y,cols[j],1.85)
   for q in [l,h]:ln(X(q),y-4,X(q),y+4,cols[j],1.45)
   sym(X(m),y,j,4.7)
   txt(368,y+3.7,fmt(m),11,True,ink,'r')
   txt(424,y+3.7,'['+fmt(l).replace('+','')+', '+fmt(h).replace('+','') +']',11,False,ink,'c')
  ln(X(lo),yf,X(hi),yf,slate,.8)
 txt(5,37,'Test set',11,True,ink);txt(91,37,'Epoch',11,True,ink,'c')
 txt(221,37,'NLL difference (nats)',11,True,ink,'c')
 ln(4,44,466,44,slate,.7);ln(4,91,466,91,line,.5)
 panel(44,137,['20','20','40','40'],[56,78,104,126])
 ln(4,165,466,165)
 hdr('B',187,'Paired change in advantage')
 txt(466,187,'Epoch 40 − epoch 20 (nats)',10.5,True,mut,'r')
 panel(197,243,['change','change'],[209,231])
 txt(123,280,'Decrease',11,False,ink)
 txt(319,280,'Increase',11,False,ink,'r')
 done()
def fig3():
 init(3,440)
 rr=rows(K/'Figure3_AB.csv');ss=rows(K/'Figure3_C.csv')
 for j,y in enumerate([16,166]):
  vals=np.sort([float(r['D_nats']) for r in rr if r['set']==names[j]])
  N=len(vals);mean=vals.mean()
  txt(4,y,'AB'[j],15,True);txt(40,y,['Historical set','Independent holdout'][j],13,True)
  sym(29,y-4,j,3.7)
  txt(466,y,str(N)+' total     '+str(sum(vals<0))+' decreased     '+str(sum(vals>0))+' increased',11,False,ink,'r')
  for k,(x0,x1,lo,hi,ticks) in enumerate([(42,202,-2.4,.6,[-2,-1,0,.5]),(260,456,-.15,.15,[-.15,-.075,0,.075,.15])]):
   X=lambda v:x0+(x1-x0)*(v-lo)/(hi-lo)
   Y=lambda p:y+111-74*p
   txt(x0,y+24,['Cumulative share  ·  Full range','Detail'][k],10.5,True,mut)
   if k:
    ln(x1-98,y+20,x1-80,y+20,ink,1.25,[4,2.5]);txt(x1,y+24,'Mean  '+fmt(mean,4),10.5,True,ink,'r')
   for f in [0,.5,1]:
    ln(x0,Y(f),x1,Y(f),line,.65);txt(x0-6,Y(f)+3.4,str(round(100*f))+'%',10.5,False,mut,'r')
   step=[(x0,Y(sum(vals<=lo)/N))]
   for m,v in enumerate(vals):
    if lo<v<=hi:step.extend([(X(v),Y(m/N)),(X(v),Y((m+1)/N))])
   step.append((x1,Y(sum(vals<=hi)/N)))
   path([(x0,Y(0))]+step+[(x1,Y(0))],faint[j],0,faint[j])
   ln(x0,Y(.5),x1,Y(.5),'#C3CAD4',.6)
   ln(X(0),Y(0),X(0),Y(1),slate,1.05)
   if k:ln(X(mean),Y(0),X(mean),Y(1),ink,1.25,[4,2.5])
   path(step,cols[j],1.85)
   ln(x0,Y(0),x1,Y(0),slate,.75)
   for t in ticks:
    ln(X(t),Y(0),X(t),Y(0)+3,slate,.8)
    txt(X(t),Y(0)+15,('%g'%t).replace('-','−'),10.5,t==0,mut,'c')
  ln(4,y+135,466,y+135)
 hdr('C',322,'Mean change by training seed')
 for j,x in enumerate([329,404]):
  sym(x,318,j,3.6);txt(x+9,322,names[j],10.5,True,ink)
 X=lambda x:105+348*(x+.082)/.082
 for t in [-.08,-.06,-.04,-.02,0]:
  x=X(t);ln(x,333,x,400,line if t else slate,.7 if t else 1)
  txt(x,414,fmt(t,2),10.5,t==0,mut,'c')
 for i,seed in enumerate(sorted(set(r['seed'] for r in ss))):
  y=344+22*i
  txt(25,y+3.5,seed,10.8)
  xs=[X(float(next(r['D_nats'] for r in ss if r['set']==name and r['seed']==seed))) for name in names]
  ln(*[xs[0],y,xs[1],y],'#929CAA',1.4)
  for j,x in enumerate(xs):sym(x,y,j,4)
 ln(105,400,453,400,slate,.7)
 txt(235,434,'Change in sequence advantage, D (nats)',11,True,ink,'c')
 done()
if __name__=='__main__':fig1();fig2();fig3()
