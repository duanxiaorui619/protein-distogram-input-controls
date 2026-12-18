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
ink='#17283D';mut='#3D5064';line='#CFDBE6';pale='#EDF3F8';slate='#566D81'
cols=['#38499A','#007E74'];faint=['#E3E9FA','#D8F1EC']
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
 if z<11:z=11
 fs.append(z);f='B' if b else 'A'
 t=str(t);tw=fm.stringWidth(t,f,z);x-=tw*{'l':0,'c':.5,'r':1}[a]
 if x<-.01 or x+tw>W+.01 or y<z*.72 or y>H-1:print('overflow!',x,y,tw,t)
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
def ln(x,y,x1,y1,clr=line,wd=.78,dash=None):path([(x,y),(x1,y1)],clr,wd,None,dash)
def box(x,y,w,h,fill=pale):path([(x,y),(x+w,y),(x+w,y+h),(x,y+h)],fill,0,fill)
def sym(x,y,j,r=4):
 clr=cols[j]
 if j==1:
  r*=1.26;path([(x,y-r),(x+r,y),(x,y+r),(x-r,y)],clr,0,clr)
 else:
  c.setFillColor(HexColor(clr));c.circle(x,H-y,r,stroke=0,fill=1)
  s.append(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{clr}"/>')
def arr(x,y,x1):
 ln(x,y,x1-4,y,slate,1.15);path([(x1-5,y-3),(x1,y),(x1-5,y+3)],slate,0,slate)
def hdr(k,y,name):
 panel(k,y);txt(26,y,name,13.5,True)
def panel(k,y):
 box(3,y-13.1,17,17,'#243F60')
 txt(11.5,y-.2,k,12.6,True,'#FFFFFF','c')
def band(y,h):
 box(3,y,464,h,'#EAF1F8')
def strip(y,h):
 box(3,y,464,h,'#F3F7FB')
def fmt(x,n=3):return (('%+.*f'%(n,x)) if x else '0').replace('-','−')
def fig1():
 init(1,419)
 hdr('A',16,'Input conditions')
 txt(466,16,'Same positions and chain boundaries',10.5,False,mut,'r')
 for j,(label,seq,desc) in enumerate([('Native','MKTLGA','Residue identities retained'),('Constant','111111','One token at every position')]):
  y=37+29*j
  txt(25,y+4,label,11.5,True,cols[j])
  for i,lett in enumerate(seq):
   x=92+i*26;box(x,y-11,23,22,faint[j]);ln(x+1,y+10.8,x+22,y+10.8,cols[j],1.65,[3.5,2] if j else None);txt(x+11.5,y+4,lett,12.4,True,cols[j],'c')
  arr(256,y,279);txt(291,y+4,desc,10.8)
 ln(4,89,466,89)
 hdr('B',110,'Predictors trained separately for each input')
 for j,label in enumerate(['Base','Pair-track']):
  y=135+35*j;txt(25,y+4,label,11.5,True)
  for l,r,q in [(92,176,'Encoder'),(200,334,['Pair features','Pair features + 2 blocks'][j]),(358,466,'90 distance bins')]:
   box(l,y-13,r-l,26,pale if l!=200 or j==0 else '#DBE4F8')
   if l==200 and j==1:box(l,y-13,2.6,26,cols[0])
   txt((l+r)/2,y+3.7,q,10.5,l==200 and j==1,cols[0] if l==200 and j==1 else ink,'c')
  for x in [179,337]:arr(x,y,x+18)
 ln(267,183,267,194,slate,1);ln(267,194,279,194,slate,1)
 txt(286,198,'Auxiliary contact loss',10.6,False,mut)
 txt(25,216,'Same encoder design, separate weights',10.5,False,mut)
 ln(4,228,466,228)
 hdr('C',249,'Evaluation sets')
 txt(466,249,'Epochs 20 and 40',10.5,False,mut,'r')
 band(259,38);strip(326,29)
 for x,t in [(25,'Predictor'),(149,'Training size')]:txt(x,274,t,10.7,True)
 for j,(x,lab,desc) in enumerate([(292,'FHS-512','512 proteins'),(413,'Holdout','300 chains')]):
  sym(x-29,270,j,3.5);txt(x+5,274,lab,11,True,cols[j],'c')
  txt(x,291,desc,10.5,False,mut,'c')
 txt(183,291,'Proteins',10.5,False,mut,'c')
 for i,(q,n,use) in enumerate([('Base','1,024',[1,0]),('Pair-track','1,024',[1,1]),('Pair-track','1,536',[0,1])]):
  y=311+i*29
  if i==1:ln(292,y,413,y,slate,1.55)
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
 band(23,21);strip(92,45);strip(198,44)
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
   txt(7,y+3.7,names[j],11.3,True,cols[j])
   if ep!='change':txt(91,y+3.7,ep,11.3,False,ink,'c')
   ln(X(l),y,X(h),y,cols[j],2.05)
   for q in [l,h]:ln(X(q),y-4,X(q),y+4,cols[j],1.45)
   sym(X(m),y,j,4.7)
   txt(368,y+3.7,fmt(m),11.3,True,cols[j],'r')
   txt(424,y+3.7,'['+fmt(l).replace('+','')+', '+fmt(h).replace('+','') +']',11,False,ink,'c')
  ln(X(lo),yf,X(hi),yf,slate,.8)
 txt(7,37,'Test set',11,True,ink);txt(91,37,'Epoch',11,True,ink,'c')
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
  panel('AB'[j],y);txt(42,y,['Historical set','Independent holdout'][j],13,True)
  sym(31,y-4,j,4.1)
  txt(466,y,str(N)+' total     '+str(sum(vals<0))+' decreased     '+str(sum(vals>0))+' increased',11,False,ink,'r')
  for k,(x0,x1,lo,hi,ticks) in enumerate([(42,202,-2.4,.6,[-2,-1,0,.5]),(260,456,-.15,.15,[-.15,-.075,0,.075,.15])]):
   X=lambda v:x0+(x1-x0)*(v-lo)/(hi-lo)
   Y=lambda p:y+111-74*p
   txt(x0,y+24,['Cumulative share  ·  Full range','Detail'][k],10.5,True,mut)
   if k:
    ln(x1-98,y+20,x1-80,y+20,ink,1.25,[4,2.5]);txt(x1,y+24,'Mean  '+fmt(mean,4),10.5,True,ink,'r')
   box(x0,Y(1),x1-x0,Y(0)-Y(1),'#F7F9FC')
   for f in [0,.5,1]:
    ln(x0,Y(f),x1,Y(f),line,.65);txt(x0-6,Y(f)+3.4,str(round(100*f))+'%',10.5,False,mut,'r')
   step=[(x0,Y(sum(vals<=lo)/N))]
   for m,v in enumerate(vals):
    if lo<v<=hi:step.extend([(X(v),Y(m/N)),(X(v),Y((m+1)/N))])
   step.append((x1,Y(sum(vals<=hi)/N)))
   path([(x0,Y(0))]+step+[(x1,Y(0))],faint[j],0,faint[j])
   ln(x0,Y(.5),x1,Y(.5),'#B6C7D7',.6)
   ln(X(0),Y(0),X(0),Y(1),slate,1.05)
   if k:ln(X(mean),Y(0),X(mean),Y(1),ink,1.45,[4,2.5])
   path(step,cols[j],2.05)
   ln(x0,Y(0),x1,Y(0),slate,.75)
   for t in ticks:
    ln(X(t),Y(0),X(t),Y(0)+3,slate,.8)
    txt(X(t),Y(0)+15,('%g'%t).replace('-','−'),10.5,t==0,mut,'c')
  ln(4,y+135,466,y+135)
 hdr('C',322,'Mean change by training seed')
 for j,x in enumerate([329,404]):
  sym(x,318,j,3.6);txt(x+9,322,names[j],10.5,True,cols[j])
 X=lambda x:105+348*(x+.082)/.082
 strip(355,22)
 for t in [-.08,-.06,-.04,-.02,0]:
  x=X(t);ln(x,333,x,400,line if t else slate,.7 if t else 1)
  txt(x,414,fmt(t,2),10.5,t==0,mut,'c')
 for i,seed in enumerate(sorted(set(r['seed'] for r in ss))):
  y=344+22*i
  txt(25,y+3.5,seed,11.2,False,mut)
  xs=[X(float(next(r['D_nats'] for r in ss if r['set']==name and r['seed']==seed))) for name in names]
  ln(*[xs[0],y,xs[1],y],'#748CA1',1.4)
  for j,x in enumerate(xs):sym(x,y,j,4.5)
 ln(105,400,453,400,slate,.7)
 txt(235,434,'Change in sequence advantage, D (nats)',11,True,ink,'c')
 done()
def graphical_abstract():
    """Render the optional graphical abstract from the deposited S3 results."""
    from PIL import Image,ImageDraw,ImageFont
    import statistics
    d=K.parent.parent / "S3"
    S=4
    def point(x,y):return (int(x*S),int(y*S))
    img=Image.new('RGB',point(1140,580),'white');g=ImageDraw.Draw(img)
    ink='#17283D';grey='#3D5064';indigo='#38499A';teal='#007E74';light='#CFDBE6'
    def text(x,y,t,z=20,b=False,c=ink,anchor='lm'):
     font=ImageFont.truetype(str(folder / found[int(b)]),round(z*S))
     g.text(point(x,y),t,font=font,fill=c,anchor=anchor)
    def line(a,b,x,y,c=light,w=1.4):
     g.line([point(a,b),point(x,y)],fill=c,width=round(w*S))
    def marker(x,y,w):
     r=8.0
     if w==0:g.ellipse([point(x-r,y-r),point(x+r,y+r)],fill=indigo)
     else:g.polygon([point(x-10,y),point(x,y-10),point(x+10,y),point(x,y+10)],fill=teal)
    def rows(n):
     with (d/(n+'.csv')).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
    scores=[r for r in rows('scores') if r['dataset']=='Holdout' and r['train_n']=='1024']
    loss=[[statistics.fmean(float(t['nll']) for t in scores if t['input']==i and t['epoch']==e) for i in ('native','constant')] for e in ('20','40')]
    ece=[[float(r[i]) for i in ('native','constant')] for a in ('pooled','protein') for r in rows('calibration') if r['train_n']=='1024' and r['seed']=='mean' and r['aggregation']==a]
    g.rectangle([point(0,0),point(1140,114)],fill='#EFF4F9')
    g.rectangle([point(0,0),point(9,114)],fill=indigo)
    text(32,42,'Comparing inputs for protein distograms',32,True)
    text(33,84,'Pair-track   /   1,024 training chains   /   300 holdout chains   /   3 fixed seeds',21,False,grey)
    marker(814,41,0);text(832,41,'Native sequence',22,True,indigo)
    marker(814,82,1);text(832,82,'Constant input',22,True,teal)
    line(32,115,1108,115,'#9CA4B2',1.8);line(570,139,570,550,light,1.8)
    for x,h,sub,labels,vals,start,end,ticks,prec in [
    (32,'The loss gap narrows','Mean negative log-likelihood (nats)',('Epoch 20','Epoch 40'),loss,3.52,3.64,[3.52,3.55,3.58,3.61,3.64],5),
    (602,'Calibration rankings reverse','Mean contact calibration error at epoch 20',('Pooled pairs','Per chain'),ece,0,.016,[0,.004,.008,.012,.016],6)]:
     text(x,153,h,26,True,indigo if x==32 else teal);text(x,188,sub,21,False,grey)
     L=x+33;R=x+470
     def X(v):return L+(v-start)/(end-start)*(R-L)
     for tick in ticks:
      X0=X(tick)
      for top in (262,376):line(X0,top,X0,top+32,'#D4D9E0',1.5)
      text(X0,456,str(tick),20,False,grey,'mm')
     for iy,vs in enumerate(vals):
      Y=278+iy*114
      text(x,Y-52,labels[iy],21,True)
      line(L,Y,R,Y,'#C4C9D2',1.7)
      line(X(vs[0]),Y,X(vs[1]),Y,'#778294',3.5)
      for a,v in enumerate(vs):
       xx=X(v);marker(xx,Y,a)
       txt=f'{v:.{prec}f}'
       if x==602 and iy==0:text(xx,Y+(26 if a==1 else -23),txt,21,True,indigo if a==0 else teal,'mm')
       else:text(xx,Y+26,txt,21,True,indigo if a==0 else teal,'mm')
     line(x,483,x+500,483,light)
    text(32,512,'Both losses rise. Native input retains',20,False)
    text(32,540,'a smaller average advantage at epoch 40.',20,False)
    text(602,512,'Lower error switches from constant to native',20,False)
    text(602,540,'in the mean and in two of three runs.',20,False)
    img.save(F/'Graphical_Abstract.png',dpi=(600,600))

if __name__=='__main__':
    fig1()
    fig2()
    fig3()
    if '--graphical-abstract' in sys.argv:
        graphical_abstract()
