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
 stem='FigureS'+str(num);H=h;fs=[]
 c=canvas.Canvas(str(F/(stem+'.pdf')),pagesize=(W,H),invariant=1)
 c.setTitle('Protein distogram evaluation | Figure S'+str(num));c.setAuthor('')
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

def left(x,y,t):txt(x,y,t,10.5,True,mut)
def right(x,y,t):txt(x,y,t,10.5,True,mut,'r')
def tick(x,y,t):txt(x,y,str(t).replace('-','−'),10.5,False,mut,'c')
def fc(x,n=4):return ('%.*f'%(n,x)).replace('-','−')
def dash(x,y,w=18):ln(x,y,x+w,y,ink,1.5,[4,2])
def tokens(x,y,tokens,color):
 for t in tokens:
  box(x,y-11,22,22,faint[color]);ln(x+1,y+10.8,x+21,y+10.8,cols[color],1.65,[3.5,2] if color else None);txt(x+11,y+4,t,12.4,True,cols[color],'c');x+=25
def p1():
 init(1,383)
 hdr('A',17,'Separately trained predictors')
 band(27,22);left(25,41,'Condition');left(152,41,'Training input');left(321,41,'Test input')
 for j,(name,msg,items,test) in enumerate([
 ('Native','Residue identities','MKTLGA','MKTLGA'),
 ('Constant','One token','111111','111111'),
 ('Composition','Mean embedding','μμμμμμ','μμμμμμ'),
 ('Position only','Zero token vector','000000','000000'),
 ('Shuffled training','New order each epoch','TLKGAM','MKTLGA')]):
  y=69+j*48;ln(4,y-20,466,y-20)
  txt(25,y,name,11.2,True);txt(25,y+15,msg,10.5,False,mut)
  tokens(152,y+3,items,int(j!=0));tokens(321,y+3,test,int(test!='MKTLGA'))
 ln(4,288,466,288,slate,1)
 hdr('B',312,'Fixed native predictor')
 txt(25,337,'Test-time shuffle',11,True);txt(25,354,'Weights held fixed',10.5,False,mut)
 tokens(152,342,'MKTLGA',0);arr(302,342,316);tokens(321,342,'TGAKML',1)
 txt(25,377,'Every condition retains the chain length and positional information.',10.6,False,mut)
 done()
def p2():
 init(2,484)
 for j,ref in enumerate(REF):
  y=17+j*154;vals=np.sort([float(r['mean_difference']) for r in D if r['family']==ref['family']])
  N=len(vals);mn=float(ref['mean'])
  assert abs(vals.mean()-mn)<1e-12 and len(vals)==int(ref['n'])
  hdr('ABC'[j],y,['FHS-512  ·  Constant − native','FHS-512  ·  Shuffled − original','Historical recent-PDB  ·  Constant − native'][j])
  right(466,y,'n = '+str(N))
  for k,(x0,x1,lo,hi,tt) in enumerate([(43,204,-1.5,1.5,[-1.5,-.75,0,.75,1.5]),(260,454,-.3,.3,[-.3,-.15,0,.15,.3])]):
   X=lambda v:x0+(x1-x0)*(v-lo)/(hi-lo)
   Y=lambda p:y+108-70*p
   left(x0,y+24,['Cumulative share  ·  Full range','Detail'][k])
   if k:dash(357,y+20);right(x1,y+24,'Mean  '+fc(mn))
   box(x0,Y(1),x1-x0,Y(0)-Y(1),'#F7F9FC')
   for f in [0,.5,1]:
    ln(x0,Y(f),x1,Y(f));txt(x0-6,Y(f)+3.4,str(round(100*f))+'%',10.5,False,mut,'r')
   step=[(x0,Y(sum(vals<=lo)/N))]
   for m,v in enumerate(vals):
    if lo<v<=hi:step.extend([(X(v),Y(m/N)),(X(v),Y((m+1)/N))])
   step.append((x1,Y(sum(vals<=hi)/N)))
   path([(x0,Y(0))]+step+[(x1,Y(0))],faint[0],0,faint[0])
   ln(x0,Y(.5),x1,Y(.5),'#B6C7D7',.65)
   ln(X(0),Y(0),X(0),Y(1),slate,1.1)
   path(step,cols[0],2.0)
   if k:ln(X(mn),Y(0),X(mn),Y(1),ink,1.35,[4,2.5])
   ln(x0,Y(0),x1,Y(0),slate,.75)
   for t in tt:
    ln(X(t),Y(0),X(t),Y(0)+3,slate,.8);tick(X(t),Y(0)+15,'%g'%t)
  if j<2:ln(4,y+134,466,y+134)
 txt(235,476,'Difference in negative log-likelihood (nats)',11.5,True,ink,'c')
 done()
def p3():
 init(3,445)
 X=lambda x:115+x*285/.09
 for j,ref in enumerate(REF):
  y=17+j*137
  hdr('ABC'[j],y,['FHS-512  ·  Constant − native','FHS-512  ·  Shuffled − original','Historical recent-PDB  ·  Constant − native'][j])
  ls=[r for r in S if r['family']==ref['family']]
  assert len(ls)==3
  strip(y+78,22)
  for x in [0,.03,.06,.09]:
   ln(X(x),y+12,X(x),y+101,line,.75)
   if j==2:tick(X(x),y+116,('%g'%x))
  for h,r0 in enumerate(ls):
   q=y+24+h*20;v=float(r0['mean_difference']);x=X(v)
   txt(25,q+4,'Pass '+str(h+1) if j==2 else r0['seed'],10.8,False,mut)
   if j<2:sym(x,q,0,3.9)
   else:path([(x-4,q),(x,q-4.5),(x+4,q),(x,q+4.5)],cols[1],1.6,'#FFFFFF')
   txt(464,q+3.7,fc(v),11.2,False,cols[int(j==2)],'r')
  v,l,h=[float(ref[k]) for k in ('mean','ci_low','ci_high')]
  q=y+89
  txt(25,q+4,'Mean (95% CI)',10.5,True)
  ln(X(l),q,X(h),q,ink,1.7)
  for x in (l,h):ln(X(x),q-4,X(x),q+4,ink,1.3)
  box(X(v)-3.4,q-3.4,6.8,6.8,ink)
  txt(464,q+3.7,fc(v),11.2,True,ink,'r')
  if j<2:ln(4,y+114,466,y+114)
  else:ln(X(0),y+101,X(.09),y+101,slate,.8)
 txt(235,437,'Difference in negative log-likelihood (nats)',11.5,True,ink,'c')
 done()

def p4():
 init(4,269)
 band(1,23);strip(61,30);strip(121,30)
 left(7,16,'Protein');left(119,16,'Outputs per protein');right(465,16,'Affected')
 ln(5,26,465,26)
 for i,(sid,num) in enumerate(zip(L['S4']['proteins'],L['S4']['counts'])):
  y=46+i*30
  if i==5:ln(5,y-15,465,y-15)
  txt(7,y+4,sid,11.5,False)
  for k in range(18):
   x=124+k*14.25+(k//6)*7
   if k<num:sym(x,y,1,4.1)
   else:
    path([(x+4.3*math.cos(a),y+4.3*math.sin(a)) for a in np.arange(0,6.25,.18)],cols[0],1,'#FFFFFF')
  txt(464,y+4,str(num)+' / 18',11.5,True,cols[int(num>0)],'r')
 ln(5,215,465,215)
 sym(13,233,1,4);txt(25,237,'Affected lookup',11,True,ink)
 x=174;y=233;path([(x+4.3*math.cos(a),y+4.3*math.sin(a)) for a in np.arange(0,6.25,.18)],cols[0],1,'#FFFFFF')
 txt(185,237,'Unaffected lookup',11,True,ink)
 txt(465,237,'90 of 864 affected',11.2,True,ink,'r')
 txt(5,260,'The final row shows the pattern shared by each of the other 43 proteins.',10.7,False,mut)
 done()
def p5():
 init(5,245)
 X=lambda t:89+t*7.37
 band(2,21);left(7,17,'Tolerance η');left(90,17,'Proteins with a match');right(464,17,'Out of 48')
 for yc in [63,101,139,177]:box(X(0),yc-7,X(48)-X(0),14,'#F0F4F9')
 for n in range(0,49,12):
  x=X(n);ln(x,43,x,201,line,.8)
  tick(x,217,n)
 for i,(lab,val) in enumerate(zip(L['S5']['eta'],L['S5']['counts'])):
  y=63+i*38
  txt(8,y+4,lab,11.7,True)
  box(X(0),y-7,X(val)-X(0),14,cols[0])
  box(X(val)+5,y-6,16,13,"#FFFFFF");txt(X(val)+7,y+4,str(val),11.6,True,ink)
 x=X(24);ln(x,40,x,201,cols[1],1.8,[5,3])
 txt(x,34,'Minimum 24',11.1,True,ink,'c')
 ln(X(0),201,X(48),201,slate,.8)
 txt(235,239,'Number of development proteins',11.3,True,ink,'c')
 done()
def p6():
 init(6,329)
 X=lambda t:76+330*t/1600
 band(1,21)
 for yy in [89,147,205,263]:strip(yy-14,28)
 left(7,16,'Protein');left(76,16,'Minimum common-support count');right(464,16,'sumQ')
 for n in range(0,1601,400):
  x=X(n);ln(x,44,x,281,line,.7)
  tick(x,297,format(n,','))
 for i,(sid,val) in enumerate(zip(L['S6']['proteins'],L['S6']['sumQ'])):
  y=60+i*29
  txt(7,y+4,sid,11.5,False)
  ln(X(0),y,X(val),y,cols[0],1.95);sym(X(val),y,0,4.5)
  txt(464,y+4,format(val,','),11.5,True,cols[0],'r')
 x=X(32);ln(x,39,x,281,cols[1],1.7,[4,2.5]);txt(x+3,34,'Threshold 32',10.7,True,ink)
 ln(X(0),281,X(1600),281,slate,.85)
 txt(235,322,'Minimum sumQ across outputs and repeats',11.5,True,ink,'c')
 done()
def p7():
 init(7,409)
 for j,m in enumerate(['A','B']):
  y=17+j*194;h=98
  hdr(m,y,['Method A  ·  Objective in Å²','Method B  ·  Dimensionless objective'][j])
  vals=[[float(r['abs_delta']) for r in Q if r['method']==m and ('1QGP' in r['sid'])==g] for g in [False,True]]
  assert list(map(len,vals))==[[1260,180],[504,72]][j]
  assert sum(t==0 for t in vals[0])==[151,0][j]
  for k,x in enumerate([26,244]):
   box(x,y+12,11,10,cols[k]);txt(x+16,y+21,('Other seven proteins' if k==0 else '1QGP')+'  (n = '+format(len(vals[k]),',')+')',10.6,True,cols[k])
  for yy in [y+16,y+20]:ln(245,yy,254,yy-2.3,'#FFFFFF',.8)
  lo,hi,step=[(-18.5,1.5,.5),(-12,0,.25)][j]
  edges=np.arange(lo,hi+step/2,step)
  hist=np.array([np.histogram(np.log10(np.maximum(group,1e-18)),bins=edges)[0] for group in vals])
  assert sum(hist.sum(axis=1))==sum(map(len,vals))
  top=math.ceil(hist.max()/([50,20][j]))*[50,20][j]
  X=lambda t:45+408*(t-lo)/(hi-lo);Y=lambda v:y+151-h*v/top
  left(5,y+38,'Components')
  box(X(lo),Y(top),X(hi)-X(lo),h,'#F6F9FC')
  for t in range(0,top+1,[50,20][j]):
   ln(X(lo),Y(t),X(hi),Y(t),line,.65);txt(37,Y(t)+3,str(t),10.5,False,mut,'r')
  for k in [0,1]:
   for left0,ct in zip(edges,hist[k]):
    if ct:
     x=X(left0);dx=X(left0+step)-x
     box(x+.3,Y(ct),dx-.6,Y(0)-Y(ct),cols[k])
     if k==1:
      for yy in np.arange(Y(ct)+4,Y(0)-2,4.5):ln(x+1.3,yy,x+dx-1.3,yy-2.2,'#FFFFFF',.8)
  ln(X(lo),Y(0),X(hi),Y(0),slate,.8)
  for t in ([-18,-15,-12,-9,-6,-3,0] if j==0 else [-12,-10,-8,-6,-4,-2,0]):
   tick(X(t),Y(0)+15,t)
  right(460,y+38,'151 zeros at the display floor' if j==0 else 'No zero differences')
  if j==0:ln(4,y+177,466,y+177)
 txt(235,400,'Absolute objective difference (log base 10)',11.5,True,ink,'c')
 done()
REF=rows('FigureS3_intervals.csv')
D=rows('FigureS2.csv')
S=rows('FigureS3_points.csv')
Q=rows('FigureS7.csv')
L={}
for ident,source,target in [('S4','protein affected','proteins counts'),('S5','eta matched','eta counts'),('S6','protein sumQ','proteins sumQ')]:
    data=rows('Figure'+ident+'.csv')
    L[ident]={dst:[r[src] if k==0 else int(r[src]) for r in data] for k,(src,dst) in enumerate(zip(source.split(),target.split()))}
if __name__=='__main__':
    for draw in [p1,p2,p3,p4,p5,p6,p7]:draw()
