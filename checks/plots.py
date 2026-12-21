import os
from pathlib import Path
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.units import mm
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
from PIL import Image
import pypdfium2 as pdf
import re
def plot(k,rows):
 paths=[os.getenv('NHANES_FONT',''),'/System/Library/Fonts/Supplemental/Arial.ttf','C:/Windows/Fonts/arial.ttf','/usr/share/fonts/truetype/liberation2/LiberationSans-Regular.ttf','/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf']
 font=next((x for x in paths if Path(x).is_file()),None)
 if not font: raise FileNotFoundError('Set NHANES_FONT to a TrueType font with the ≥ symbol')
 pdfmetrics.registerFont(TTFont('Arial',font))
 path='Fig%d'%k
 W=174*mm;H=164
 c=Canvas(path+'.pdf',pagesize=(W,H));c.setTitle('NHANES | Figure '+str(k));c.setAuthor('Research draft')
 c.setFont('Arial',9)
 def x(v):return 210+v*101
 for j in [-1,0,1,2]:
  c.setLineWidth(.65);c.setStrokeColor(HexColor('#617180' if j==0 else '#C6D2D9'));c.line(x(j),22,x(j),160)
  c.drawCentredString(x(j),7,str(j))
 c.drawString(2,7,'Percentage points')
 for j,r in enumerate(rows[1:]):
  y=143-j*34;c.setFillColor(HexColor('#142F40'));c.drawString(2,y-3,r[0]+' kPa')
  for u,t in enumerate([r[-1]] if k==1 else r[1:3]):
   a,b,e=map(float,re.findall(r'-?\d+\.\d+',t));assert b<a<e and x(b)>85 and x(e)<W
   yy=y+(1-2*u)*5*(k-1)
   col=HexColor(['#006A72','#973D13'][u]);c.setLineWidth(1.35);c.setStrokeColor(col);c.setFillColor(col)
   c.line(x(b),yy,x(e),yy)
   for val in [b,e]:c.line(x(val),yy-2.6,x(val),yy+2.6)
   if u:c.rect(x(a)-3,yy-3,6,6,fill=1,stroke=0)
   else:c.circle(x(a),yy,3.2,fill=1,stroke=0)
 c.showPage();c.save()
 assert b'/FontFile2' in open(path+'.pdf','rb').read()
 doc=pdf.PdfDocument(path+'.pdf');img=doc[0].render(scale=1200/72).to_pil().convert('RGB')
 img.save(path+'.tif',compression='tiff_lzw',dpi=(1200,1200))
 img.thumbnail((2600,1000));img.save(path+'.png')
