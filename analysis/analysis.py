import struct,math,sys,collections,pathlib
def xpt(fn):
 b=pathlib.Path(fn).read_bytes()
 i=b.index(b'HEADER RECORD*******NAMESTR')
 n=int(b[i+54:i+58]); i+=80
 fields=[]
 for k in range(n):
  h=b[i+k*140:i+k*140+140]
  fields.append((h[8:16].decode().strip(),int.from_bytes(h[84:88],'big'),int.from_bytes(h[4:6],'big')))
 width=sum(z for _,_,z in fields)
 i=b.index(b'HEADER RECORD*******OBS ')+80
 def decode(x):
  if x[0] in (46,95) and not any(x[1:]):return None
  return (-1 if x[0]&128 else 1)*int.from_bytes(x[1:],'big')*16.**((x[0]&127)-64-2*(len(x)-1))
 out={}
 for j in range(i,len(b)-width+1,width):
  if not b[j:j+width].strip():break
  r={name:b[j+l:j+l+z].decode().strip() if name=="LUAPNME" else decode(b[j+l:j+l+z]) for name,l,z in fields if name in 'SEQN RIDAGEYR WTMEC2YR WTMECPRP SDMVSTRA SDMVPSU LUAXSTAT LUARXNC LUXSMED BMXBMI LUAPNME LUANMVGP LUXSIQRM'.split()}
  assert r['SEQN'] not in out
  out[r['SEQN']]=r
 return out

# First-order linearization. Each variable carries one derivative per masked PSU
# for perturbations multiplying every examination weight within that PSU.
import csv
class Stat:
 def __init__(self,x,u): self.x,self.u=x,u
 def __add__(self,b):
  if not isinstance(b,Stat):return Stat(self.x+b,self.u)
  return Stat(self.x+b.x,[a+c for a,c in zip(self.u,b.u)])
 def __mul__(self,b):
  if not isinstance(b,Stat):return Stat(self.x*b,[v*b for v in self.u])
  return Stat(self.x*b.x,[a*b.x+c*self.x for a,c in zip(self.u,b.u)])
 def __sub__(self,b):return self+(b*(-1))
 def __truediv__(self,b):
  x=self.x/b.x
  return Stat(x,[(a-x*c)/b.x for a,c in zip(self.u,b.u)])
def run(pre,folder,result,counts):
 D,L,B=[xpt(folder/(('P_'+k if pre else k+'_L')+'.xpt')) for k in ['DEMO','LUX','BMX']]
 assert (len(D),len(L))==((15560,10409) if pre else (11933,7199))
 assert L.keys()<=D.keys() and B.keys()<=D.keys()
 year=2017 if pre else 2021
 psus={};by=collections.defaultdict(list);A=[];n=0
 for k,r in D.items():
  w=r['WTMECPRP' if pre else 'WTMEC2YR']
  if not w or w<=0:continue
  j=(r['SDMVSTRA'],r['SDMVPSU'])
  if j not in psus:by[j[0]].append(len(psus));psus[j]=len(psus)
  if r['RIDAGEYR']<18:continue
  n+=1;l=L[k];s=l['LUAXSTAT'];x=l['LUXSMED']
  if x is None:continue
  c=0 if s==1 else l['LUARXNC'];b=B.get(k,{}).get('BMXBMI');p=l['LUAPNME']
  assert s in [1,2] and c in (0,1,2,3) and p in ('M','XL')
  A.append((psus[j],w,x,c,None if b is None else int(b>=30),p))
 df=len(psus)-len(by)
 assert (n,len(A),df)==((8965,8318,25) if pre else (6337,5874,15))
 q={25:2.059538553,15:2.131449546}[df]
 def total(rows,fn=lambda r:True):
  a=[0.]*len(psus)
  for r in rows:
   if fn(r):a[r[0]]+=r[1]
  return Stat(sum(a),a)
 def save(label,t):
  assert abs(sum(t.u))<1e-8
  var=0
  for ids in by.values():
   m=len(ids);mean=sum(t.u[i] for i in ids)/m
   var+=m/(m-1)*sum((t.u[i]-mean)**2 for i in ids)
  x=t.x*100;se=math.sqrt(var)*100
  result.writerow([year,cut,label,*[round(v,6) for v in (x,se,x-q*se,x+q*se)],df])
 for cut in (8,12):
  def analysis(rows,key):
   base=[r for r in rows if r[3]==0];W=total(rows);event=lambda r:r[2]>=cut
   p=total(base,event)/total(base);z=total(rows,event)/W
   counts.writerow([year,cut,key,len(base),sum(map(event,base)),len(rows),sum(map(event,rows))])
   for suffix,t in [('complete',p),('expanded',z),('change',z-p)]:save(key+'_'+suffix,t)
   return z-p,p
  delta,p=analysis(A,'all')
  parts=[]
  for label,codes in [('short_fast',(1,)),('technical',(2,3))]:
   R=[r for r in A if r[3] in codes];T=(total(R,lambda r:r[2]>=cut)-total(R)*p)/total(A)
   save(label+'_component',T);parts.append(T)
  assert abs(parts[0].x+parts[1].x-delta.x)<1e-10
  assert max(map(abs,(parts[0]+parts[1]-delta).u))<1e-10
  K=[r for r in A if r[4]!=None]
  mix=total(K,lambda r:r[5]=='XL')/total(K)
  save('pooled_XL_share',mix)
  bmi={}
  for probe in ['either','M','XL']:
   if probe!='either':analysis([r for r in A if r[5]==probe],probe)
   a,b=[analysis([r for r in K if r[4]==g and (probe=='either' or r[5]==probe)],probe+('_high' if g else '_low'))[0] for g in [1,0]]
   bmi[probe]=a-b;save('BMI_contrast_'+probe,a-b)
  std=bmi['M']+mix*(bmi['XL']-bmi['M'])
  for b in [0,1]:
   R=[r for r in K if r[4]==b]
   save('XL_share_group_'+str(b),total(R,lambda r:r[5]=='XL')/total(R))
  save('BMI_contrast_fixed25',bmi['M']*.75+bmi['XL']*.25)
  save('BMI_contrast_common_mix',std)
  save('crude_minus_common_mix',bmi['either']-std)
  for g in [0,1]:
   high,low=[analysis([r for r in A if (r[4] if r[4]!=None else g)==b],'assign_missing_'+str(g)+'_group_'+str(b))[0] for b in [1,0]]
   save('BMI_contrast_missing_to_'+str(g),high-low)
if __name__=='__main__':
 folder=pathlib.Path(sys.argv[1] if len(sys.argv)>1 else '../data')
 with open('estimates.csv','w',newline='') as f,open('counts.csv','w',newline='') as g:
  w=csv.writer(f);v=csv.writer(g)
  w.writerow('cycle cutoff metric estimate se low95 high95 df'.split())
  v.writerow('cycle cutoff domain complete_n complete_events expanded_n expanded_events'.split())
  for pre in [True,False]:run(pre,folder,w,v)
