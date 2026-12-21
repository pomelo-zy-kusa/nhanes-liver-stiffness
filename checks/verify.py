"""Independent PSU-level check. Run after analysis in the same extracted archive."""
import numpy as np, pandas as pd
from pathlib import Path
import math,hashlib
base=Path(__file__).resolve().parent
old=base.parent/'analysis'
refs=[pd.read_csv(old/f).set_index(['cycle','cutoff','metric']) for f in ['effects.csv','estimates.csv']]
hashes={f.split('/')[-1]:h for h,f in [line.split() for line in (old/'hashes.txt').read_text().splitlines()]}
def quantile(df,alpha):
 # Integrate the Student t density using t = sqrt(df) tan(theta).
 nodes,weights=np.polynomial.legendre.leggauss(80)
 def area(b):return b*(weights@np.cos(.5*b*(nodes+1))**(df-1))
 lo=0;hi=np.pi/2;goal=area(hi)*(1-alpha)
 for _ in range(55):
  mid=(lo+hi)/2
  if area(mid)<goal:lo=mid
  else:hi=mid
 return np.sqrt(df)*np.tan(mid)
out=[]
for year,wt in [(2017,'WTMECPRP'),(2021,'WTMEC2YR')]:
 def get(key):
  path=base.parent/'data'/(('P_'+key if year==2017 else key+'_L')+'.xpt')
  assert hashlib.sha256(path.read_bytes()).hexdigest()==hashes[path.name]
  t=pd.read_sas(path,encoding='ascii').set_index('SEQN',verify_integrity=True)
  return t
 demo=get('DEMO');d=demo.loc[demo.RIDSTATR==2].join(get('LUX')).join(get('BMX')[['BMXBMI']])
 assert d[wt].gt(1).all()
 ids=d.groupby(['SDMVSTRA','SDMVPSU']).ngroup().to_numpy()
 strata=d.groupby(['SDMVSTRA','SDMVPSU']).size().index.get_level_values(0).to_numpy()
 N=len(strata);df=N-len(set(strata));assert df==(25 if year==2017 else 15)
 m=(strata[:,None]==strata[None,:]);count=m.sum(1);assert min(count)>1
 # Rows are full sample, complex-step perturbations, then delete-one replicates.
 rep=np.ones((N,N))+m/(count[:,None]-1)-np.diag(count/(count-1))
 R=np.vstack([np.ones(N),np.ones((N,N))+1j*1e-20*np.eye(N),rep])
 e=(d.RIDAGEYR>=18)&d.LUXSMED.notna()&d.LUAXSTAT.isin([1,2]);c=e&d.LUAXSTAT.eq(1)
 a=e&~c;f=a&d.LUARXNC.eq(1);tech=a&~f
 assert (tech==(a&d.LUARXNC.isin([2,3]))).all()
 k=e&d.BMXBMI.notna();xl=d.LUAPNME.eq('XL');assert d.LUAPNME[k].isin(['M','XL']).all()
 for cut in [8,12]:
  y=d.LUXSMED.ge(cut)
  def total(sel):
   return R@np.bincount(ids,weights=(d[wt]*sel).to_numpy(),minlength=N)
  def prop(sel):
   den=total(sel);assert (den.real>0).all()
   return 100*total(y&sel)/den
  p=prop(c)
  def contrib(g):return (prop(g)-p)*total(g)/total(e)
  values={'technical_minus_fast':contrib(tech)-contrib(f)}
  for key,cond in [('high_minus_few',d.LUARXNC.eq(3)),('count_first_difference',d.LUANMVGP.ge(10)),('variability_first_difference',d.LUXSIQRM.ge(30))]:
   values[key]=contrib(tech&cond)-contrib(tech&~cond)
  def bmi(mask):
   hh=k&mask&d.BMXBMI.ge(30);ll=k&mask&d.BMXBMI.lt(30)
   return (prop(hh)-prop(ll))-(prop(c&hh)-prop(c&ll))
  w=total(k&xl)/total(k)
  std=(1-w)*bmi(~xl)+w*bmi(xl)
  values['BMI_contrast_common_mix']=std
  values['crude_minus_common_mix']=bmi(k)-std
  for key,v in values.items():
   point=v[0].real;grad=v[1:N+1].imag/1e-20;loo=v[N+1:].real
   assert abs(grad.sum())<1e-9
   se=np.sqrt(np.sum((grad-(m@grad)/count)**2*count/(count-1)))
   jk=np.sqrt(np.sum((loo-point)**2*(count-1)/count))
   if key=='technical_minus_fast':
    rr=refs[0].loc[(year,cut),:]
    t,b,u=[rr.loc[j] for j in ('technical_component','short_fast_component','all_change')]
    rp=t.estimate-b.estimate;rs=np.sqrt(2*(t.se**2+b.se**2)-u.se**2)
   else:
    row=refs[int('mix' in key)].loc[year,cut,key];rp=row.estimate;rs=row.se
   assert abs(point-rp)<1e-6 and abs(se-rs)<1e-6
   q=quantile(df,.0125 if key=='technical_minus_fast' else .05)
   out.append([year,cut,key,df,N,point,se,jk,jk/se,point-q*se,point+q*se,point-q*jk,point+q*jk,loo.min(),loo.max(),int((loo*point<0).sum()),abs(point-rp),abs(se-rs)])
res=pd.DataFrame(out,columns='year kPa contrast df PSUs point Taylor_SE JKn_SE ratio Taylor_low Taylor_high JKn_low JKn_high loo_min loo_max sign_flips point_error SE_error'.split())
res['interval_status_changed']=((res.Taylor_low*res.Taylor_high<=0)!=(res.JKn_low*res.JKn_high<=0))
res.to_csv(base/'verification.csv',float_format='%.10f',index=False)
print(res[['point_error','SE_error','ratio','sign_flips']].agg(['min','max']))
print(res.loc[res.interval_status_changed].to_string(index=False))
print(res.loc[res.contrast.eq('BMI_contrast_common_mix'),['year','kPa','point','Taylor_high','JKn_high','loo_min','loo_max','sign_flips']])
