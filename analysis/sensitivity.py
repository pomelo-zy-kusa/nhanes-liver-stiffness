from pathlib import Path
import pandas as pd, numpy as np
import hashlib
root=Path(__file__).resolve().parent
data=root.parent/'data'
checks=[];base=[]; flow=[]; out=[]
ref=pd.read_csv(root/'control.csv')
for year,wt,df,t in [(2017,'WTMECPRP',25,2.059538552753294),(2021,'WTMEC2YR',15,2.131449545559323)]:
 def read(name):
    path=data/(('P_'+name if year==2017 else name+'_L')+'.xpt')
    assert hashlib.sha256(path.read_bytes()).hexdigest() in (root/'hashes.txt').read_text()
    return pd.read_sas(path,format='xport',encoding='ascii')
 d=read('DEMO').merge(read('LUX'),how='left',validate='1:1',on='SEQN').merge(read('BMX')[['SEQN','BMXBMI']],how='left',on='SEQN',validate='1:1')
 # Some pandas XPORT readers return a positive subnormal-scale artifact for SAS zero.
 assert ((d[wt].abs()<1e-60)==d.RIDSTATR.eq(1)).all()
 d.loc[d[wt].abs()<1e-60,wt]=0
 d=d.loc[d[wt]>0].copy()
 w=d[wt]; adult=d.RIDAGEYR.ge(18); status=d.LUAXSTAT; reason=d.LUARXNC; valid=d.LUXSMED.notna()
 c=adult&status.eq(1)&valid; a=adult&status.eq(2)&valid; e=c|a
 f=a&reason.eq(1); l=a&reason.eq(2); h=a&reason.eq(3)
 assert (a==(f|l|h)).all()
 print(year,adult.sum(),c.sum(),e.sum(),d.BMXBMI[e].isna().sum(),status[adult].value_counts(dropna=False))
 assert (adult.sum(),c.sum(),e.sum(),d.BMXBMI[e].isna().sum())==((8965,7768,8318,81) if year==2017 else (6337,5526,5874,40))
 groups={'Complete':c,'Short fast':f,'Few valid':l,'High variability':h,'Partial without median':adult&status.eq(2)&~valid,'Status 3':adult&status.eq(3),'Status 4':adult&status.eq(4),'No status':adult&status.isna()}
 assert (sum(groups.values(),0)==adult.astype(int)).all()
 for name,m in groups.items():
    flow.append([year,name,m.sum(),(m&d.RIDAGEYR.ge(20)).sum()])
 for name,m in [('Complete',c),('Short fast',f),('Technical',l|h),('Excluded',adult&~e)]:
    def stats(x):
        k=m&x.notna(); mu=np.average(x[k],weights=w[k])
        return mu,np.sqrt(np.average((x[k]-mu)**2,weights=w[k]))
    bmi=d.BMXBMI; k=m&bmi.notna()
    base.append([year,name,m.sum(),*stats(d.RIDAGEYR),100*w[m&d.RIAGENDR.eq(2)].sum()/w[m].sum(),*stats(bmi),100*w[k&bmi.ge(30)].sum()/w[k].sum(),(m&~k).sum()])
 def psu(u):
    return u.groupby([d.SDMVSTRA,d.SDMVPSU]).sum()
 assert len(psu(w))-d.SDMVSTRA.nunique()==df
 tech=l|h
 few=d.LUANMVGP.lt(10)
 high=d.LUXSIQRM.ge(30)
 assert d.LUANMVGP[tech].notna().all() and (few|high)[tech].all()
 for age in [18,20]:
    m=tech&d.RIDAGEYR.ge(age)
    checks.append([year,age,m.sum(),(m&l).sum(),(m&h).sum(),(m&few&high).sum(),(m&l&~few).sum(),(m&h&few).sum(),(m&d.LUXSIQRM.isna()).sum(),(m&d.LUXSIQRM.eq(30)).sum()])
 for cut in [8,12]:
    y=d.LUXSMED.ge(cut).astype(float)
    def report(name,p,u):
        assert abs(u.sum())<1e-10
        z=psu(u); strata=z.groupby(level=0); n=strata.transform('size')
        assert n.min()>1
        se=np.sqrt(((z-strata.transform('mean'))**2*n/(n-1)).sum())
        out.append([year,cut,name,100*p,100*se,100*(p-t*se),100*(p+t*se),df])
    def ratio(m):
        v=w*m/w[m].sum(); p=(v*y).sum()
        return p,v*(y-p)
    pc,uc=ratio(c); pe,ue=ratio(e)
    report('all_complete',pc,uc);report('all_expanded',pe,ue);report('all_change',pe-pc,ue-uc)
    parts={}
    for name,g in [('short_fast',f),('technical',l|h),('few_valid',l),('high_variability',h)]:
        v=w*g/w[e].sum(); p=(v*(y-pc)).sum()
        u=v*(y-pc)-p*w*e/w[e].sum()-v.sum()*uc
        report(name+'_component',p,u);parts[name]=(p,u)
    report("high_minus_few",*(x-y0 for x,y0 in zip(parts["high_variability"],parts["few_valid"])))
    for rule,mask in [('count_first',tech&few),('variability_first',tech&~high)]:
        components=[]
        for label,g in [('count',mask),('variability',tech&~mask)]:
            v=w*g/w[e].sum(); p=(v*(y-pc)).sum()
            u=v*(y-pc)-p*w*e/w[e].sum()-v.sum()*uc
            report(rule+'_'+label,p,u)
            components.append((p,u))
        report(rule+'_difference',*(b-a for a,b in zip(*components)))
        for j in [0,1]:
            assert np.allclose(components[0][j]+components[1][j],parts['technical'][j],rtol=0,atol=1e-12)
    for j in (0,1):
        assert np.allclose(parts['few_valid'][j]+parts['high_variability'][j],parts['technical'][j],atol=1e-12,rtol=0)
        assert np.allclose(parts['technical'][j]+parts['short_fast'][j],(pe-pc,ue-uc)[j],atol=1e-12,rtol=0)
res=pd.DataFrame(out,columns=ref.columns)
check=ref.merge(res,on=['cycle','cutoff','metric'],validate='1:1')
assert len(check)==20
for col in ['estimate','se','low95','high95','df']:
 err=(check[col+'_x']-check[col+'_y']).abs().max(); print(col,err);assert err<2e-6
res.to_csv(root/'effects.csv',index=False,float_format='%.8f')
pd.DataFrame(base,columns='year group n age age_SD female_pct BMI BMI_SD BMI30_pct BMI_missing'.split()).to_csv(root/'baseline.csv',index=False,float_format='%.3f')
pd.DataFrame(flow,columns='year group n18 n20'.split()).to_csv(root/'flow.csv',index=False)
print(pd.__version__,np.__version__)

pd.DataFrame(checks,columns='year age_min technical code2 code3 overlap code2_count_ge10 code3_count_lt10 ratio_missing ratio_eq30'.split()).to_csv(root/'overlap.csv',index=False)
