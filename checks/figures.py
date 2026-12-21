"""Regenerate paired contrasts using the earlier three-decimal plotting precision."""
from plots import plot
import pandas as pd
data=pd.read_csv('verification.csv').set_index(['year','kPa','contrast'])
def interval(y,k,m):
    a=data.loc[y,k,m]
    return f'{a.point:.3f} ({a.Taylor_low:.3f}, {a.Taylor_high:.3f})'
for n,keys in [(1,['technical_minus_fast']),(2,['BMI_contrast_common_mix','crude_minus_common_mix'])]:
    rows=[['Period']]
    for y,label in [(2017,'Earlier'),(2021,'Later')]:
        for k in [8,12]:
            values=[interval(y,k,name) for name in keys]
            if n==2:
                raw=pd.read_csv('../analysis/estimates.csv').set_index(['cycle','cutoff','metric']).loc[y,k,'BMI_contrast_either']
                values=[f'{raw.estimate:.3f} ({raw.low95:.3f}, {raw.high95:.3f})',values[0]]
            rows.append([f'{label} ≥{k}',*values])
    plot(n,rows)
