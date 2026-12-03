from pathlib import Path
import numpy as np
p=Path('outputs/dml_time_series_replication/data/raw/coefficient_uniforms.csv')
n=51
count=sum(min(n,j+7)-max(0,j-6) for j in range(n))
a=np.random.default_rng(123).random(count)
b=np.random.default_rng(124).random(n+n*(n-1)//2)
with p.open('w') as f:
    f.write('stream,index,value\n')
    for name,x in [('phi',a),('P',b)]:
        for i,v in enumerate(x): f.write(f'{name},{i+1},{v:.17g}\n')
print('Coefficient fixture:',len(a),len(b))
