import time,sys; sys.argv=['x','1','/dev/null']; 
from compare import *
t=time.process_time(); w0=time.time(); M=Model(); S=Rows(M); print('load cpu %.2f wall %.2f'%(time.process_time()-t,time.time()-w0))
def tick(s):
    global t,w0; print(s,'cpu %.2f wall %.2f'%(time.process_time()-t,time.time()-w0)); t=time.process_time(); w0=time.time()
tick('-'); c=config(1); tick('config'); x=M.x(c); tick('x'); W=direct(c); tick('direct')
for k,l,R in S.R:
    for r in R: M.scale(r,x)
tick('scale')
for k,l,R in S.R:
    for r in R: M.value(r,x)
tick('value')
