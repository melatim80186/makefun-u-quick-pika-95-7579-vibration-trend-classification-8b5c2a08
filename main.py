from statistics import median as M
import json,math,os
def c(t,v):
 a=[i for i,x in enumerate(v)if x>.3*M(v)]
 if len(a)<15:return'insufficient_data',None
 T=[t[i]for i in a]
 if T[-1]-T[0]<14:return'insufficient_data',None
 y=[math.log(v[i])for i in a];m=len(y)
 S=[M(y[max(0,i-3):i+4])for i in range(m)]
 b=M(y[:20]);e=max(S)-b
 if e<.15:return'no_change',None
 g=M([abs(z-b)for z in y[:20]]);h=b+min(max(.05,2.96*g),.5*e)
 o=next((j for j in range(6,m-1)if S[j]>h<S[j+1]and M(S[j:j+8])>h),None)
 if o is None:return'no_change',None
 n=T[o]
 if T[-1]-n<14:return'no_change',None
 p=y[o:];k=len(p)//3 or 1;l=M(p[-k:])
 return('spike_recovery',n)if max(p)-l>.5 else(('sustained_rise',n)if l-M(p[:k])>.7 else('step_stable',n))
I=os.getenv('MAKEFUN_INPUT_DIR','/input');O=os.getenv('MAKEFUN_OUTPUT_DIR','/output');os.makedirs(O,exist_ok=True)
for f in os.listdir(I):
 if f.endswith('.in'):
  d=json.load(open(I+'/'+f));l,o=c(d['timestamps'],d['values']);json.dump({'label':l,'onset_time':o},open(O+'/'+f[:-3]+'.out','w'))
