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
 g=M([abs(z-b)for z in y[:20]])
 h=b+min(max(.05,2.96*g),.5*e)
 o=next((j for j in range(6,m-1)if S[j]>h<S[j+1]and M(S[j:j+8])>h),0)
 if not o:return'no_change',None
 n=T[o]
 if T[-1]-n<14:return'no_change',None
 p=y[o:];k=len(p)//3 or 1;l=M(p[-k:])
 r='step_stable'
 if l-M(p[:k])>.7:r='sustained_rise'
 if max(p)-l>.5:r='spike_recovery'
 return r,n
E=os.getenv;I=E('MAKEFUN_INPUT_DIR')or'/input';O=E('MAKEFUN_OUTPUT_DIR')or'/output'
os.makedirs(O,511,1)
for f in os.listdir(I):
 if'.in'in f:
  d=json.load(open(I+'/'+f));l,n=c(*d.values());json.dump({'label':l,'onset_time':n},open(O+'/'+f[:-2]+'out','w'))
