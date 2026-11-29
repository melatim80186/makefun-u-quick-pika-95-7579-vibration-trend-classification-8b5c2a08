import json,os,math
from statistics import median as M
X='insufficient_data';Y='no_change'
def C(t,v):
 q=M(v);A=[i for i in range(len(v)) if v[i]>.3*q]
 if len(A)<15:return X,None
 T=[t[i] for i in A]
 if T[-1]-T[0]<14:return X,None
 y=[math.log(v[i]) for i in A];m=len(y)
 S=[M(y[max(0,i-3):i+4]) for i in range(m)]
 b=M(y[:20]);e=max(S)-b
 if e<.15:return Y,None
 g=M([abs(z-b) for z in y[:20]])
 h=b+min(max(.05,2.96*g),.5*e)
 o=next((j for j in range(6,m-1) if S[j]>h and S[j+1]>h and M(S[j:j+8])>h),None)
 if o is None:return Y,None
 on=T[o]
 if T[-1]-on<14:return Y,None
 p=y[o:];k=len(p)//3 or 1
 la=M(p[-k:]);pk=max(p)
 if pk-la>.5:return 'spike_recovery',on
 return 'sustained_rise' if la-M(p[:k])>.7 else 'step_stable',on
I=os.getenv('MAKEFUN_INPUT_DIR','/input');O=os.getenv('MAKEFUN_OUTPUT_DIR','/output')
os.makedirs(O,exist_ok=1)
for f in os.listdir(I):
 if f[-3:]=='.in':
  d=json.load(open(I+'/'+f));l,o=C(d['timestamps'],d['values'])
  json.dump({'label':l,'onset_time':o},open(O+'/'+f[:-3]+'.out','w'))
