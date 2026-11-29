import os,json
from math import*
from statistics import*
I=os.getenv("MAKEFUN_INPUT_DIR","/input")
O=os.getenv("MAKEFUN_OUTPUT_DIR","/output")
U="insufficient_data"
for n in os.listdir(I)if __name__=="__main__"else[]:
 d=json.load(open(f"{I}/{n}"))
 t,v=d.values()
 m=median(v)
 L=[log(x)for x in v if x>.3*m]
 t=[x for x,y in zip(t,v)if y>.3*m]
 b=median(L[:20]);W=max(L[20:]or L);E=W-b
 h=b+max(.1,min(.25,E/2))
 if len(L)<15 or t[-1]-t[0]<14:
  l=U;o=None
 else:
  o=next((i for i in range(10,len(L)-1)if L[i]>h and median(L[i+1:i+9])>h),None)
  if o is None:l="no_change"
  elif t[-1]-t[o]<7:l=U;o=None
  else:
   c=(o+len(L))//2
   l="spike_recovery"if W-L[-1]>.65*E else"sustained_rise"if L[-1]-median(L[c-2:c+3])>.1 else"step_stable"
   o=(t[o-1]+t[o])/2
 json.dump({"label":l,"onset_time":o},open(f"{O}/{n[:-3]}.out","w"))
