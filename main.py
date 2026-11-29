from math import*
from statistics import*
import os,json
I=os.getenv("MAKEFUN_INPUT_DIR","/input")
O=os.getenv("MAKEFUN_OUTPUT_DIR","/output")
for n in os.listdir(I)if __name__=="__main__"else[]:
 t,v=json.load(open(I+"/"+n)).values()
 t,L=zip(*[(x,log(y))for x,y in zip(t,v)if y>.3*median(v)])
 h=median(L[:20])+max(.1,min(.25,(max(L[20:]or L)-median(L[:20]))/2))
 if len(L)<15 or t[-1]-t[0]<14:u="insufficient_data";o=None
 else:
  o=next((i for i in range(10,len(L)-1)if min(L[i],median(L[i+1:i+9]))>h),None)
  if not o:u="no_change"
  elif t[-1]-t[o]<7:u="insufficient_data";o=None
  elif max(L[20:]or L)-L[-1]>.65*(max(L[20:]or L)-median(L[:20])):u="spike_recovery"
  else:u=["step_stable","sustained_rise"][L[-1]-median(L[(o+len(L))//2-2:(o+len(L))//2+3])>.1]
 json.dump({"label":u,"onset_time":o and(t[o-1]+t[o])/2},open(O+"/"+n[:-2]+"out","w"))
