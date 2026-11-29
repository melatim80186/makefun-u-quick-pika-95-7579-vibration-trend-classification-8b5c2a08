import os,json
from math import*
from statistics import*
def f(d):
 t,v=d.values()
 m=median(v)
 t,L=zip(*[(x,log(y))for x,y in zip(t,v)if y>.3*m])
 if len(L)<15 or t[-1]-t[0]<14:return{"label":"insufficient_data","onset_time":None}
 h=median(L[:20])+max(.1,min(.25,(max(L[20:]or L)-median(L[:20]))/2))
 o=next((i for i in range(10,len(L)-1)if min(L[i],median(L[i+1:i+9]))>h),None)
 if not o:return{"label":"no_change","onset_time":None}
 if t[-1]-t[o]<7:return{"label":"insufficient_data","onset_time":None}
 l="spike_recovery"if max(L[20:]or L)-L[-1]>.65*(max(L[20:]or L)-median(L[:20]))else["step_stable","sustained_rise"][L[-1]-median(L[(o+len(L))//2-2:(o+len(L))//2+3])>.1]
 return{"label":l,"onset_time":(t[o-1]+t[o])/2}
for n in os.listdir(os.getenv("MAKEFUN_INPUT_DIR","/input"))if __name__=="__main__"else[]:
 json.dump(f(json.load(open(os.getenv("MAKEFUN_INPUT_DIR","/input")+"/"+n))),open(os.getenv("MAKEFUN_OUTPUT_DIR","/output")+"/"+n[:-2]+"out","w"))