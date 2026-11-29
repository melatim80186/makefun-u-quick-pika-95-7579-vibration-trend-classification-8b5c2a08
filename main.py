import json,os,math
from statistics import median as m
U="insufficient_data";N="no_change"
def solve(d):
 T=d["timestamps"];V=d["values"];M=m(V);A=[i for i,v in enumerate(V)if v>.3*M];L=[math.log(V[i]) for i in A]
 if len(A)<15 or T[A[-1]]-T[A[0]]<14:return U,None
 b=m(L[:20]);W=max(L[20:]or L);e=W-b
 h=b+max(.1,min(.25,e/2))
 for i in range(10,len(L)-1):
  if L[i]>h and L[i+1]>h and m(L[i:i+8])>h:break
 else:return N,None
 if T[A[-1]]-T[A[i]]<7:return U,None
 t=(T[A[i-1]]+T[A[i]])/2;D=W-L[-1];c=(i+len(L))//2
 if D>.15 and D>.65*e:return"spike_recovery",t
 if m(L[-5:])-m(L[c-2:c+3])>.1:return"sustained_rise",t
 return"step_stable",t
if __name__=="__main__":
 I=os.getenv("MAKEFUN_INPUT_DIR");O=os.getenv("MAKEFUN_OUTPUT_DIR")
 for f in os.listdir(I):
  l,t=solve(json.load(open(I+"/"+f)));open(O+"/"+f[:-3]+".out","w").write(json.dumps({"label":l,"onset_time":t}))
