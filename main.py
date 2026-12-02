import json,os
from math import*
from statistics import median as M
from itertools import accumulate as A
ID="insufficient_data";SR="spike_recovery";SU="sustained_rise";L=len;R=range
def S(a):
 m=M(a);return 1.4826*M([abs(x-m)for x in a])
def C(t,v):
 lv=sorted(log(x)for x in v);n=L(lv);h=0;c=[0,*A(lv)];T=c[n]
 bi=max(R(3,n-3),key=lambda i:i*(n-i)*((T-c[i])/(n-i)-c[i]/i)**2,default=-1)
 if bi>0:
  lo=lv[:bi];sep=M(lv[bi:])-M(lo);sl=S(lo);hh=exp(.5*(lv[bi-1]+lv[bi]))
  if sl<.2 and(sep>2.2 or sep>.9 and .12<=bi/n<=.62 and any(y<=hh for x,y in zip(t,v)if x>t[0]+.66*(t[-1]-t[0]))):h=hh
 at,av=zip(*[(x,y)for x,y in zip(t,v)if y>h])
 if L(av)<15 or at[-1]-at[0]<14:return ID,None
 dt=at;dl=[log(x)for x in av]
 m=L(dl);e=dl[:max(6,min(m//3,40))];B=M(e);s0=max(S(e),.04)
 Lv=B+max(.35,3*s0);i=0
 while i<m:
  if dl[i]>Lv:
   j=i
   while j<m and dl[j]>Lv:j+=1
   if j-i>=3 and dt[j-1]-dt[i]>=1:
    pk=M(dl[i:j])
    if m-j>=3 and M(dl[j:])-B<.5*(pk-B) and i>=6 and dt[i-1]-dt[0]>=10 and m-i>=7 and dt[-1]-dt[i]>=14:return SR,dt[i]
   i=j
  else:i+=1
 c=[0,*A(dl)];T=c[m]
 bk=max((k for k in R(6,m-6,m//2000 or 1)if dt[k-1]-dt[0]>=10 and dt[-1]-dt[k]>=14),key=lambda k:((T-c[k])/(m-k)-c[k]/k)*sqrt(min(k,m-k)),default=-1)
 if bk>=0:
  pm=M(dl[:bk]);qm=M(dl[bk:]);g=max(S(dl[:bk]),.04)
  if qm-pm>max(.12,3*g):
   Lv=B+max(.06*(qm-B),1.2*s0);i=bk
   while i>0 and M(dl[max(0,i-2):i+1])>Lv:i-=1
   on=dt[i];po=dl[bk:];p=L(po)
   a=M(po[:p//3]);b=M(po[p//3:2*p//3]);cc=M(po[2*p//3:])
   pk=max(a,b,cc);ex=pk-pm
   if ex>0 and pk-cc>.5*ex and cc-pm<.6*ex:return SR,on
   if cc-b>max(.12,2*g) and cc-a>max(.18,2.5*g):return SU,on
   pt=dt[bk:];idx=[round(i*(p-1)/min(p-1,39))for i in R(min(p,40))]
   sl=[(po[j]-po[i])/(pt[j]-pt[i])for i in idx for j in idx if j>i]
   if sl and M(sl)*(pt[-1]-pt[0])>max(.35,3*g) and cc>a:return SU,on
   return "step_stable",on
 tl=0
 while tl<m and dl[m-1-tl]>Lv:tl+=1
 if 2<=tl<=5 and at[-1]-.5*(dt[m-tl-1]+dt[m-tl])<7:
  if not(tl>=3 and dl[-1]<dl[m-tl]-max(.3,2*s0)):return ID,None
 return "no_change",None
I=os.getenv("MAKEFUN_INPUT_DIR","/input");O=os.getenv("MAKEFUN_OUTPUT_DIR","/output");os.makedirs(O,exist_ok=True)
for n in os.listdir(I):
 if n[-3:]==".in":
  d=json.load(open(I+"/"+n));lb,on=C(d["timestamps"],d["values"])
  if lb[0]in"ni":on=None
  open(O+"/"+n[:-3]+".out","w").write(json.dumps({"label":lb,"onset_time":on})+"\n")
