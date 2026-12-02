import json,os;from math import*;from statistics import median as M;from itertools import accumulate as A
ID="insufficient_data";SR="spike_recovery";SU="sustained_rise";L=len;R=range
def S(a):
 m=M(a);return max(1.4826*M([abs(x-m)for x in a]),.04)
def C(t,v):
 lv=sorted(map(log,v));n=L(lv);h=0;c=[0,*A(lv)];T=c[-1]
 bi=max(R(3,n-3),key=lambda i:i*(n-i)*((T-c[i])/(n-i)-c[i]/i)**2,default=-1)
 if bi>0:
  lo=lv[:bi];sep=M(lv[bi:])-M(lo);sl=S(lo);hh=exp(.5*(lv[bi-1]+lv[bi]))
  if sl<.2 and(sep>2.2 or sep>.9 and .12<=bi/n<=.62 and any(y<=hh for x,y in zip(t,v)if x>t[0]+.66*(t[-1]-t[0]))):h=hh
 at,av=zip(*[p for p in zip(t,v)if p[1]>h])
 if L(av)<15 or at[-1]-at[0]<14:return ID,None
 dl=[*map(log,av)]
 m=L(dl);e=dl[:min(m//3,40)];B=M(e);s0=S(e)
 Lv=B+max(.35,3*s0);i=0
 while i<m:
  if dl[i]>Lv:
   j=i
   while j<m and dl[j]>Lv:j+=1
   if j-i>=3 and at[j-1]-at[i]>=1:
    pk=M(dl[i:j])
    if m-j>=3 and M(dl[j:])-B<.5*(pk-B) and i>=6 and at[i-1]-at[0]>=10 and m-i>=7 and at[-1]-at[i]>=14:return SR,at[i]
   i=j
  else:i+=1
 c=[0,*A(dl)];T=c[-1]
 bk=max((k for k in R(6,m-6,m//2000 or 1)if at[k-1]-at[0]>=10 and at[-1]-at[k]>=14),key=lambda k:((T-c[k])/(m-k)-c[k]/k)*sqrt(min(k,m-k)),default=-1)
 if bk>=0:
  pre=dl[:bk];pm=M(pre);qm=M(dl[bk:]);g=S(pre)
  if qm-pm>max(.12,3*g):
   Lv=B+max(.06*(qm-B),1.2*s0);i=bk
   while i>0 and M(dl[max(0,i-2):i+1])>Lv:i-=1
   on=at[i];po=dl[bk:];p=L(po)
   q=p//3;a=M(po[:q]);b=M(po[q:2*q]);cc=M(po[2*q:])
   pk=max(a,b,cc);ex=pk-pm
   if ex>0 and pk-cc>.5*ex and cc-pm<.6*ex:return SR,on
   if cc-b>max(.12,2*g) and cc-a>max(.18,2.5*g):return SU,on
   idx=[round(i*(p-1)/min(p-1,39))for i in R(min(p,40))]
   sl=[(po[j]-po[i])/(at[bk+j]-at[bk+i])for i in idx for j in idx if j>i]
   if M(sl)*(at[-1]-at[bk])>max(.35,3*g) and cc>a:return SU,on
   return "step_stable",on
 tl=0
 while tl<m and dl[-1-tl]>Lv:tl+=1
 if 2<=tl<=5 and at[-1]-.5*(at[-tl-1]+at[-tl])<7:
  if tl<3 or dl[-1]>=dl[-tl]-max(.3,2*s0):return ID,None
 return "no_change",None
I=os.getenv("MAKEFUN_INPUT_DIR","/input");O=os.getenv("MAKEFUN_OUTPUT_DIR","/output")
for n in os.listdir(I):
 if n[-3:]==".in":
  d=json.load(open(I+"/"+n));lb,on=C(d["timestamps"],d["values"])
  if lb[0]in"ni":on=None
  open(O+"/"+n[:-2]+"out","w").write(json.dumps({"label":lb,"onset_time":on})+"\n")
