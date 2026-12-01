import json,os
from math import*
from statistics import median as M
from itertools import accumulate as A
ID="insufficient_data";SR="spike_recovery";SU="sustained_rise"
def D(a):return M(a)if a else 0
def S(a):
 if len(a)<3:return .1
 m=M(a);return 1.4826*M([abs(x-m)for x in a])+1e-9
def F(t,v):
 lv=sorted(log(x)for x in v if x>0);n=len(lv)
 if n<8:return None
 c=[0,*A(lv)];T=c[n];bi=-1;bs=0
 for i in range(3,n-3):
  w=i/n;s=w*(1-w)*((T-c[i])/(n-i)-c[i]/i)**2
  if s>bs:bs,bi=s,i
 if bi<0:return None
 sep=D(lv[bi:])-D(lv[:bi]);sl=S(lv[:bi]);h=exp(.5*(lv[bi-1]+lv[bi]))
 if sep>1.6 and sl<.2:return h
 if sep>.9 and sl<.12 and .12<=bi/n<=.62 and any(v[i]<=h for i in range(len(v))if t[i]>t[0]+.66*(t[-1]-t[0])):return h
 return None
def G(t,lv):
 n=len(lv)
 if n<5:return t,lv
 k=[1]*n
 for i in range(n):
  nb=lv[max(0,i-1):i]+lv[i+1:i+2]
  if nb and abs(lv[i]-D(nb))>.9 and abs(lv[i]-D([lv[j]for j in range(max(0,i-2),min(n,i+3))if j!=i]))>.9:k[i]=0
 return [t[i]for i in range(n)if k[i]],[lv[i]for i in range(n)if k[i]]
def C(t,v):
 h=F(t,v)
 if h is None:at,av=list(t),list(v)
 else:at=[x for x,y in zip(t,v)if y>h];av=[y for y in v if y>h]
 if len(av)<15 or at[-1]-at[0]<14:return ID,None
 lv=[log(x)for x in av];dt,dl=G(at,lv);m=len(dl)
 if m<15:dt,dl,m=at,lv,len(lv)
 e=dl[:max(6,min(m//3,40))];base=D(e);sig=max(S(e),.04)
 q=P(dt,dl,base,sig)
 if q is not None:return SR,q
 c=[0,*A(dl)];T=c[m];st=1 if m<=4000 else max(1,m//2000);bs=-1;bk=-1
 for k in range(6,m-6,st):
  if dt[k-1]-dt[0]<10 or dt[-1]-dt[k]<14:continue
  sh=(T-c[k])/(m-k)-c[k]/k
  if sh<=0:continue
  s=sh*sqrt(min(k,m-k))
  if s>bs:bs,bk=s,k
 if bk>=0:
  pm=D(dl[:bk]);qm=D(dl[bk:]);sh=qm-pm;g=max(S(dl[:bk]),.04)
  if sh>max(.12,3*g):return H(dt,dl,bk,pm,g)
 if R(at,av,dt,dl,base,sig):return ID,None
 return "no_change",None
def P(dt,dl,base,sig):
 m=len(dl);L=base+max(.35,3*sig);late=D(dl[2*m//3:]);i=0
 while i<m:
  if dl[i]>L:
   j=i
   while j<m and dl[j]>L:j+=1
   run=dl[i:j]
   if len(run)>=3 and dt[j-1]-dt[i]>=1:
    pk=D(run);af=dl[j:]
    if len(af)>=3 and D(af)-base<.5*(pk-base) and late-base<.6*(pk-base) and i>=6 and dt[i-1]-dt[0]>=10 and m-i>=7 and dt[-1]-dt[i]>=14:return dt[i]
   i=j
  else:i+=1
 return None
def H(dt,dl,k,base,sig):
 pt,po=dt[k:],dl[k:];p=len(po);e=dl[:max(6,min(len(dl)//3,40))]
 on=O(dt,dl,k,D(e),max(S(e),.04))
 a=D(po[:max(1,p//3)]);b=D(po[p//3:max(p//3+1,2*p//3)]);c=D(po[2*p//3:])
 pk=max(a,b,c);ex=pk-base;rc=pk-c
 if ex>0 and rc>.5*ex and c-base<.6*ex:return SR,on
 if c-b>max(.12,2*sig) and c-a>max(.18,2.5*sig):return SU,on
 if W(pt,po)*(pt[-1]-pt[0])>max(.35,3*sig) and c>a:return SU,on
 return "step_stable",on
def W(t,y):
 n=len(t)
 if n<3 or t[-1]==t[0]:return 0
 idx=list(range(n))if n<=60 else [round(i*(n-1)/59)for i in range(60)]
 sl=[(y[j]-y[i])/(t[j]-t[i])for a,i in enumerate(idx)for j in idx[a+1:]if t[j]>t[i]]
 return D(sl)if sl else 0
def O(dt,dl,k,base,sig):
 L=base+max(.06*(D(dl[k:])-base),1.2*sig)
 sm=[D(dl[max(0,i-1):i+2])for i in range(len(dl))];i=k
 while i>0 and sm[i-1]>L:i-=1
 return dt[min(i,len(dt)-1)]
def R(at,av,dt,dl,base,sig):
 if len(dl)<8:return 0
 L=base+max(.35,3*sig);tl=next((i for i,x in enumerate(reversed(dl))if x<=L),len(dl))
 if not 2<=tl<=5:return 0
 fe=dt[len(dt)-tl];lp=dt[max(0,len(dt)-tl-1)]
 if at[-1]-.5*(lp+fe)>=7:return 0
 tv=dl[len(dl)-tl:]
 return 0 if tl>=3 and tv[-1]<tv[0]-max(.3,2*sig)else 1
I=os.getenv("MAKEFUN_INPUT_DIR","/input");O2=os.getenv("MAKEFUN_OUTPUT_DIR","/output");os.makedirs(O2,exist_ok=True)
for n in sorted(os.listdir(I)):
 if n[-3:]==".in":
  d=json.load(open(os.path.join(I,n)));t=[*map(float,d["timestamps"])];v=[*map(float,d["values"])]
  lb,on=C(t,v)
  if lb[0]in"ni":on=None
  elif on is None:on=t[len(t)//2]
  on=None if on is None else min(max(float(on),t[0]),t[-1])
  open(os.path.join(O2,n[:-3]+".out"),"w").write(json.dumps({"label":lb,"onset_time":on})+"\n")
