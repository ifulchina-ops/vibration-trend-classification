import os,json
from math import log
from bisect import bisect_left as B
R=range;N=len;O=sorted;Z="sustained_rise step_stable spike_recovery no_change insufficient_data".split();ND={"label":Z[4],"onset_time":None}
def Q(a,q):
 b=O(a);return b[min(N(b)-1,int(q*N(b)))]if b else 0
def M(a):return Q(a,.5)
def A(a):return sum(a)/N(a)if a else 0
def PP(ts,vs):
 p=O((t,log(v))for t,v in zip(ts,vs)if v>0 and v==v and t==t);ts=[x[0]for x in p];y=[x[1]for x in p];o=O(R(N(p)),key=y.__getitem__);cl=[];cu=[o[0]]
 for a,b in zip(o,o[1:]):
  if y[b]-y[a]>.5:cl.append(cu);cu=[]
  cu.append(b)
 cl.append(cu);hm=max([M([y[i]for i in c])for c in cl if N(c)>=8]or[M([y[i]for i in c])for c in cl if N(c)>=3]or[0]);ac={i for c in cl if N(c)>=3 and hm-M([y[i]for i in c])<=1.35 for i in c};ats=O(ts[i]for i in ac);tr=O(ac);kp=[i for k,i in enumerate(tr)if not(0<k<N(tr)-1 and abs(y[i]-M([y[tr[k-1]],y[tr[k+1]]]))>.9)]
 return ats,[ts[i]for i in kp],[y[i]for i in kp]
def DC(tt,yy):
 nb=int((tt[-1]-tt[0])/2.5)+1;bv=[[]for _ in R(nb)]
 for t,v in zip(tt,yy):bv[min(int((t-tt[0])/2.5),nb-1)].append(v)
 wt=[];wy=[]
 for k in R(nb):
  if bv[k]:wt.append(tt[0]+(k+.5)*2.5);wy.append(Q(bv[k],.6))
 W=N(wt);Ev=[Q(wy[max(0,i-2):i+3],.7)for i in R(W)];Sw=[0];S2w=[0];Se=[0];S2e=[0]
 for v in wy:Sw.append(Sw[-1]+v);S2w.append(S2w[-1]+v*v)
 for v in Ev:Se.append(Se[-1]+v);S2e.append(S2e[-1]+v*v)
 def sse(a,b,S,S2):return S2[b]-S2[a]-(S[b]-S[a])**2/(b-a)if b>a else 0
 js=[j for j in R(3,W-4)if wt[j]-wt[0]>=10 and wt[-1]-wt[j]>=14]
 bs=min(((sse(0,j,Sw,S2w)+sse(j,W,Sw,S2w),j)for j in js),default=None)
 if not bs:return None,None,0
 j=bs[1];eff=A(wy[j:])-A(wy[:j])
 sc=O((sse(0,j2,Se,S2e)+sse(j2,m,Se,S2e)+sse(m,W,Se,S2e),j2,m)for j2 in js for m in R(j2+2,W-2)if wt[-1]-wt[m]>=4 and wt[m-1]-wt[j2]<=32)
 bp=None
 for cd in sc[:6]:
  _,j2,m=cd;L1=A(Ev[:j2]);Lp=A(Ev[j2:m]);L3=A(Ev[m:])
  if(L3-L1)>.75*(Lp-L1):continue
  bj=B(tt,wt[j2]);pr=yy[:bj];sr=yy[bj:B(tt,wt[m-1]+1e-9)]
  if N(sr)>=2 and Q(sr,.85)-(Q(pr,.95)if pr else 0)<.2:continue
  bp=cd;break
 if bp and bp[0]<sse(0,j,Se,S2e)+sse(j,W,Se,S2e):return Z[2],(wt[bp[1]-1]+wt[bp[1]])/2,A(Ev[bp[1]:bp[2]])-A(Ev[:bp[1]])
 if eff<max(.15,2.4*M([abs(x-y)for x,y in zip(wy,wy[1:])])):return None,None,0
 if Q(wy[j:],.2)-Q(wy[:j],.2)<.45*eff:return None,None,0
 post=wy[j+4:];k=N(post);th=[A(post[i*k//3:(i+1)*k//3])for i in R(3)];L1=Q(wy[:j],.3)
 if th[2]-th[0]>.22*eff and th[1]-L1>=.25*eff:
  ef=Q(wy[j:],.85)-L1;on=wt[j]
  for i in R(max(3,j-10),W):
   if Ev[i]>=L1+.15*ef:on=wt[i]-1.25;break
  return Z[0],on,eff
 return Z[1],(wt[j-1]+wt[j])/2,eff
def TS(tt,yy,ats):
 n=N(tt)
 for s in R(8,1,-1):
  pt,py=tt[:n-s],yy[:n-s];T2,Y2=tt[n-s:],yy[n-s:];Lp=Q(py,.4)
  if min(Y2)<Lp+.22:continue
  ft=T2[0];ba=B(ats,ft);lpa=ats[ba-1]if ba>0 else ft;ms=ats[-1]-(lpa+ft)/2
  if Q(py,.95)>=M(Y2)-.06:continue
  if ms>=7:continue
  return s
 return
def classify(ts,vs):
 ats,tt,yy=PP(ts,vs)if ts else([],[],[])
 if N(ats)<15 or ats[-1]-ats[0]<14:return ND
 s=TS(tt,yy,ats)
 if s is not None:
  n=N(tt)
  if n-s>=13:
   l2,o2,e2=DC(tt[:n-s],yy[:n-s])
   if l2==Z[2]and e2<.5*(M(yy[n-s:])-M(yy[:n-s])):l2=None
   if l2:
    if l2==Z[0]:o2=DC(tt,yy)[1]
    return{"label":l2,"onset_time":min(max(o2,ts[0]),ts[-1])if o2 is not None else None}
  return ND
 lab,on,_=DC(tt,yy)
 return{"label":lab or Z[3],"onset_time":min(max(on,ts[0]),ts[-1])if lab else None}
if __name__=="__main__":
 DI=os.getenv("MAKEFUN_INPUT_DIR","/input");DO=os.getenv("MAKEFUN_OUTPUT_DIR","/output");os.makedirs(DO,exist_ok=True)
 for f in O(os.listdir(DI)):
  if f[-3:]==".in":
   d=json.load(open(DI+"/"+f))
   try:r=classify(d["timestamps"],d["values"])
   except Exception:r=ND
   json.dump(r,open(DO+"/"+f[:-3]+".out","w"))
