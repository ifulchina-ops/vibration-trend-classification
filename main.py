from math import*
import json,os
from bisect import bisect_left as B
N=len;X=range;S=sum
def M(a):
 b=sorted(a);n=N(b);return b[n//2]if n%2 else(b[n//2-1]+b[n//2])/2
def Q(a,q):
 b=sorted(a);return b[min(N(b)-1,max(0,int(q*N(b))))]
def D(a):
 if not a:return 0.
 m=M(a);return M([abs(x-m)for x in a])*1.4826
def H(r,c):
 a=abs(r);return r*r/2 if a<=c else c*(a-c/2)
def L(w,p,c):return S(H(w[i]-p[i],c)for i in X(N(w)))
def AV(a):return S(a)/N(a)
def SM(w,j,c):return L(w,[AV(w[:j])]*j+[AV(w[j:])]*(N(w)-j),c)
def P(T,V):
 n=N(T);Y=[log(max(v,1e-12))for v in V]
 def YM(c):return M([Y[i]for i in c])
 def TT(c):return sorted(T[i]for i in c)
 o=sorted(X(n),key=lambda i:Y[i]);cl=[];cu=[o[0]]
 for k in X(1,n):
  if Y[o[k]]-Y[o[k-1]]>.6:cl.append(cu);cu=[]
  cu.append(o[k])
 cl.append(cu);rf=[]
 for c in cl:
  st=[c]
  while st:
   cc=st.pop()
   if N(cc)>=8:
    g,k=max((Y[cc[k+1]]-Y[cc[k]],k)for k in X(N(cc)-1))
    if g>.35 and k+1>=3 and N(cc)-k-1>=3:st.append(cc[:k+1]);st.append(cc[k+1:]);continue
   rf.append(cc)
 lv0=[c for c in rf if N(c)>=3];out=[i for c in rf if N(c)<3 for i in c]
 if not lv0:return Y,list(T),list(X(n))
 lv=sorted(lv0,key=lambda c:YM(c));lm=[YM(c)for c in lv]
 tg={}
 for li,c in enumerate(lv):
  for i in c:tg[i]=li
 sq=sorted(X(n),key=lambda i:T[i]);rm=list(X(N(lv)))
 while rm:
  li=rm[0];l0=lm[li];runs=[];cu=None
  for i in sq:
   if tg.get(i,-1)==li:
    if cu is None:cu=[T[i],T[i],1]
    else:cu[1]=T[i];cu[2]+=1
   elif cu is not None:runs.append(cu);cu=None
  if cu is not None:runs.append(cu)
  fl=False
  for r0,r1,rc in runs:
   if rc<3 or r1-r0<4:continue
   af=[tg.get(i,-1)for i in sq if T[i]>r1];ha=af[0]if af else-1
   hs=(max(T[i]for i in lv[ha])-min(T[i]for i in lv[ha]))if ha>li else 0
   nb=S(1 for i in lv[ha]if T[i]<r0)if ha>li else 0
   rh=ha>li and N(lv[ha])>=7 and lm[ha]-l0>1.3 and(nb>=3 or(r0>T[sq[0]]and r0-T[sq[0]]<6 and nb>=1 and S(1 for i in lv[ha]if r1<T[i]<=r1+14)>=4 and r1-r0<=30 and(ha<=li or min(Y[i]for i in lv[ha])-max(Y[i]for i in lv[li])>.9)))and(N(lv[ha])>=N(lv[li])or hs>=30)
   rs=[Y[i]for i in sq if r1<T[i]<=r1+14]
   sh=r0==T[sq[0]]and N(rm)>1 and rs and M(rs)-l0>1.7
   hl=max((T[i]for h in rm[1:]for i in lv[h]),default=-1);tp=rm[-1]
   hf=min((T[i]for h in rm[1:]for i in lv[h]),default=0);hc=S(N(lv[h])for h in rm[1:])
   eh=r1==T[sq[-1]]and N(rm)>1 and lm[tp]-l0>1.3 and hc>=4 and hl-hf>=6 and hl<r0 and min(T[i]for i in lv[li])>hf
   ee=runs[0][0]==T[sq[0]]and runs[-1][1]==T[sq[-1]]and N(rm)>1 and lm[tp]-l0>1.5 and N(lv[tp])>=4 and hl<runs[-1][0]
   mh=any(lm[h]-l0>1.42 and 4<=N(lv[h])<=8 and(max(T[i]for i in lv[h])-min(T[i]for i in lv[h]))<25 and N(lv[li])>2*N(lv[h])and min(Y[i]for i in lv[h])-max(Y[i]for i in lv[li])>.8 and S(1 for i in lv[li]if T[i]>max(T[j]for j in lv[h]))>=3 for h in rm[1:])
   if rh or sh or eh or ee or mh:fl=True;break
  if not fl:break
  rm.pop(0)
 lk=[lv[i]for i in rm]or lv
 bg=[c for c in lk if N(c)>=4 and((max(T[i]for i in c)-min(T[i]for i in c))>=7 or N(c)>=max(8,int(.15*n)))]or lk
 hm=M([Y[i]for i in bg[-1]]);al=set()
 for c in lk:
  l1=YM(c);lt=TT(c)
  if hm-l1<=1.35:al.update(c);continue
  hi=[i for cc in lk if YM(cc)>l1 for i in cc]
  tt2=TT(bg[-1]);hr=tt2[max(0,int(.05*N(tt2)))]
  s2=sorted([(T[i],0)for i in c]+[(T[i],1)for i in hi])
  rn=S(1 for k in X(N(s2))if s2[k][1]==1 and(k==0 or s2[k-1][1]==0))
  rt=lt[0]<hr and lt[-1]>tt2[-1]and rn<=2
  bf=S(1 for t in lt if t<=hr)/N(lt)
  cf=N(c)>=6 and lt[-1]-lt[0]>=10 and bf>=.9 and N(bg[-1])>=7 and tt2[-1]-hr>=14 and hm-l1<=2.6
  if rt or cf:al.update(c)
 kl=[YM(c)for c in lk];kt=[TT(c)for c in lk]
 kn=[min(Y[i]for i in c)for c in lk];kx=[max(Y[i]for i in c)for c in lk]
 ch=True
 while ch:
  ch=False;ai=[k for k,c in enumerate(lk)if c and c[0]in al]
  for k,c in enumerate(lk):
   if not c or c[0]in al:continue
   for a in ai:
    gp=(kn[a]-kx[k])if kl[a]>kl[k]else(kn[k]-kx[a])
    if gp<.8:
     gp2=min(abs(kt[k][0]-kt[a][-1]),abs(kt[a][0]-kt[k][-1]))
     if(kt[k][0]<=kt[a][-1]and kt[a][0]<=kt[k][-1])or gp2<10:al.update(c);ch=True;break
 at=[T[i]for i in al];an,ax=(min(at),max(at))if at else(T[0],T[-1])
 ats=list(at)
 for i in out:
  if Y[i]>=hm-1.35 or an<T[i]<ax:ats.append(T[i])
 ats.sort()
 tr=sorted(al|{i for i in out if Y[i]>=hm-1.35},key=lambda i:T[i])
 kp=[];ty=[Y[i]for i in tr]
 for k,i in enumerate(tr):
  if 0<k<N(tr)-1:
   d1=ty[k]-ty[k-1];d2=ty[k]-ty[k+1]
   if(d1>.8 and d2>.8)or(d1<-.8 and d2<-.8):continue
  kp.append(i)
 tt=[T[i]for i in kp];yy=[Y[i]for i in kp];dr=set()
 for k in X(1,N(tt)):
  if tt[k]-tt[k-1]>6:
   sg=[j for j in X(k,N(tt))if tt[j]<tt[k]+14]
   hd=[j for j in sg if tt[j]<tt[k]+4];tl=[yy[j]for j in sg if tt[j]>=tt[k]+4]
   if hd and N(tl)>=3:
    rf2=M(tl)
    if yy[hd[0]]>rf2+.22 and yy[hd[-1]]<yy[hd[0]]-.05:
     for j in hd:
      if yy[j]>rf2+.15:dr.add(j)
 kp=[i for k,i in enumerate(kp)if k not in dr]
 return Y,ats,kp
def W(T,Y):
 sp=T[-1]-T[0];wd=min(4.,max(2.,sp/45));wd=max(wd,sp/140)if sp>0 else 1.
 bn={}
 for t,v in zip(T,Y):bn.setdefault(int((t-T[0])/wd),[]).append((t,v))
 wt=[];wy=[]
 for k in sorted(bn):
  b=bn[k];sv=sorted(x[1]for x in b);wt.append(M([x[0]for x in b]));wy.append(sv[min(N(sv)-1,int(.6*N(sv)))])
 return wt,wy,wd
def F(wt,wy,bs):
 pn=bs[0][1];L1=M(wy[:pn])if pn else wy[0]
 fs=[[f(t)for t in wt]for f,_ in bs];m=N(fs);n=N(wt)
 A=[[S(fs[a][i]*fs[b][i]for i in X(n))for b in X(m)]for a in X(m)]
 r=[S(fs[a][i]*(wy[i]-L1)for i in X(n))for a in X(m)]
 if m==1:
  if A[0][0]<=0:return None
  bb=[r[0]/A[0][0]]
 else:
  dt=A[0][0]*A[1][1]-A[0][1]*A[1][0]
  if abs(dt)<1e-12:return None
  bb=[(r[0]*A[1][1]-r[1]*A[0][1])/dt,(r[1]*A[0][0]-r[0]*A[1][0])/dt]
 return L1,bb,[L1+S(bb[a]*fs[a][i]for a in X(m))for i in X(n)]
def RF(wt,wy,t0,ww,c,it):
 w=N(wt);g=[min(1.,max(0.,(t-t0)/ww))for t in wt]
 s00=S((1-x)**2 for x in g);s01=S((1-x)*x for x in g);s11=S(x*x for x in g)
 r0=S((1-g[i])*wy[i]for i in X(w));r1=S(g[i]*wy[i]for i in X(w))
 dt=s00*s11-s01*s01
 if dt<=0:return None
 a1=(r0*s11-r1*s01)/dt;a2=(r1*s00-r0*s01)/dt;ok=True
 for _ in X(it):
  p2=[a1*(1-g[i])+a2*g[i]for i in X(w)]
  wq=[min(1.,c/max(abs(wy[i]-p2[i]),1e-9))for i in X(w)]
  s00=S(wq[i]*(1-g[i])**2 for i in X(w));s01=S(wq[i]*(1-g[i])*g[i]for i in X(w));s11=S(wq[i]*g[i]*g[i]for i in X(w))
  r0=S(wq[i]*(1-g[i])*wy[i]for i in X(w));r1=S(wq[i]*g[i]*wy[i]for i in X(w))
  dt=s00*s11-s01*s01
  if dt<=0:ok=False;break
  a1=(r0*s11-r1*s01)/dt;a2=(r1*s00-r0*s01)/dt
 return L(wy,[a1*(1-g[i])+a2*g[i]for i in X(w)],c),a1,a2,ok
def G(T,Y):
 if N(T)<13:return None,None
 wt,wy,wd=W(T,Y);w=N(wt)
 if w<8:return None,None
 E=[Q(wy[max(0,i-2):i+3],.7)for i in X(w)]
 se_=max(D([E[i+1]-E[i]for i in X(w-1)])/sqrt(2),.015)
 sw=max(D([wy[i+1]-wy[i]for i in X(w-1)])/sqrt(2),.015)
 c=max(2.5*sw,.05);F0=L(wy,[AV(wy)]*w,c)
 def gm(j):
  tj=(wt[j-1]+wt[j])/2 if 0<j<w else wt[0];k=B(T,tj)
  return tj,k>=6 and N(T)-k>=7 and(T[k-1]-T[0]>=10 if k>=2 else False)and(T[-1]-T[k]>=14 if N(T)-k>=2 else False)
 se=lambda a,b:sw*sqrt(1/max(a,1)+1/max(b,1))*2.
 bs_=None;br=None;bk=None;bp=None
 pe=[0.];pe2=[0.]
 for v in E:pe.append(pe[-1]+v);pe2.append(pe2[-1]+v*v)
 def s2e(a,b):
  if b<=a:return 0.
  s=pe[b]-pe[a];return pe2[b]-pe2[a]-s*s/(b-a)
 sc=[]
 for j in X(2,w-3):
  tj,ok=gm(j)
  if not ok:continue
  L1=AV(wy[:j]);L2=AV(wy[j:]);Ls=SM(wy,j,c)
  cd=(Ls,"step",tj,L2-L1,j,(L1,L2))
  if bs_ is None or Ls<bs_[0]:bs_=cd
  if bp is None or Ls<bp:bp=Ls
  for ww in(3.,6.,10.,16.,24.,36.):
   rf=RF(wt,wy,tj,ww,c,2 if w<=80 else 1)
   if rf is None:continue
   Lr,a1,a2,ok=rf;cd=(Lr,"ramp",tj,a2-a1,j,(a1,a2,ww))
   if bs_ is None or Lr<bs_[0]:bs_=cd
  ps2=wt[-1]-tj
  sh=[("lin",[lambda t,tj=tj:max(0.,t-tj)]),("sqrt",[lambda t,tj=tj:sqrt(max(0.,t-tj))]),("quad",[lambda t,tj=tj,S=ps2:max(0.,t-tj)/S,lambda t,tj=tj,S=ps2:(max(0.,t-tj)/S)**2]),("hinge",[lambda t,tj=tj,k=.4*ps2:min(max(0.,t-tj),k),lambda t,tj=tj,k=.4*ps2:max(0.,t-tj-k)])]
  for nm,fs in sh:
   r=F(wt,wy,[(f,j)for f in fs])
   if not r:continue
   L1r,bb,pr=r
   if nm=="quad"and(bb[0]<0 or bb[1]<0):
    kf=fs[1]if bb[0]<0 else fs[0];r=F(wt,wy,[(kf,j)])
    if not r or r[1][0]<=0:continue
    L1r,bb,pr=r;bb=(0.,bb[0])if kf is fs[1]else(bb[0],0.)
   if nm=="hinge"and bb[1]>0 and bb[0]<.3*bb[1]:continue
   if nm=="hinge"and(bb[0]<0 or bb[1]<0):
    if bb[0]<0 and bb[1]<=0:continue
    kf=fs[1]if bb[0]<0 else fs[0];r=F(wt,wy,[(kf,j)])
    if not r:continue
    L1r,bb,pr=r
    if bb[0]<=0:continue
   elif bb[0]<=0:continue
   Lr=L(wy,pr,c);cd=(Lr,nm,tj,pr[-1]-L1r,j,(L1r,tuple(bb)))
   if br is None or Lr<br[0]:br=cd
  for m in X(j+2,w-2):
   if wt[-1]-wt[m]<4:continue
   tm=(wt[m-1]+wt[m])/2
   if B(T,tm)-B(T,tj)<3 or N(T)-B(T,tm)<3:continue
   if wt[m-1]-wt[j]<1.0:continue
   sc.append((s2e(0,j)+s2e(j,m)+s2e(m,w),j,m))
 sc.sort(key=lambda x:x[0])
 ce=max(2.5*se_,.05);F0e=L(E,[AV(E)]*w,ce);sec=[]
 for _,j,m in sc[:40]:
  tj,ok=gm(j)
  if not ok:continue
  L1=AV(E[:j]);Lp=AV(E[j:m]);L3=AV(E[m:])
  Ls=L(E,[L1]*j+[Lp]*(m-j)+[L3]*(w-m),ce)
  cd=(Ls,"spike",tj,Lp-L1,j,(L1,Lp,L3,m));sec.append(cd)
  if bk is None or Ls<bk[0]:bk=cd
 def t3(j):
  sp=wt[-1]-wt[j];gs=[[],[],[]]
  for i in X(j,w):gs[0 if wt[i]<wt[j]+sp/3 else 1 if wt[i]<wt[j]+2*sp/3 else 2].append(E[i])
  return[Q(g,.65)if g else None for g in gs]
 def ps(cd,fm):
  if cd is None:return False
  Ls,nm,tj,ef,j,pr=cd;s=se(j,w-j);s2=se_*sqrt(1/max(j,1)+1/max(w-j,1))*2
  if fm=="spike":
   if ef<max(.18,3*s2):return False
   if F0e-Ls<max(.06,45*se_*se_):return False
   L1,Lp,L3,m=pr
   if Lp-L3<max(.14,2.5*s2):return False
   if L3-L1>.65*ef:return False
   pq=Q(wy[:j],.65);pk=Q(wy[j:m],.85);rq=Q(wy[m:],.6)
   if pk-pq<max(.2,2.5*s2):return False
   if Lp-L1<.2:return False
   if rq-pq>.4*(pk-pq):return False
   if pk-rq<max(.18,2*s2):return False
   ow=wy[:j]+wy[m:]
   if ow and max(ow)>=pk-.08:return False
   return True
  if ef<max(.15,3*s):return False
  if F0-Ls<30*max(se_,.35*sw)**2+.01:return False
  th=t3(j);pq=Q(E[:j],.65);eq=Q(E[j:],.65)-pq
  pw=Q(wy[:j],.65);ew=Q(wy[j:],.65)-pw
  if ew<(max(.1,2.5*s2)if fm=="step"else max(.07,2*s2)):return False
  if fm=="step":
   if Q(wy[j:],.2)-Q(wy[:j],.2)<.45*ew:return False
  else:
   spw=wt[-1]-wt[j];g2=[wy[i]for i in X(j,w)if wt[i]>=wt[j]+2*spw/3]
   if not g2 or Q(g2,.2)-Q(wy[:j],.2)<.45*ew or Q(g2,.35)-Q(wy[:j],.35)<.5*ew:return False
  if fm=="step":
   spw=wt[-1]-wt[j];gw=[[],[],[]]
   for i in X(j,w):gw[0 if wt[i]<wt[j]+spw/3 else 1 if wt[i]<wt[j]+2*spw/3 else 2].append(wy[i])
   if any(not g for g in gw):return False
   if min(Q(g,.65)for g in gw)<pw+max(.05,.35*ew):return False
   if eq<max(.12,3*s2):return False
   if any(v is None for v in th):return False
   if min(th)<pq+max(.06,.5*eq):return False
   pe3=E[:j]
   if N(pe3)>=6:
    h=N(pe3)//2
    if Q(pe3[h:],.65)-Q(pe3[:h],.65)>.85*eq+.08:return False
  else:
   if eq<max(.1,2.5*s2):return False
   if th[2]is None or th[1]is None:return False
   if th[2]<pq+max(.1,.4*eq):return False
   if th[1]<pq+.05*eq:return False
  return True
 p1=ps(bs_,"step");p2=ps(br,"rise");p3=ps(bk,"spike")
 if not p3:
  for cd in sorted(sec,key=lambda x:x[0]):
   if ps(cd,"spike"):bk=cd;p3=True;break
 bl=None;pl=False
 if not p3:
  Lv=[Q(wy[max(0,i-2):i+3],.3)for i in X(w)]
  sl=max(D([Lv[i+1]-Lv[i]for i in X(w-1)])/sqrt(2),.015);cl=max(2.5*sl,.05)
  F0l=L(Lv,[AV(Lv)]*w,cl);lc=[]
  for _,j,m in sc[:40]:
   tj,ok=gm(j)
   if not ok:continue
   L1=AV(Lv[:j]);Lp=AV(Lv[j:m]);L3=AV(Lv[m:])
   lc.append((L(Lv,[L1]*j+[Lp]*(m-j)+[L3]*(w-m),cl),"spike",tj,Lp-L1,j,(L1,Lp,L3,m)))
  for cd in sorted(lc,key=lambda x:x[0]):
   Ls,nm,tj,ef,j,pr=cd;L1,Lp,L3,m=pr
   s2l=sl*sqrt(1/max(j,1)+1/max(w-j,1))*2
   if ef<max(.18,3*s2l):continue
   if F0l-Ls<max(.06,45*sl*sl):continue
   if Lp-L3<max(.14,2.5*s2l):continue
   if L3-L1>.65*ef:continue
   pq=Q(Lv[:j],.65);pk=Q(Lv[j:m],.85);rq=Q(Lv[m:],.6)
   if pk-pq<max(.25,2.5*s2l):continue
   if Lp-L1<.22:continue
   if rq-pq>.45*(pk-pq):continue
   if pk-rq<max(.22,2*s2l):continue
   ow=wy[:j]+wy[m:]
   if ow and max(ow)>=Q(wy[j:m],.85)-.15:continue
   bl=cd;pl=True;break
 er=False;ere=False;ql=[None]*4;jj=br or bs_ or bk
 if jj is not None:
  j=jj[4]
  if w-j>=8:
   s4=(wt[-1]-wt[j])/4;qs=[]
   for a in X(4):
    g=[E[i]for i in X(j,w)if wt[j]+a*s4<=wt[i]<wt[j]+(a+1)*s4 or(a==3 and wt[i]==wt[-1])]
    qs.append(Q(g,.5)if g else None)
   if all(v is not None for v in qs):
    ere=qs[3]-qs[1]>max(.15,3*se_)and qs[3]-qs[2]>max(.12,2.5*se_)and qs[3]-qs[0]>max(.2,4*se_)and qs[2]>qs[1]-.02
    er=ere
   ql=[]
   for a in X(4):
    g=[wy[i]for i in X(j,w)if wt[j]+a*s4<=wt[i]<wt[j]+(a+1)*s4 or(a==3 and wt[i]==wt[-1])]
    ql.append(Q(g,.35)if g else None)
   if all(v is not None for v in ql):
    er=er or(ql[3]-ql[1]>max(.12,2.5*se_)and ql[3]-ql[2]>max(.1,2*se_)and ql[3]-ql[0]>max(.18,3.5*se_)and ql[2]>ql[1]-.04)
   if all(v is not None for v in qs)and w>=8:
    er=er or(qs[1]-qs[0]>.03 and qs[2]-qs[1]>.03 and qs[3]-qs[2]>.03 and qs[3]-qs[0]>.25 and M(E[-3:])-M(E[-8:-5])>.05)
 def sel():
  if bs_ is None:return 1e18
  j=bs_[4];return SM(E,j,ce)
 def rel():
  if br is None:return 1e18
  Ls,nm,tj,ef,j,pr=br;S=wt[-1]-tj
  if nm=="lin":fs=[lambda t,tj=tj:max(0.,t-tj)]
  elif nm=="sqrt":fs=[lambda t,tj=tj:sqrt(max(0.,t-tj))]
  elif nm=="quad":fs=[lambda t,tj=tj,S=S:max(0.,t-tj)/S,lambda t,tj=tj,S=S:(max(0.,t-tj)/S)**2]
  else:fs=[lambda t,tj=tj,k=.4*S:min(max(0.,t-tj),k),lambda t,tj=tj,k=.4*S:max(0.,t-tj-k)]
  r=F(wt,E,[(f,j)for f in fs]);return L(E,r[2],ce)if r else 1e18
 lb=None;ch=None;me=4*se_*se_+.005
 if p3 and(not p1 or bk[0]<sel()-me)and(not p2 or bk[0]<rel()-me):lb="spike_recovery";ch=bk
 elif pl and not p1 and(not p2 or bl[3]>=.4):lb="spike_recovery";ch=bl
 elif p1 and p2:
  if er and rel()<sel()-(.03 if(ere or(ql[3]is not None and ql[0]is not None and ql[3]-ql[0]>.8))else .06):lb="sustained_rise";ch=br
  else:lb="step_stable";ch=bs_
 elif p1:
  if er and br is not None and br[3]>=max(.15,4*se(br[4],w-br[4])):lb="sustained_rise";ch=br
  else:lb="step_stable";ch=bs_
 elif p2:lb="sustained_rise";ch=br
 elif p3:lb="spike_recovery";ch=bk
 if lb is None:return None,None
 Ls,nm,tj,ef,j,pr=ch
 if lb=="step_stable"and nm=="ramp"and bp:pr=pr+(Ls/bp,)
 return lb,R(T,Y,lb,nm,tj,pr,sw,j)
def R(T,Y,lb,nm,tj,pr,sw,j=0):
 wt,wy,wd=W(T,Y);w=N(wt)
 e=[Q(wy[max(0,i-4):i+1],.7)for i in X(w)]
 def cx(k,T2):
  a,b=e[k-1],e[k];f=(T2-a)/(b-a)if b>a else 0.
  return wt[k-1]+min(1.,max(0.,f))*(wt[k]-wt[k-1])
 lk=next((i for i in X(w)if wt[i]>=tj-12),1);hk=next((i for i in X(w)if wt[i]>tj+13),w-1)
 if lb=="sustained_rise":
  n=N(T);sd=max(1,n//800);st=T[::sd];sy=Y[::sd]
  sr=max(D([sy[i+1]-sy[i]for i in X(N(sy)-1)])/sqrt(2),.015);cr=max(2.5*sr,.05)
  def f0(t0,ap=True):
   pe=[sy[i]for i in X(N(st))if st[i]<t0-1]
   if N(pe)<5 or T[-1]-t0<10:return None
   L1=M(pe);S0=T[-1]-t0;fs=[min(1.,max(0.,(st[i]-t0)/S0))for i in X(N(st))]
   bl=None;s11=S(f*f for f in fs);s12=S(f**3 for f in fs);s22=S(f**4 for f in fs)
   r1=S(fs[i]*(sy[i]-L1)for i in X(N(st)));r2=S(fs[i]*fs[i]*(sy[i]-L1)for i in X(N(st)))
   dt=s11*s22-s12*s12;cn=[]
   if dt>0:
    b1=(r1*s22-r2*s12)/dt;b2=(r2*s11-r1*s12)/dt
    if b1>=0 and b2>=0 and b1+b2>.1:cn.append([L1+b1*fs[i]+b2*fs[i]*fs[i]for i in X(N(st))])
    if b2<0 and s11>0 and r1/s11>.1:cn.append([L1+(r1/s11)*fs[i]for i in X(N(st))])
    if b1<0 and s22>0 and r2/s22>.1:cn.append([L1+(r2/s22)*fs[i]*fs[i]for i in X(N(st))])
   if ap:
    for pw in(.5,.65,.8):
     gs=[f**pw for f in fs];dn=S(g*g for g in gs)
     if dn>0:
      A=S(gs[i]*(sy[i]-L1)for i in X(N(st)))/dn
      if A>.1:cn.append([L1+A*gs[i]for i in X(N(st))])
   for p2 in cn:
    l=L(sy,p2,cr)
    if bl is None or l<bl:bl=l
   return bl
  bq=None;bp=None;t0=tj-max(12,wd)
  while t0<=tj+max(30,2*wd):
   lq=f0(t0,False);lp=f0(t0,True)
   if lq is not None and(bq is None or lq<bq[0]):bq=(lq,t0)
   if lp is not None and(bp is None or lp<bp[0]):bp=(lp,t0)
   t0+=1.
  if bq is None:return tj
  up=bp is not None and bp[1]>=bq[1]+5;bst=bp if up else bq
  t0=bst[1]-1
  while t0<=bst[1]+1:
   l=f0(t0,up)
   if l is not None and l<bst[0]:bst=(l,t0)
   t0+=.25
  sw2=0.;st2=0.;t0=bst[1]-5
  while t0<=bst[1]+1:
   l=f0(t0,up)
   if l is not None:
    wq=exp(-(l-bst[0])/.01);sw2+=wq;st2+=wq*t0
   t0+=.5
  so=st2/sw2 if sw2>0 else bst[1]
  lf=f0(so-5,up);rg=f0(so+5,up)
  if(lf is None or lf-bst[0]<.05)or(rg is None or rg-bst[0]<.05):
   lo=[Q(sy[max(0,i-4):i+1],.25)for i in X(N(st))]
   pl=[lo[i]for i in X(4,N(st))if st[i]<tj-1]
   if N(pl)>=5:
    blo=Q(pl,.6);dlo=max(.05,1.8*D(pl))
    for i in X(4,N(st)-1):
     if st[i]<tj-15:continue
     if lo[i]>blo+dlo and lo[i+1]>blo+dlo:return(so+st[i]-1)/2
  return so
 if lb=="spike_recovery":
  m=pr[3]if N(pr)>3 else w-1
  prr=[Y[i]for i in X(N(T))if T[i]<tj-6]or Y[:max(1,j)]
  L1=M(prr);pkr=[Y[i]for i in X(N(T))if tj-2<=T[i]<=(wt[m]if m<w else T[-1])]
  Lp=Q(pkr,.8)if pkr else pr[1];ef=Lp-L1
  if ef>.1:
   for i in X(N(T)):
    if T[i]<tj-12:continue
    if Y[i]>L1+.35*ef and S(Y[i:i+3])/max(1,N(Y[i:i+3]))>L1+.5*ef and S(Y[i+2:i+5])/max(1,N(Y[i+2:i+5]))>L1+.75*ef:return T[i]-1
  pq=Q([wy[i]for i in X(w)if wt[i]<tj-6],.65)if j>0 else Q([e[i]for i in X(4,w)if wt[i]<tj-1]or e[:max(1,j)],.7)
  ee=Q(wy[j:m],.85)-pq if m>j else pr[1]-pr[0];T2=pq+.35*ee
  for k in X(max(1,lk),min(hk,w-1)):
   if e[k]>T2 and e[k+1]>T2:return cx(k,T2)-2.5
  return tj
 cw=max(2.5*sw,.05);swn=1e18
 for j2 in X(2,w-1):
  swn=min(swn,SM(wy,j2,cw))
 br=None
 for ww in(6,10,16,24,36):
  t0=tj-max(8,wd)
  while t0<=tj+max(8,wd):
   rf=RF(wt,wy,t0,ww,cw,1)
   if rf is not None and rf[3]:
    if br is None or rf[0]<br[0]:br=(rf[0],t0,ww)
   t0+=.5
 ro=br[1]if br is not None else None;rr=br[0]/swn if br is not None else 9.
 if nm=="ramp"and N(pr)>3 and pr[3]<.7 and pr[2]>=10 and pr[1]-pr[0]>=.5:
  ww=pr[2];bst=None;t0=tj-6
  while t0<=tj+6:
   rf=RF(wt,wy,t0,ww,cw,2)
   if rf is not None:
    if bst is None or rf[0]<bst[0]:bst=(rf[0],t0)
   t0+=.25
  return bst[1]if bst else tj
 n=N(T);sd=max(1,n//600);st=T[::sd];sy=Y[::sd]
 L1f=pr[0];eff=pr[1]-pr[0]
 cp=max(2.5*max(D([sy[i+1]-sy[i]for i in X(N(sy)-1)])/sqrt(2),.015),.05);cn=[]
 for k in X(1,N(st)):
  if abs(st[k]-tj)>max(12,1.6*wd):continue
  pe=sy[:k];po=sy[k:]
  if N(pe)<4 or N(po)<4:continue
  if st[k]-st[0]<8:continue
  if M(sy[max(0,k-5):k])>L1f+max(.14,.4*eff):continue
  if M(sy[k:k+5])<L1f+max(.1,.35*eff):continue
  cn.append((L(sy,[M(pe)]*k+[M(po)]*(N(st)-k),cp),k))
 if cn:
  lb2,kb=min(cn);kk=min(k for l,k in cn if l<=lb2*1.05+.002 and st[k]>=st[kb]-6)
  so=(st[kk-1]+st[kk])/2
  if ro is not None and((rr<.75 and so-8<=ro<=so+3)or(rr<.92 and so-4<=ro<=so+3)):return ro
  return so
 return tj
def K(T,Y,ats,tidx):
 tt=[T[i]for i in tidx];yy=[Y[i]for i in tidx];n=N(tt)
 if n<8:return None
 _wt,_wy,_wd=W(tt,yy)
 sp=max(D([_wy[i+1]-_wy[i]for i in X(N(_wy)-1)])/sqrt(2),.02)if N(_wy)>2 else .05
 for s in X(min(30,n-6),1,-1):
  pt,py=tt[:n-s],yy[:n-s];tt2,ty=tt[n-s:],yy[n-s:]
  rc=[v for t,v in zip(pt,py)if t>=tt2[0]-45]
  if N(rc)<6:rc=py
  Lp=sorted(rc)[min(N(rc)-1,int(.4*N(rc)))];tm=M(ty)
  if tm-Lp<max(.25,3*sp):continue
  p10=[v for t,v in zip(pt,py)if t>=tt2[0]-10]
  if N(p10)>=3 and tm-M(p10)<=max(.25,3*sp):continue
  if min(ty)<Lp+max(.12,2*sp):continue
  ft=tt2[0];lpa=max([t for t in ats if t<ft],default=ft);la=ats[-1]
  ms=la-(lpa+ft)/2
  wt,wy,wd=W(pt,py)if N(pt)>=8 else([],[],1)
  eh=max(M(wy[max(0,i-1):i+2])for i in X(N(wy)))if wy else Lp
  if eh>=tm-max(.06,sp):continue
  if ms>=7:continue
  if ft-lpa>4.5 and ty[-1]<ty[0]-.08:continue
  ge=None
  for gi in X(1,n):
   if tt[gi]-tt[gi-1]>4.5 and ft-8<=tt[gi]<=ft:ge=tt[gi]
  if ge is not None:
   sg=[yy[gi]for gi in X(n)if ge<=tt[gi]<=ft+2]
   if sg and sg[0]>Lp+.2 and(sg[-1]<sg[0]-.08 or M(sg[-2:])<sg[0]-.15):continue
  return s
 return None
def Z(T,V):
 T=[float(t)for t in T];V=[float(v)for v in V]
 if not T:return{"label":"insufficient_data","onset_time":None}
 Y,ats,ti=P(T,V)
 if N(ats)<15 or(ats and ats[-1]-ats[0]<14):return{"label":"insufficient_data","onset_time":None}
 tt=[T[i]for i in ti];yy=[Y[i]for i in ti]
 s=K(T,Y,ats,ti)
 if s is not None:
  n=N(tt)
  if n-s>=13:
   l2,o2=G(tt[:n-s],yy[:n-s])
   if l2:return{"label":l2,"onset_time":round(float(min(max(o2,T[0]),T[-1])),4)}
  return{"label":"insufficient_data","onset_time":None}
 lb,on=G(tt,yy)
 if lb:return{"label":lb,"onset_time":round(float(min(max(on,T[0]),T[-1])),4)}
 return{"label":"no_change","onset_time":None}
def main():
 di=os.environ.get("MAKEFUN_INPUT_DIR","/input");do=os.environ.get("MAKEFUN_OUTPUT_DIR","/output")
 os.makedirs(do,exist_ok=True)
 for fn in sorted(os.listdir(di)):
  if not fn.endswith(".in"):continue
  d=json.load(open(os.path.join(di,fn)))
  r=Z(d["timestamps"],d["values"])
  open(os.path.join(do,fn[:-3]+".out"),"w").write(json.dumps(r,separators=(",",":"))+"\n")
if __name__=="__main__":main()
