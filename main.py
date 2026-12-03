import math,os,json;from bisect import bisect_left as B,bisect_right as BR,insort as I;from operator import mul;from itertools import accumulate as AU
R=range;N=len;O=sorted;E=1e-9;RW=(6,10,16,24,36);Z="sustained_rise step_stable spike_recovery no_change insufficient_data".split()
def M(a):
 b=O(a);n=N(b);return(b[(n-1)//2]+b[n//2])/2
def Q(a,q):
 b=O(a);return b[int(q*N(b))]
def A(a):return sum(a)/N(a)
def C(x):return min(1,max(0,x))
def D(a,b):return sum(map(mul,a,b))
def L(w,p,c):
 c2=c*c/2;return sum(d*d/2 if(ad:=abs(d))<=c else c*ad-c2 for d in(a-b for a,b in zip(w,p)))
def G(a):
 d=[y-x for x,y in zip(a,a[1:])]
 if not d:return.015
 m=M(d);return max(M([abs(x-m)for x in d])*1.048358,.015)
def K(x):return max(2.5*x,.05)
def Y(g,h,y,w=None):
 u=g if w is None else list(map(mul,w,g));v=h if w is None else list(map(mul,w,h));a=D(u,g);b=D(u,h);c=D(v,h);d=D(u,y);e=D(v,y)
 t=a*c-b*b;return((d*c-e*b)/t,(e*a-d*b)/t)if t>0 else None
def PM(sy):
 out=[0];sv=[]
 for v in sy:I(sv,v);out.append(M(sv))
 return out
def PP(ts,vs):
 n=N(ts);y=[math.log(max(v,1e-12))for v in vs];o=O(R(n),key=y.__getitem__);cl=[];cu=[o[0]]
 for a,b in zip(o,o[1:]):
  if y[b]-y[a]>.6:cl.append(cu);cu=[]
  cu.append(b)
 cl.append(cu);rf=[]
 for c0 in cl:
  if N(c0)>=8:
   g,k=max((y[c0[i+1]]-y[c0[i]],i)for i in R(N(c0)-1))
   if g>.35 and k+1>=3 and N(c0)-k-1>=3:rf+=[c0[:k+1],c0[k+1:]];continue
  rf.append(c0)
 lv=[c0 for c0 in rf if N(c0)>=3];ou=[i for c0 in rf if N(c0)<3 for i in c0]
 if not lv:return y,ts,[*R(n)]
 lm=[M([y[i]for i in c0])for c0 in lv];lm,lv=map(list,zip(*O(zip(lm,lv),key=lambda z:z[0])));lt=[[ts[i]for i in O(c0)]for c0 in lv]
 while N(lv)>1:
  rn=[];cu=None
  for i in O(lv[0]):
   if cu is not None and i-cu[2]>3:rn.append(cu);cu=None
   if cu is None:cu=[ts[i],ts[i],i]
   else:cu[1]=ts[i];cu[2]=i
  if cu is not None:rn.append(cu)
  dr=0;tp=N(lv)-1;hl=max(x[-1]for x in lt[1:]);hf=min(x[0]for x in lt[1:])
  for r0,r1,_ in rn:
   if r1-r0<4:continue
   for h in R(1,N(lv)):
    if lm[h]-lm[0]<=1.3:continue
    nb=B(lt[h],r0);na=N(lt[h])-B(lt[h],r1+E)
    if nb>=2 and na>=1:dr=1;break
   if dr:break
   if r1==ts[-1]and lm[tp]-lm[0]>1.3 and hl<r0 and lt[0][0]>hf:dr=1;break
  if not dr:break
  for q in(lv,lm,lt):q.pop(0)
 h=max((k for k in R(N(lv))if N(lv[k])>=8),default=N(lv)-1);hm=lm[h];ht=lt[h];hr=Q(ht,.05);q1=Q(ht,.95);hd=max(B(ht,q1+E)-B(ht,hr),1)/max(q1-hr,1);ac=set()
 for k in R(N(lv)):
  if hm-lm[k]<=1.35:ac.update(lv[k]);continue
  nb=B(lt[k],hr+E);kd=nb/max(lt[k][nb-1]-lt[k][0],1)if nb else 0
  if lt[k][-1]-lt[k][0]>=10 and kd>=.52*hd and Q([y[i]for i in lv[h]],.35)-Q([y[i]for i in lv[k]],.65)<=1.6:ac.update(lv[k])
 ats=O([ts[i]for i in ac]);tr=O(ac|{i for i in ou if y[i]>=hm-1.35},key=ts.__getitem__);kp=[];ty=[y[i]for i in tr]
 for k,i in enumerate(tr):
  if 0<k<N(tr)-1:
   if abs(d1:=ty[k]-ty[k-1])>.8 and abs(d2:=ty[k]-ty[k+1])>.8 and d1*d2>0:continue
  kp.append(i)
 tt=[ts[i]for i in kp];yy=[y[i]for i in kp];dr=set()
 for k in R(1,N(tt)):
  if tt[k]-tt[k-1]>6:
   e=B(tt,tt[k]+14);h2=[j for j in R(k,e)if tt[j]<tt[k]+4];tl=[yy[j]for j in R(k,e)if tt[j]>=tt[k]+4]
   if h2 and N(tl)>=3:
    r0=M(tl);hx=max(yy[j]for j in h2)
    if hx>r0+.22 and yy[h2[-1]]<hx-.05:dr.update(j for j in h2 if yy[j]>r0+.15)
 return y,ats,[i for k,i in enumerate(kp)if k not in dr]
def BS(tt,yy):
 sp=tt[-1]-tt[0];wd=max(min(4,max(2,sp/45)),sp/90);nb=int(sp/wd)+1;bv=[[]for _ in R(nb)];bt=[[]for _ in R(nb)];t0=tt[0]
 for t,v in zip(tt,yy):
  k=min(int((t-t0)/wd),nb-1);bv[k].append(v);bt[k].append(t)
 wt=[];wy=[]
 for k in R(nb):
  b=bv[k]
  if not b:continue
  wt.append(M(bt[k]));wy.append(Q(b,.6))
 return wt,wy,wd
def SE(st,sy,o,c,L1,mode,it=2):
 S0=st[-1]-o;f=[C((x-o)/S0)for x in st];r=[v-L1 for v in sy];c2=c*c/2;bt=None;bdl=None;bdet=0;amp=0
 bb=([math.sqrt(x)for x in f],f,[x*x for x in f],[min(x,.4)for x in f],[x-min(x,.4)for x in f])
 fv=C(12/S0);amin=.05 if mode else 0
 for si in R(4):
  if not mode and si==1:continue
  gs=bb[3:]if si==3 else(bb[si],)
  w=None;dl=None;co=None
  for _ in R(it if mode else 1):
   if N(gs)==1:
    g=gs[0];wg=g if w is None else list(map(mul,w,g));dn=D(wg,g)
    if dn<=0:break
    a=D(wg,r)/dn
    if a<=amin:break
    co=(a,);dl=[x-a*z for x,z in zip(r,g)]
   else:
    rr=Y(gs[0],gs[1],r,w)
    if not rr or rr[0]<0 or rr[1]<0 or rr[0]+rr[1]<=amin:break
    co=rr;dl=[x-rr[0]*z-rr[1]*u for x,z,u in zip(r,gs[0],gs[1])]
   if mode:w=[(.25 if d>0 else 1)*(1 if(ad:=abs(d))<=c else c/ad)for d in dl]
  if dl is not None:
   l=sum((d*d/2 if(ad:=abs(d))<=c else c*ad-c2)*(.5 if mode and d>0 else 1)for d in dl)
   if bt is None or l<bt:
    bt=l;bdl=dl;amp,bdet=(co[0]*.4+co[1]*.6,co[0]*min(fv,.4)+co[1]*(fv-min(fv,.4)))if si==3 else(co[0],co[0]*(math.sqrt(fv),fv,fv*fv)[si])
 return bt,amp,bdl,bdet/c
def SF(sx,sy,t0,c,pm=None):
 if sx[-1]-t0<10:return
 k=B(sx,t0-1);L1=pm[k]if pm else M(sy[:k])
 r=SE(sx,sy,t0,c,L1,0);return r[0],r[1]
def AC(res):
 n=N(res)
 if n<6:return 0
 m=A(res);num=sum((x-m)*(z-m)for x,z in zip(res[1:],res));den=sum((x-m)**2 for x in res);return num/den if den>0 else 0
def SN(st,sy,cr,step):
 def sc(ctr,hw,st_,it):
  prof=[];bo=None;o,ohi=(st[0]+5,st[-1]-12)if ctr is None else(max(st[0]+5,ctr-hw),min(st[-1]-12,ctr+hw))
  while o<=ohi:
   k=B(st,o-1)
   if k>=5:
    fr=SE(st,sy,o,cr,Q(sy[:k],.35),1,it)
    if fr[0]is not None:
     prof.append((fr[0],o))
     if bo is None or fr[0]<bo[0]:bo=(fr[0],o,fr)
   o+=st_
  return prof,bo
 prof,bo=sc(None,0,step,1 if step>1.25 else 2)
 if not prof:return prof,bo,None,None,[]
 oa=bo[1];oq=P60(prof);dl=bo[2][2]
 if step>1.25:
  tau=max(.25,.05*min(prof)[0])
  fp,fb=sc((oa+oq)/2,abs(oa-oq)/2+1.5*step,step/8,2)
  if fb:oa=fb[1];dl=fb[2][2]
  if fp:oq=P60(fp,tau)
 return prof,bo,oa,oq,dl
def PF(tt,yy,kind,W,q):
 cr=K(G(yy));sp=tt[-1]-tt[0];big=sp>175;stp=max(1,N(tt)//((180,300),(110,140))[big][kind]);st=tt[::stp]
 if kind==0:sy=yy[::stp]
 else:
  sy=[]
  for t in st:
   lo=B(tt,t-W/2);seg=yy[lo:BR(tt,t+W/2)];sy.append(Q(seg,q)if seg else yy[min(lo,N(yy)-1)])
 step=sp/64 if big else 1.25;prof,bo,oa,oq,dl=SN(st,sy,cr,step)
 return prof,st,sy,cr,oa,oq,dl,step
def P60(prof,tau=None):
 lm=min(prof)[0];tau=tau or max(.25,.05*lm);ws=[(math.exp(-(l-lm)/tau),o)for l,o in prof];tot=sum(w for w,_ in ws);ac=0
 for w,o in ws:
  ac+=w
  if ac>=.6*tot:return o
 return prof[-1][1]
def AW(st,dl,o):return AC([d for t,d in zip(st,dl)if o-2<=t<=o+20])
def RO(tt,yy,hint=None,bins=None):
 fb_=hint if hint is not None else tt[N(tt)//2];oas=[];oqs=[];acs=[];raw=None
 if N(tt)<25:return fb_
 for kind,W,q in((0,6,.3),(1,6,.3),(1,7,.2)):
  prof,st,sy,cr,oa,oq,dl,step=PF(tt,yy,kind,W,q)
  if not prof:continue
  oas.append(oa);oqs.append(oq)
  acs.append(AW(st,dl,oa))
  if kind==0:raw=(prof,st,sy,cr)
 if not oas:return fb_
 oaM,oqM,acm=Q(oas,.5),Q(oqs,.5),Q(acs,.5)
 prof,st,sy,cr=raw;fr=SE(st,sy,oaM,cr,Q(sy[:B(st,oaM-1)],.35),1);dl,det=fr[2:]if fr[0]is not None else([],0)
 ace=AW(st,dl,oaM);acp=AC([d for t,d in zip(st,dl)if t<oaM-2])
 pick=oqM if(det<.4 or(ace>.3 and(oqM<oaM or det<1.6))or(acm>.3 and acp>0 and det<1.6))else oaM
 wt,wy,wd=bins if bins else BS(tt,yy);c=K(G(wy));pm=PM(wy)
 sfb=min(((r[0],o)for l,o in prof if(r:=SF(wt,wy,o,c,pm))and r[0]is not None),default=None)
 if sfb is not None:
  lm=min(prof)[0];tau=max(.25,.05*lm);lsf=min(prof,key=lambda z:abs(z[1]-sfb[1]))[0]
  if sfb[1]>pick+5 and(lsf-lm)/tau<=.3 and det<1:pick=sfb[1]
 return pick
def F2(wt,wy,t0,w,c):
 g=[C((t-t0)/w)for t in wt];u=[1-x for x in g];r=Y(u,g,wy)
 if not r:return
 P=lambda a,b:[a*x+b*z for x,z in zip(u,g)];a,b=r;p=P(a,b);r=Y(u,g,wy,[min(1,c/max(abs(x-z),E))for x,z in zip(wy,p)])
 if r:a,b=r;p=P(a,b)
 return a,b,L(wy,p,c)
def EC(wt,wy,wd,j,m,frac,ca=0):
 W=N(wt);E2=[Q([wy[q]for q in R(max(0,i-2),i+1 if ca else min(W,i+3))if abs(wt[q]-wt[i])<=2.2*wd],.7)for i in R(W)];L1=A(E2[:j]);seg=E2[j:m]if m else E2[j:];ef=Q(seg,.85)-L1;T=L1+frac*ef;hi=min(W-1,m+2)if m else W-1
 for k in R(max(1,j-3),hi):
  if E2[k]>T and E2[k+1]>T:
   a,b=E2[k-1],E2[k];f=(T-a)/(b-a)if b>a else 0;return wt[k-1]+C(f)*(wt[k]-wt[k-1]),ef
 return None,ef
def RF(tt,yy,lab,tj,par,sw,j=0,bins=None,qk=0):
 wt,wy,wd=bins if bins else BS(tt,yy);W=N(wt)
 if lab==Z[0]:return tj if qk else RO(tt,yy,tj,bins)
 if lab==Z[2]:
  m=par[3];ec=None;ef=0;ok=0<j<m<=W
  if ok:ec,ef=EC(wt,wy,wd,j,m,.35,1)
  L1=M(yy[:B(tt,tj-6)])
  if ec is not None and ok:
   kk=min(B(wt,ec),W-1)
   if kk>0 and wt[kk]-wt[kk-1]>4.5:
    for i in R(max(1,B(tt,wt[kk-1]-2)),N(tt)):
     if yy[i]>L1+.15*ef and M(yy[i:i+3])>L1+.12*ef:
      T=L1+.15*ef;a,b=yy[i-1],yy[i];f=(T-a)/(b-a)if b>a else 0;ec=tt[i-1]+C(f)*(tt[i]-tt[i-1]);break
  return ec if ec is not None else tj
 cw=K(sw);ec,_=EC(wt,wy,wd,j,0,.5);sn=par[-1];br=None
 for w in RW:
  if wd>=w:continue
  t0=tj-22
  while t0<=tj+8:
   r=F2(wt,wy,t0,w,cw)
   if r:
    l=r[2]
    if br is None or l<br[0]:br=(l,t0,w)
   t0+=1
 ron,rr=(br[1],br[0]/sn if sn>0 else 9)if br else(None,9);n=N(tt);sp=max(1,n//1200);st=tt[::sp];sy=yy[::sp];L1=par[0];eff=par[1]-par[0];cp=K(G(sy));cd=[];pm=PM(sy);sm=PM(sy[::-1])[::-1]
 for k in R(1,N(st)):
  if abs(st[k]-tj)>max(12,1.6*wd):continue
  if M(sy[max(0,k-5):k])>L1+max(.14,.4*eff):continue
  if M(sy[k:k+5])<L1+max(.1,.35*eff):continue
  cd.append((L(sy,[pm[k]]*k+[sm[k]]*(N(st)-k),cp),k))
 if cd:
  lb,kb=min(cd);kk=min(k for l,k in cd if l<=lb*1.05+.002 and st[k]>=st[kb]-6);so=(st[kk-1]+st[kk])/2
  if wd>6:return so
  a=B(st,so-2);b=B(st,so);c=B(st,so+2);sh=b-a>=2 and c-b>=2 and M(sy[b:c])-M(sy[a:b])>=.7*eff;e2=max(ec,tj-8)if ec is not None else 9e9
  if ron is not None and((rr<.75 and so-(4 if sh else max(4,.9*br[2]))<=ron<=so+3)or(rr<.92 and so-4<=ron<=so+3)):return e2 if e2<ron-2 and not sh else ron
  return e2 if e2<so-2 and not sh else so
 if wd>6:return tj
 return max(ec,tj-8)if(ec is not None and ec<tj-2)else tj
def DC(tt,yy,qk=0):
 if N(tt)<13:return None,None,0
 wt,wy,wd=BS(tt,yy);W=N(wt);Ev=[Q(wy[max(0,i-2):i+3],.7)for i in R(W)];sw=G(wy);sg=max(G(Ev),.35*sw);c=K(sw);ce=K(sg);bs=None;br=None;bp=9e9;bc=None;pm=PM(wy);pe=[0,*AU(Ev)];pe2=[0,*AU(v*v for v in Ev)];pw=[0,*AU(wy)];pw2=[0,*AU(v*v for v in wy)]
 def s2(P,P2,a,b):
  if b<=a:return 0
  s=P[b]-P[a];return(P2[b]-P2[a])-s*s/(b-a)
 def s3(P,P2,j,m):return s2(P,P2,0,j)+s2(P,P2,j,m)+s2(P,P2,m,W)
 sc=[];scw=[];jc=[]
 for j in R(2,W-3):
  tj=(wt[j-1]+wt[j])/2;k=B(tt,tj)
  if k<6 or N(tt)-k<7 or tt[k-1]-tt[0]<10 or tt[-1]-tt[k]<14:continue
  L1=A(wy[:j]);L2=A(wy[j:]);Ls=L(wy,[L1]*j+[L2]*(W-j),c);bp=min(bp,Ls);cd=(Ls,0,tj,L2-L1,j,(L1,L2));jc.append(cd)
  if bc is None or Ls<bc[0]:bs=bc=cd
  r=SF(wt,wy,tj,c,pm)
  if r and r[0]is not None and(br is None or r[0]<br[0]):br=(r[0],1,tj,r[1],j,())
  for m in R(j+2,W-2):
   if wt[-1]-wt[m]<4:continue
   sc.append((s3(pe,pe2,j,m),j,m));scw.append((s3(pw,pw2,j,m),j,m))
 for Ls0,_,tj,_,j,_ in jc:
  if Ls0>1.8*bp and abs(j-bs[4])>5:continue
  for w in RW:
   r=F2(wt,wy,tj,w,c)
   if not r:continue
   a1,a2,Lr=r
   if bs is None or Lr<bs[0]:bs=(Lr,0,tj,a2-a1,j,(a1,a2,w))
 def ms(sy,cc,fam,lst):
  out=[];bt=None
  for _,j,m in O(lst)[:40]:
   tj=(wt[j-1]+wt[j])/2;L1=A(sy[:j]);Lp=A(sy[j:m]);L3=A(sy[m:]);Ls=L(sy,[L1]*j+[Lp]*(m-j)+[L3]*(W-m),cc);cd=(Ls,fam,tj,Lp-L1,j,(L1,Lp,L3,m));out.append(cd)
   if bt is None or Ls<bt[0]:bt=cd
  return bt,out
 bsp,sec=ms(Ev,ce,2,sc);bw,_=ms(wy,c,3,scw);qst=max(1,N(tt)//600);tq=tt[::qst];yq=yy[::qst]
 def ps(cd,fam):
  if cd is None:return 0
  Ls,_,tj,eff,j,par=cd;e0=(1/max(j,1)+1/max(W-j,1))**.5*2;s=sw*e0;se2=sg*e0
  if fam>=2:
   L1,Lp,L3,m=par
   if wt[m-1]-wt[j]>32:return 0
   if(L3-L1)>.65*eff:return 0
   pq=Q(wy[:j],.65);pk=Q(wy[j:m],.85);rq=Q(wy[m:],.6)
   bj=B(tq,wt[j]);pr=yq[:bj];sr=yq[bj:B(tq,wt[m-1]+E)]
   if N(sr)>=2 and Q(sr,.85)-(Q(pr,.95)if pr else 0)<.2:return 0
   if rq-pq>.4*(pk-pq):return 0
   return 1
  if eff<max(.15,3*s):return 0
  sp=wt[-1]-wt[j];ab=(j,B(wt,wt[j]+sp/3),B(wt,wt[j]+2*sp/3),W);th=[Q(Ev[ab[i]:ab[i+1]],.65)if ab[i+1]>ab[i]else None for i in R(3)];wj=wy[:j];pq=Q(Ev[:j],.65);eq=Q(Ev[j:],.65)-pq;eqw=Q(wy[j:],.65)-Q(wj,.65)
  if eqw<(max(.1,2.5*se2)if fam==0 else max(.07,2*se2)):return 0
  if fam==0:
   if Q(wy[j:],.2)-Q(wj,.2)<.45*eqw:return 0
   if any(v is None for v in th):return 0
   if min(th)<pq+max(.06,.5*eq):return 0
  else:
   g2=wy[B(wt,wt[j]+2*sp/3):]
   if not g2 or Q(g2,.2)-Q(wj,.2)<.45*eqw or Q(g2,.35)-Q(wj,.35)<.5*eqw:return 0
   if th[2]is None or th[1]is None:return 0
  return 1
 ps_=ps(bs,0);pr_=ps(br,1)
 if not ps_ and bc is not None and bc is not bs and ps(bc,0):bs=bc;ps_=1
 pe_=ps(bsp,2)
 if not pe_:
  for cd in O(sec):
   if ps(cd,2):bsp=cd;pe_=1;break
 pw_=ps(bw,3);pk=pe_ or pw_
 if pw_ and not pe_:bsp=bw
 spe=bsp[0]if pk else 9e9;env=0;jj=br or bs or bsp
 if jj is not None:
  j=jj[4];sp4=(wt[-1]-wt[j])/4;qb=[j]+[B(wt,wt[j]+a*sp4)for a in(1,2,3)]+[W];qs=[Q(Ev[qb[a]:qb[a+1]],.5)if qb[a+1]>qb[a]else None for a in R(4)]
  if all(v is not None for v in qs):env=(qs[3]-qs[0]>.2)and(qs[3]-qs[2]>max(.08,2*sg))
 se_=L(Ev,[A(Ev[:bs[4]])]*bs[4]+[A(Ev[bs[4]:])]*(W-bs[4]),ce)if bs else 9e9;re=((SF(wt,Ev,br[2],ce)or(9e9,))[0]or 9e9)if br else 9e9;s2e=min(se_,min([r[2]for w in RW if(r:=F2(wt,Ev,bs[2],w,ce))],default=9e9))if bs else se_;lab=None;ch=None
 if pk and spe<re:lab=Z[2];ch=bsp
 elif ps_ and pr_:
  if(env and re<se_-.03)or(re<s2e*.88 and br[3]>=.5):lab=Z[0];ch=br
  else:lab=Z[1];ch=bs
 elif ps_:
  if env and br is not None and br[3]>=.15:lab=Z[0];ch=br
  else:lab=Z[1];ch=bs
 elif pr_:lab=Z[0];ch=br
 elif pk:lab=Z[2];ch=bsp
 if lab is None:return None,None,0
 Ls,_,tj,eff,j,par=ch;return lab,RF(tt,yy,lab,tj,par+(bp,),sw,j,(wt,wy,wd),qk),eff
def TS(tt,yy,ats):
 n=N(tt)
 if n<8:return
 _wt,_wy,_=BS(tt,yy);sp=max(G(_wy),.02);gaps=[tt[gi]for gi in R(1,n)if tt[gi]-tt[gi-1]>4.5]
 for s in R(min(30,n-6),1,-1):
  pt,py=tt[:n-s],yy[:n-s];T2,Y2=tt[n-s:],yy[n-s:];rc=py[B(pt,T2[0]-45):]
  if N(rc)<6:rc=py
  if N(rc)>800:rc=rc[::N(rc)//800]
  Lp=Q(rc,.4);tm=M(Y2)
  if min(Y2)<Lp+max(.12,2*sp):continue
  ft=T2[0];ba=B(ats,ft);lpa=ats[ba-1]if ba>0 else ft;ms=ats[-1]-(lpa+ft)/2
  eh=max((v for t,v in zip(_wt,_wy)if t<ft),default=Lp)
  if eh>=tm-max(.06,sp):continue
  if ms>=7:continue
  ge=gaps[gi]if(gi:=B(gaps,ft+E)-1)>=0 and gaps[gi]>=ft-8 else None
  if ge is not None:
   sg=yy[B(tt,ge):B(tt,ft+2+E)]
   if sg and sg[0]>Lp+.2 and(sg[-1]<sg[0]-.08 or M(sg[-2:])<sg[0]-.15):continue
  return s
 return
ND={"label":Z[4],"onset_time":None}
def classify(ts,vs):
 if not ts:return ND
 y,ats,ti=PP(ts,vs)
 if N(ats)<15 or ats[-1]-ats[0]<14:return ND
 tt=[ts[i]for i in ti];yy=[y[i]for i in ti];s=TS(tt,yy,ats)
 if s is not None:
  n=N(tt)
  if n-s>=13:
   l2,o2,e2=DC(tt[:n-s],yy[:n-s],1)
   if l2==Z[2]and e2<.5*(M(yy[n-s:])-M(yy[:n-s])):l2=None
   if l2:
    if l2==Z[0]:o2=RO(tt,yy,o2)
    return{"label":l2,"onset_time":round(min(max(o2,ts[0]),ts[-1]),4)}
  return ND
 lab,on,_=DC(tt,yy);return{"label":lab or Z[3],"onset_time":round(min(max(on,ts[0]),ts[-1]),4)if lab else None}
if __name__=="__main__":
 DI=os.environ.get("MAKEFUN_INPUT_DIR","/input");DO=os.environ.get("MAKEFUN_OUTPUT_DIR","/output");os.makedirs(DO,exist_ok=True)
 for f in os.listdir(DI):
  if f[-3:]==".in":
   d=json.load(open(DI+"/"+f))
   try:r=classify(d["timestamps"],d["values"])
   except Exception:r=ND
   json.dump(r,open(DO+"/"+f[:-3]+".out","w"))
