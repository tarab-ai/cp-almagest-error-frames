# Independent recompute of note 327 Held 1/4 (own code; IAU2006 precession instead of Lieske)
import numpy as np, sys
import os; D=os.path.join(os.path.dirname(os.path.abspath(__file__)),'data')+'/'
def rows(fn):
    L=[l.rstrip('\n') for l in open(fn,encoding='utf8',errors='replace') if not l.startswith('#') and l.strip()]
    h=L[0].split('\t'); return h,[l.split('\t') for l in L[3:]]
def sex(s):
    s=s.strip(); sg=-1 if s.startswith('-') else 1; p=s.lstrip('+-').split(':'); return sg*(float(p[0])+float(p[1])/60)
h,R=rows(D+'ptolema.tsv'); ix={k:i for i,k in enumerate(h)}
hh,H=rows(D+'hip_v7.tsv'); hip={}
for c in H:
    try: hip[int(c[0])]=[float(x) for x in c[1:5]]
    except ValueError: pass
lonc=[];latc=[];fl=[];A=[]
for c in R:
    hp=c[ix['HIP']].strip()
    if not hp or int(hp) not in hip: continue
    lonc.append(sex(c[ix['Elon']])); latc.append(sex(c[ix['Elat']])); fl.append(int(c[ix['I']]) if c[ix['I']].strip() else 9); A.append(hip[int(hp)])
lonc=np.array(lonc);latc=np.array(latc);fl=np.array(fl);A=np.array(A)
print('entries with HIP in file',len(lonc))
AS=np.pi/180/3600
def rx(a): c,s=np.cos(a),np.sin(a); return np.array([[1,0,0],[0,c,s],[0,-s,c]])
def rz(a): c,s=np.cos(a),np.sin(a); return np.array([[c,s,0],[-s,c,0],[0,0,1]])
YEAR=-128.0; t=(YEAR-2000)/100
# IAU 2006 (Capitaine et al. 2003) P03 angles
e0=84381.406
psiA=(5038.481507*t-1.0790069*t**2-0.00114045*t**3+0.000132851*t**4)*AS
omA=(e0-0.025754*t+0.0512623*t**2-0.00772503*t**3)*AS
chiA=(10.556403*t-2.3814292*t**2-0.00121197*t**3+0.000170663*t**4)*AS
epsA=(e0-46.836769*t-0.0001831*t**2+0.00200340*t**3)*AS
P=rz(chiA)@rx(-omA)@rz(-psiA)@rx(e0*AS)   # J2000 equatorial -> mean equator of date
ra,de,pa,pd=np.radians(A[:,0]),np.radians(A[:,1]),A[:,2],A[:,3]
r=np.stack([np.cos(de)*np.cos(ra),np.cos(de)*np.sin(ra),np.sin(de)],1)
ea=np.stack([-np.sin(ra),np.cos(ra),0*ra],1); ed=np.stack([-np.sin(de)*np.cos(ra),-np.sin(de)*np.sin(ra),np.cos(de)],1)
dt=YEAR-1991.25; k=np.radians(1/3.6e6)
v=r+dt*k*(pa[:,None]*ea+pd[:,None]*ed); v/=np.linalg.norm(v,axis=1)[:,None]
vt=v@P.T     # equatorial of date
E=rx(epsA)   # eq -> ecl of date
ve=vt@E.T
lt=np.degrees(np.arctan2(ve[:,1],ve[:,0]))%360; bt=np.degrees(np.arcsin(ve[:,2]))
alt=np.degrees(np.arctan2(vt[:,1],vt[:,0]))%360; det=np.degrees(np.arcsin(vt[:,2]))
def catvec(eps):
    l=np.radians(lonc-(2+40/60)); b=np.radians(latc)
    x=np.stack([np.cos(b)*np.cos(l),np.cos(b)*np.sin(l),np.sin(b)],1); return x@rx(eps)  # ecl->eq (row vec times R = R^T applied)
def unit(x): return x/np.linalg.norm(x,axis=1)[:,None]
pq=np.array([0,0,1.]); pe=rx(epsA)[2]
Eq=unit(np.cross(pq,vt)); Nq=np.cross(vt,Eq); Ee=unit(np.cross(pe,vt)); Ne=np.cross(vt,Ee)
d=catvec(epsA)-vt; dot=lambda a,b: np.degrees(np.einsum('ij,ij->i',a,b))
el,eb,eA,eD=dot(d,Ee),dot(d,Ne),dot(d,Eq),dot(d,Nq)
m=(fl<=2)&(abs(el-np.median(el))<1.5)&(abs(eb-np.median(eb))<1.5); idx=np.where(m)[0]
print('used',len(idx),'obliquity',np.degrees(epsA))
def X(a): a=np.radians(a); return np.stack([np.ones_like(a),np.cos(a),np.sin(a)],1)
def rss(y,Xm): c=np.linalg.lstsq(Xm,y,rcond=None)[0]; return ((y-Xm@c)**2).sum()
RE=lambda j: rss(el[j],X(lt[j]))+rss(eb[j],X(lt[j]))
RQ=lambda j: rss(eA[j],X(alt[j]))+rss(eD[j],X(alt[j]))
tot=(el[idx]**2+eb[idx]**2).sum(); print('total %.2f ecl %.2f eq %.2f diff %+.2f'%(tot,RE(idx),RQ(idx),RE(idx)-RQ(idx)))
rng=np.random.default_rng(1); bs=np.array([(lambda j:RE(j)-RQ(j))(rng.choice(idx,idx.size)) for _ in range(2000)])
print('boot sd %.2f same-sign %.3f'%(bs.std(),np.mean(bs<0)))
for nm,mm in (('|b|<30',m&(abs(bt)<30)),('|b|>=30',m&(abs(bt)>=30))):
    j=np.where(mm)[0]; b2=np.array([(lambda q:RE(q)-RQ(q))(rng.choice(j,j.size)) for _ in range(1000)])
    print(nm,len(j),'ecl %.2f eq %.2f diff %+.2f sd %.2f'%(RE(j),RQ(j),RE(j)-RQ(j),b2.std()))
for nm,e in (("Ptolemy 23:51:20",np.radians(23+51/60+20/3600)),("23:40",np.radians(23+40/60))):
    dd=catvec(e)-vt; print(nm,'eq resid %.2f'%(rss(dot(dd,Eq)[idx],X(alt[idx]))+rss(dot(dd,Nq)[idx],X(alt[idx]))))
mad=lambda x: np.median(abs(x-np.median(x)))
print('median abs dev: lon %.3f lat %.3f ra %.3f dec %.3f ratio %.3f dec/0.088 %.2f'%(mad(el[idx]),mad(eb[idx]),mad(eA[idx]),mad(eD[idx]),mad(eA[idx])/mad(eD[idx]),mad(eD[idx])/0.088))
ceta=np.einsum('ij,ij->i',Ne,Nq); seta=np.einsum('ij,ij->i',Ne,Eq); s2=2*seta*ceta; c2=ceta**2-seta**2
p=(el-np.median(el[idx]))*(eb-np.median(eb[idx]))
def sl(j): return np.linalg.lstsq(np.stack([s2[j],c2[j]],1),p[j],rcond=None)[0][0]
bs=np.array([sl(rng.choice(idx,idx.size)) for _ in range(2000)])
va=0.130**2; tv=np.var(eA[idx])+np.var(eD[idx]); exp=((tv-va)-va)/2
print('ecl product sin2eta coef %+.4f se %.4f ; expected if dec sd 0.130: %+.4f ; %.1f se'%(sl(idx),bs.std(),exp,(exp-sl(idx))/bs.std()))
