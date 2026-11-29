import json,math,os
from bisect import*
I=os.getenv("MAKEFUN_INPUT_DIR","/input")
O=os.getenv("MAKEFUN_OUTPUT_DIR","/output")
def Q(a,q):
 s=sorted(a)
 return s[min(len(s)-1,int(q*len(s)))]if s else 0.
def B(t,y):
 b=[];c=[];i=0;n=len(t)
 while i<n:
  j=i;v=[];k=int(t[i]/.5)
  while j<n and int(t[j]/.5)==k:v.append(y[j]);j+=1
  b.append(Q([t[x]for x in range(i,j)],.5));c.append(Q(v,.7));i=j
 return b,c
def S(b,y,h,q=.65):
 m=len(b);r=[0.]*m;w=[];a=0;z=0
 for k in range(m):
  while z<m and b[z]<=b[k]+h:insort(w,y[z]);z+=1
  while a<m and b[a]<b[k]-h:del w[bisect_left(w,y[a])];a+=1
  r[k]=Q(w,q)if w else y[k]
 return r
def F(b,y):
 m=len(b)
 A=[0.]*(m+1);C=[0.]*(m+1);T=[0.]*(m+1);U=[0.]*(m+1);V=[0.]*(m+1)
 for i in range(m):
  A[i+1]=A[i]+y[i];C[i+1]=C[i]+y[i]*y[i];T[i+1]=T[i]+b[i];U[i+1]=U[i]+b[i]*b[i];V[i+1]=V[i]+b[i]*y[i]
 f=C[m]-A[m]*A[m]/m
 if f<1e-12:return None
 z=None
 for o in range(6,m-5):
  if b[o-1]-b[0]<10 or b[-1]-b[o]<7:continue
  n1,n2=o,m-o
  e1=C[o]-A[o]*A[o]/n1;u0=b[o]
  su=T[m]-T[o]-n2*u0
  su2=U[m]-U[o]-2*u0*(T[m]-T[o])+n2*u0*u0
  suy=V[m]-V[o]-u0*(A[m]-A[o])
  syy=C[m]-C[o];sm=A[m]-A[o]
  den=n2*su2-su*su
  if den<=1e-12:e2=syy-sm*sm/n2;ev=sm/n2;aa,bb=ev,0.
  else:bb=(n2*suy-su*sm)/den;aa=(sm-bb*su)/n2;e2=syy-aa*sm-bb*suy;ev=aa+bb*(b[-1]-u0)
  imp=(f-(e1+e2))/f
  if z is None or imp>z[0]:z=(imp,o,A[o]/n1,ev,aa,bb)
 return z
def L(a):
 if not a:return 0.
 d={}
 for x in a:d.setdefault(int(x/.1),[]).append(x)
 return Q(max(d.values(),key=len),.5)
def T(b,y):
 l=S(b,y,10.,.5);r=list(y);m=len(b);k=0
 while k<m:
  if y[k]-l[k]>.3:
   s=k
   while k<m and y[k]-l[k]>.3:k+=1
   e=k-1
   if b[e]-b[s]<=4.:
    a=[y[x]for x in range(e+1,m)if b[x]<=b[e]+5.]
    if a and Q(a,.5)<l[e]+.15:
     for x in range(s,e+1):r[x]=l[x]
  else:k+=1
 return r
def D(t,y,f=0):
 n=len(t);b,c=B(t,y);w=S(b,T(b,c),2.5);v=S(b,c,1.5);m=len(b);p=t[-1]-t[0]
 h=Q([w[k]for k in range(m)if b[k]>=t[-1]-.15*p],.5)
 d=L([v[k]for k in range(m)if b[k]<=t[0]+.25*p])
 e=None;k=0
 while k<m:
  if v[k]>d+.3:
   s=k
   while k<m and v[k]>d+.3:k+=1
   j=k-1
   if b[j]-b[s]>=2. and max(v[s:j+1])>=d+.45:
    raw=[y[i]for i in range(n)if b[s]-.5<=t[i]<=b[j]+.5 and y[i]>d+.2]
    hi=[t[i]for i in range(n)if b[s]-.5<=t[i]<=b[j]+.5 and y[i]>d+.35]
    af=[v[x]for x in range(j+1,m)if b[x]>=b[j]+3.]
    pk=sorted(v[s:j+1]);pk=pk[int(.75*(len(pk)-1))];pe=max(v[s:j+1])
    if len(raw)>=3 and hi and hi[-1]-hi[0]>=1.5 and len(af)>=4 and b[-1]-b[j]>=8. and Q(af,.5)-d<.3*(pk-d):
     if e is None or pe>e[0]:e=(pe,s)
  else:k+=1
 if e is not None:return "spike_recovery",b[e[1]]
 r=[math.exp(x)for x in w]
 z=F(b,r)
 if z is not None:
  imp,o,pre,ev,av,bs=z
  mp=max(r[o:])
  ga=.5*(math.log(ev/pre)+(h-math.log(pre)))
  if imp>.25 and ga>.19 and math.log(mp/ev)<.35 and not(f and pre<.2):
   pn=sum(1 for x in t if x<b[o])
   if pn>=6 and b[o]-t[0]>=10 and n-pn>=7 and t[-1]-b[o]>=14:
    on=b[o]
    if bs>0 and bs*(t[-1]-b[o])>.5*(ev-pre):
     co=(pre-av)/bs
     if -6.<=co<=0.:on=b[o]+co
    t0=b[o];t1=t[-1];pp=t1-t0
    ha=sorted(w[k]for k in range(m)if t0<=b[k]<=t0+.5*pp)
    if not ha or ha[int(.75*(len(ha)-1))]-math.log(pre)<.1:return "insufficient_data",None
    st=Q([w[k]for k in range(m)if t0+2.<=b[k]<=t0+5.]or[w[k]for k in range(m)if t0<=b[k]<=t0+5.]or[h],.5)
    if h-st>.22:
     th=math.log(pre)+.05
     j=max(i for i in range(m)if b[i]<=on)
     while j>0 and w[j-1]>th and b[o]-b[j-1]<=6.:j-=1
     return "sustained_rise",b[j]
    return "step_stable",on
   return "insufficient_data",None
 return "no_change",None
def R(t,y):
 b,c=B(t,y);w=S(b,T(b,c),2.5);p=t[-1]-t[0]
 g=L([w[k]for k in range(len(b))if b[k]<=t[0]+.25*p])
 i=len(t)-1;run=[]
 while i>=0 and y[i]>g+.4:run.append(i);i-=1
 run.reverse()
 if 2<=len(run)<=5:
  f=t[run[0]];pv=t[run[0]-1]if run[0]>0 else t[0]
  if t[-1]-.5*(pv+f)<7:return True
 return False
def K(t,v):
 y=[math.log(x)for x in v];n=len(t)
 s=sorted(y);gi=0;gg=0.
 for i in range(n-1):
  g=s[i+1]-s[i]
  if g>gg:gg,gi=g,i
 if gg>=.79 and 2<=gi+1<=.6*n:a=[i for i in range(n)if y[i]>s[gi]];sp=1
 else:a=list(range(n));sp=0
 ta=[t[i]for i in a];ya=[y[i]for i in a]
 if len(ta)<15 or ta[-1]-ta[0]<14 or(not sp and gg>=.79 and n-gi-1<15):
  l,on=D(t,y)
  if l in("sustained_rise","step_stable","spike_recovery"):return l,on
  return "insufficient_data",None
 l,on=D(ta,ya)
 if l=="no_change":
  l2,o2=D(t,y,1)
  if l2=="step_stable":return l2,o2
  if R(ta,ya):return "insufficient_data",None
 return l,on
J=os.path.join
def main():
 os.makedirs(O,exist_ok=True)
 for nm in sorted(os.listdir(I)):
  if not nm.endswith(".in"):continue
  d=json.load(open(J(I,nm)))
  l,on=K(d["timestamps"],d["values"])
  open(J(O,nm[:-3]+".out"),"w").write(json.dumps({"label":l,"onset_time":on})+"\n")
if __name__=="__main__":main()
