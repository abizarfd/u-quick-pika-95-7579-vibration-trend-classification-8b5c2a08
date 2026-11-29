import os,json
from math import log
from statistics import median as m
I=os.getenv('MAKEFUN_INPUT_DIR','/input');O=os.getenv('MAKEFUN_OUTPUT_DIR','/output')
for f in os.listdir(I):
 if not f.endswith('.in'):continue
 d=json.load(open(I+'/'+f));t=d['timestamps'];v=d['values']
 y=[log(x) for x in v];s=sorted(y);g=0;j=0
 for i in range(len(s)-1):
  e=s[i+1]-s[i]
  if e>g:g,j=e,i
 h=(s[j]+s[j+1])/2 if g>.35 else-9e9
 p=[(a,b) for a,b in zip(t,y) if b>h]
 L='insufficient_data';o=None
 if len(p)>=15:
  T,Y=map(list,zip(*p))
  if T[-1]-T[0]>=14:
   n=len(Y);Y=[m(Y[max(0,i-1):i+2]) for i in range(n)]
   b,E=m(Y[:n//4]),m(Y[3*n//4:]);K=max(Y)-b
   def W(j,h):
    while j>0 and Y[j-1]>h:j-=1
    return (T[j-1]+T[j])/2 if j else T[0]
   r=0
   while r<n and Y[~r]>b+.3:r+=1
   u=n-r
   if 2<=r<=5 and u and T[-1]-(T[u-1]+T[u])/2<7 and T[u]-T[u-1]<10:pass
   elif K>.3 and E-b<.55*K and len(a:=[i for i,x in enumerate(Y) if x>b+.5*K])>=3 and T[a[-1]]-T[a[0]]>=2:L='spike_recovery';o=W(Y.index(max(Y)),b+.25*K)
   else:
    P=[0.];Q=[0.]
    for x in Y:P.append(P[-1]+x);Q.append(Q[-1]+x*x)
    B=(9e9,0,0,0)
    for c in range(6,n-6):
     if T[c-1]-T[0]<10 or T[-1]-T[c]<14:continue
     z=P[c]/c;w=n-c;h2=(P[n]-P[c])/w;e=Q[c]-c*z*z+Q[n]-Q[c]-w*h2*h2
     if e<B[0]:B=(e,c,z,h2-z)
    if B[3]>=.12:
     _,c,z,dc=B;qq=max(3,n//8)
     if m(Y[-qq:])-m(Y[c:c+qq])>.25:L='sustained_rise';o=W(c,z+.06*dc)
     else:L='step_stable';o=(T[c-1]+T[c])/2
    else:L='no_change'
 json.dump({'label':L,'onset_time':o},open(O+'/'+f[:-2]+'out','w'))
