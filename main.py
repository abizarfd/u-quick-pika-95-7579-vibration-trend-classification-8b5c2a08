import os,json,math
from statistics import median as m
I,O=os.getenv('MAKEFUN_INPUT_DIR','/input'),os.getenv('MAKEFUN_OUTPUT_DIR','/output')
for f in os.listdir(I):
 if f[-3:]!='.in':continue
 t,v=json.load(open(I+'/'+f)).values()
 y=list(map(math.log,v));s=sorted(y)
 g,j=max((s[i+1]-s[i],i)for i in range(len(s)-1))
 h=(s[j]+s[j+1])*.5 if g>.35 else-9e9
 p=[x for x in zip(t,y)if x[1]>h]
 L='insufficient_data';o=None
 if len(p)>14 and p[-1][0]-p[0][0]>=14:
  T,Y=map(list,zip(*p));n=len(Y);Y=[m(Y[max(0,i-1):i+2])for i in range(n)]
  b=m(Y[:n//4]);K=max(Y)-b;u=n
  def W(j,h):
   while j and Y[j-1]>h:j-=1
   return(T[j-1]+T[j])/2 if j else T[0]
  while u and Y[u-1]>b+.3:u-=1
  if 1<n-u<6 and u and 2*T[-1]-T[u-1]-T[u]<14:pass
  elif K>.3 and Y[-1]-b<.55*K and len(a:=[i for i in range(n)if Y[i]>b+K/2])>2 and T[a[-1]]-T[a[0]]>=2:L='spike_recovery';o=W(a[0],b+K/4)
  else:
   M=sum(Y)/n;s=sum(Y[:6])-6*M;D=c=0
   for i in range(6,n-6):
    if T[i-1]-T[0]>=10 and T[-1]-T[i]>=14 and abs(s)>D:D,c=abs(s),i
    s+=Y[i]-M
   if c and(dc:=m(Y[c:])-m(Y[:c]))>=.12:
    q=max(3,n//8)
    if m(Y[-q:])-m(Y[c:c+q])>.25:L='sustained_rise';o=W(c,m(Y[:c])+dc/16)
    else:L='step_stable';o=(T[c-1]+T[c])/2
   else:L='no_change'
 json.dump({'label':L,'onset_time':o},open(O+'/%sout'%f[:-2],'w'))
