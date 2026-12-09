"""Exact first-moment checks via cyclic convolution over F_p.

Run this file directly from any working directory. Requires NumPy.
Input-count pins condition the incidence count in BOTH ordered slots of a
block; they are stronger than pinning only one ordered slot. The default
suite tests Fi=C_p minus {0} at several one-slot resonance parameters.
No universal theorem is inferred from these checks.
"""
from itertools import product
import numpy as np
import json

def conv(a,b,p):
 assert p*(p-1)**2 < 2**62, "increase arithmetic width for this modulus"
 out=np.zeros_like(b)
 for j,c in enumerate(a):
  if c:out+=int(c)*np.roll(b,j,axis=0)
 return out%p

def block_moments(F,p,pin=None):
 n=len(F);P=np.zeros(p,dtype=np.int64);M=np.zeros((p,n),dtype=np.int64)
 for a in range(n):
  for b in range(n):
   if pin is not None and int(a==pin[0])+int(b==pin[0])!=pin[1]:continue
   g=(F[a]+F[b])%p;P[g]+=1;M[g,a]+=1;M[g,b]+=1
 return P%p,M%p

def global_moments(Fs,p,pin=None):
 blocks=[block_moments(F,p,(pin[1],pin[2]) if pin is not None and pin[0]==i else None) for i,F in enumerate(Fs)]
 ident=np.zeros(p,dtype=np.int64);ident[0]=1
 P=ident.copy()
 for B,M in blocks:P=conv(B,P,p)
 N=sum(map(len,Fs));M=np.zeros((p,N),dtype=np.int64);offset=0
 for i,(B,Mi) in enumerate(blocks):
  Q=ident.copy()
  for j,(Bj,Mj) in enumerate(blocks):
   if i!=j:Q=conv(Bj,Q,p)
  M[:,offset:offset+len(Fs[i])]=conv(Q,Mi,p);offset+=len(Fs[i])
 return P,M

class Basis:
 def __init__(self,p,N):self.p=p;self.N=N;self.b={}
 def add(self,col):
  a=[int(v)%self.p for v in col]
  for j in sorted(self.b):
   if a[j]:
    fac=a[j];a=[(v-fac*u)%self.p for v,u in zip(a,self.b[j])]
  lead=next((j for j,v in enumerate(a) if v),None)
  if lead is not None:
   inv=pow(a[lead],-1,self.p);self.b[lead]=[(v*inv)%self.p for v in a]
 def rank(self):return len(self.b)

def check(Fs,p):
 N=sum(map(len,Fs));A=sum((list(F) for F in Fs),[]);Y0,Y1=global_moments(Fs,p);basis=Basis(p,N)
 pins=[None]+[(i,k,t) for i,F in enumerate(Fs) for k in range(len(F)) for t in range(3)]
 used=0
 for pin in pins:
  X0,X1=global_moments(Fs,p,pin);c={};means={}
  for a in set(A):
   V0=np.roll(Y0,-a);V1=np.roll(Y1,-a,axis=0)
   c[a]=int(X0@V0)%p
   means[a]=(X0@V1-V0@X1)%p
  for j,a in enumerate(A):
   r=means[a].copy();r[j]-=c[a]
   assert sum(int(r[k])*A[k] for k in range(N))%p==0
   basis.add(r)
  used+=1
  if basis.rank()==N-1:break
 return {'p':p,'m':len(Fs),'sizes':list(map(len,Fs)),'N':N,'mean_rank':basis.rank(),'target_rank':N-1,'pin_families_needed':used,'last_pin':pin}

if __name__=='__main__':
 for p,m in [(7,2),(11,3),(19,5),(23,6),(31,8)]:
  print(json.dumps(check([list(range(1,p))]*m,p)),flush=True)
