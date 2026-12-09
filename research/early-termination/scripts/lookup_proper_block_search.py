"""Exact modular checks for proper block subsets of additive prime cyclic groups.

Run this file directly from any working directory. Requires NumPy.
The deterministic suite uses 400 candidate families and retains those with
|F1+...+Fm| > p/2. It sums over ordered tuples, using exact multiplicities
when compressing each pair of equal-block slots to an incidence vector.
It checks finite examples only and does not prove a universal rank theorem.
"""
from collections import defaultdict
from itertools import product,combinations_with_replacement
import numpy as np
import random,json
def rank_mod(cols,p,N):
 bases={}
 for col in cols:
  a=[int(v)%p for v in col]
  for j in sorted(bases):
   if a[j]:
    fac=a[j]
    a=[(v-fac*u)%p for v,u in zip(a,bases[j])]
  lead=next((j for j,v in enumerate(a) if v),None)
  if lead is not None:
   inv=pow(a[lead],-1,p)
   bases[lead]=[(v*inv)%p for v in a]
 return len(bases)

def block_case(Fs,p,include_r=True):
 m=len(Fs);N=sum(map(len,Fs));A=sum((list(F) for F in Fs),[]);w=2*m
 density={0}
 for F in Fs:density={(x+a)%p for x in density for a in F}
 if len(density)*2<=p:return None
 blocks=[]
 for F in Fs:
  B=[]
  for i,j in combinations_with_replacement(range(len(F)),2):
   u=[0]*len(F);u[i]+=1;u[j]+=1
   B.append((u,(F[i]+F[j])%p,1 if i==j else 2))
  blocks.append(B)
 D=[]
 for choices in product(*blocks):
  u=sum((x[0] for x in choices),[])
  g=sum(x[1] for x in choices)%p
  weight=1
  for x in choices:weight*=x[2]
  D.append((np.array(u,dtype=np.int64),g,weight))
 fibers=defaultdict(list)
 for u,g,weight in D:fibers[g].append((u,weight))
 if len(fibers)!=p:raise AssertionError('density did not imply universal')
 def moms(records):
  c=0;s=np.zeros(N,dtype=np.int64);M=np.zeros((N,N),dtype=np.int64)
  for u,mu in records:c+=mu;s+=mu*u;M+=mu*np.outer(u,u)
  return c%p,s%p,M%p
 moments={g:moms(R) for g,R in fibers.items()}
 pinrecords=defaultdict(list)
 if include_r:
  for u,g,mu in D:
   for k,t in enumerate(u):pinrecords[g,k,int(t)].append((u,mu))
  pinmoments={key:moms(R) for key,R in pinrecords.items()}
 H=np.zeros((N,N),dtype=np.int64)
 for j,Aj in enumerate(A):
  H[:,j]=-fibers[((w+1)*Aj)%p][0][0]
  H[j,j]+=w+1
 initial=rank_mod(H.T,p,N)
 bins=defaultdict(lambda:np.zeros((N,N),dtype=np.int64))
 means=defaultdict(lambda:np.zeros(N,dtype=np.int64))
 for j,Aj in enumerate(A):
  for u,g,mu in D:
   target=(g+Aj)%p;s=u.copy();s[j]+=1
   c,v,V=moments[target]
   B=(mu*(V-np.outer(v,s)-np.outer(s,v)+c*np.outer(s,s)))%p
   bins[('all',)]+=B
   bins[('j',j)]+=B
   mean=(mu*(v-c*s))%p
   means[('j',j)]+=mean
   for k,t in enumerate(u):
    bins[('u',k,int(t))]+=B
    bins[('ju',j,k,int(t))]+=B
    means[('ju',j,k,int(t))]+=mean
   if include_r:
    for k in range(N):
     for vt in [0,1,2]:
      if (target,k,vt) not in pinmoments:continue
      c,v,V=pinmoments[target,k,vt]
      R=(mu*(V-np.outer(v,s)-np.outer(s,v)+c*np.outer(s,s)))%p
      bins[('r',k,vt-int(s[k]))]+=R
      bins[('v',k,vt)]+=R
 cols=[];without_r=[]
 for key,B in bins.items():
  cols.extend(B.T)
  if key[0] not in ['r','v']:without_r.extend(B.T)
 rg=rank_mod(cols,p,N);rgu=rank_mod(without_r,p,N)
 rank_all=rank_mod(list(H.T)+cols,p,N)
 return {'p':p,'m':m,'Fs':Fs,'N':N,'composition_records':len(D),'ordered_tuples':sum(x[2] for x in D),'density_size':len(density),'initial_rank':initial,'mean_rank':rank_mod(means.values(),p,N),'gram_no_r_rank':rgu,'gram_rank':rg,'combined_rank':rank_all,'target_rank':N-1}

if __name__=='__main__':
 rng=random.Random(2732026);total=0;stress=0;weak_fail=0
 for p,m,sizes,trials in [(5,2,[2,3,4],100),(7,3,[2,3],100),(11,2,[3,4],50),(11,3,[2,3],50),(13,2,[3,4],50),(13,3,[2,3],50)]:
  for t in range(trials):
   Fs=[sorted(rng.sample(range(p),rng.choice(sizes))) for _ in range(m)]
   r=block_case(Fs,p,include_r=True)
   if r is None:continue
   total+=1;stress+=(r['initial_rank']<r['target_rank']);weak_fail+=(r['gram_no_r_rank']<r['target_rank'])
   if r['combined_rank']<r['target_rank']:
    print('COUNTEREXAMPLE',json.dumps(r),flush=True);raise SystemExit
   if total%25==0:print(json.dumps({'tested':total,'initial_incomplete':stress,'gram_without_r_incomplete':weak_fail,'latest':r}),flush=True)
 print('FINAL',json.dumps({'tested':total,'initial_incomplete':stress,'gram_without_r_incomplete':weak_fail}),flush=True)
