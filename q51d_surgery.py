"""A finite check for the degree-30 pole and star surgery. This script assumes the two input words."""
if not __debug__:raise RuntimeError("Enable assertions")
from functools import lru_cache
from itertools import product
ws=["AQDPQPDQWQDPQPDQWQDPQPAPQPDQWQDPQPDQTWDWDWDWDQWQDWDWDWDWDWDWDWDWDWDW","AQDPQPDQWQDPQPDQWQDPQPAPQPDQWQDPQPDQDWDWDWDWDWDWDWDQWQDWDWDWDWDWDWTW"]
def ends(w):
 E=[]
 # outgoing exterior gap negative at A22, positive at A0 (before D2)
 # types + increasing from special value into edge, - decreasing.
 z=1
 for i,x in enumerate(w):
  if x=='D':
   z=-z
  elif x=='A':E.append((i,'N' if z>0 else 'H'))
  elif x=='T':
   E.extend((i,c)for c in ('NHN' if z>0 else 'HNH'))
  elif x=='Q':
   assert z==1
   E.append((i,'h' if w[i-1]=='P'else 'L'))
  elif x=='P':
   E.extend((i,c) for c in ('nl'if z>0 else 'ln'))
   z=-z
  elif x=='W':
   if w[i-1]=='Q':E.append((i,'h'))
   elif z>0:E.append((i,'H'))
   else:E.append((i,'N'))
 return E

def matching(w):
 E=ends(w)
 @lru_cache(None)
 def enum(i,j):
  if i==j:return [()]
  y=[]
  for k in range(i+1,j,2):
   if E[i][1]!=E[k][1].swapcase():continue
   for a,b in product(enum(i+1,k),enum(k+1,j)):
    y.append(((i,k),)+a+b)
  return y
 M=enum(0,len(E))
 print('match',len(M))
 for s in M[:1]:
  print([(E[i][0],E[j][0])for i,j in s])

 assert len(M)==1
 pairing={}
 for i,j in M[0]:pairing[i]=j;pairing[j]=i
 return E,pairing

def split(word):
 E,M=matching(word)
 a=word.rindex('QWQ')
 assert [E[M[i]][0] for i,(k,c) in enumerate(E) if a<=k<=a+2]==[23,22,21]
 marks=[]
 for i,(k,c) in enumerate(E):
  if k>=36:continue
  m=E[M[i]][0]
  marks.append(M[i] if m<36 else ('arm' if m in [a,a+1,a+2] else 'outer'))
 seq=[]
 for i,(k,c) in enumerate(E):
  if k<36 or k in [a,a+2]:continue
  if k==a+1:seq.append(('H','arm'))
  else:
   assert E[M[i]][0]<36
   seq.append((c,M[i]))
 short=word[:a]+'W'+word[a+3:]
 assert short[36::2].count('T')==1 and short[36::2].count('D')==14 and short[37::2]=='W'*15
 def slots(j):
  out=[];sg=1
  for m in range(15):
   if m==j:
    out.extend([(36+2*m,k)for k in range(3)])
   else:sg*=-1
   out.append((37+2*m,None))
  return out
 j=(short.index('T')-36)//2
 poses={}
 for k in range(15):
  colors=[];z=1
  for i in range(15):
   if i==k:colors.extend('NHN' if z==1 else 'HNH')
   else:z*=-1
   colors.append('H' if z>0 else 'N')
  assert ''.join(colors)==''.join(c for c,m in seq)
  assert len(seq)==18
  x=next(i for i,(_,m)in enumerate(seq)if m=='arm')
  poses[k]=slots(k)[x]
 assert poses[j]==(a,None)
 return marks,seq,poses

A,B=map(split,ws)
assert A==B
print('Unchanged attachments in boundary order',A[1])
print('Star, left to right slots numbered 0,1,2',list(reversed(A[2].items())))
assert [A[2][j]for j in (8,7,6,5,4)]==[(51,None),(50,0),(48,1),(46,2),(45,None)]
print('PASS 14 crossings and exact matching of terminal split graphs.')
