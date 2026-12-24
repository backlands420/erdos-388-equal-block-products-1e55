# Brute force for Erdos #388: every block [a..a+k-1], a >= 1, k >= 4, product <= B; report equal pairs.
import sys
from collections import defaultdict
B=int(sys.argv[1]); d=defaultdict(list); k=4
while True:
    a=1; P=1
    for i in range(k): P*=a+i
    if P>B: break
    while P<=B:
        d[P].append((a,a+k-1,k)); P=P*(a+k)//a; a+=1
    k+=1
out=[]
for P,L in d.items():
    for i in range(len(L)):
        for j in range(i+1,len(L)):
            (a1,e1,k1),(a2,e2,k2)=sorted([L[i],L[j]],key=lambda t:-t[2])
            dis=(e1<a2) or (e2<a1)
            out.append("%s [%d..%d] (k=%d) = [%d..%d] (k=%d) = %d"%("DISJOINT" if dis else "overlap",a1,e1,k1,a2,e2,k2,P))
print("\n".join(sorted(out)))
