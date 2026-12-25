# i(G)^2 = #{(A,B) in Ind(GxK2): G[A^B] bipartite}; also FKG identity P(u<->v in A\B) = c(u0,v0)-c(u0,v1)
import random,itertools
random.seed(1)
def run(V,E):
    adj=[0]*V
    for u,v in E: adj[u]|=1<<v;adj[v]|=1<<u
    nb=[0]*(1<<V)
    for m in range(1,1<<V): l=(m&-m).bit_length()-1;nb[m]=nb[m&(m-1)]|adj[l]
    iG=sum(1 for m in range(1<<V) if not nb[m]&m)
    tot=bip=0
    C=[[0]*V for _ in range(V)];c00=[[0]*V for _ in range(V)];c01=[[0]*V for _ in range(V)];o=[0]*V
    for A in range(1<<V):
        free=((1<<V)-1)&~nb[A];B=free
        while True:
            tot+=1;W=A^B;col={};ok=True
            D=A&~B
            for s in range(V):
                if A>>s&1:
                    o[s]+=1
                    for t in range(V): c00[s][t]+=A>>t&1;c01[s][t]+=B>>t&1
                if W>>s&1 and s not in col:
                    col[s]=0;st=[s];comp=[s]
                    while st:
                        x=st.pop()
                        for y in range(V):
                            if adj[x]>>y&1 and W>>y&1:
                                if y not in col: col[y]=1-col[x];st.append(y);comp.append(y)
                                elif col[y]==col[x]: ok=False
                    if D>>s&1:
                        for a in comp:
                            for b in comp: C[a][b]+=1
            bip+=ok
            if B==0: break
            B=(B-1)&free
    idc=all(C[u][v]==c00[u][v]-c01[u][v] for u in range(V) for v in range(V))
    return iG*iG==bip,idc
R=[]
for _ in range(25):
    V=random.randint(3,7);E=[e for e in itertools.combinations(range(V),2) if random.random()<.45]
    R.append(run(V,E))
print("random graphs",all(a and b for a,b in R))
T=[(3*i+j,3*((i+1)%3)+j) for i in range(3) for j in range(3)]+[(3*i+j,3*i+(j+1)%3) for i in range(3) for j in range(3)]
print("3x3 torus",run(9,T))
