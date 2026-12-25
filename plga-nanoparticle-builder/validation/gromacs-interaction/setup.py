import sys, re
poly, out = sys.argv[1], sys.argv[2]
def rd(p):
    L=open(p).read().split('\n')
    n=int(L[1]); atoms=L[2:2+n]; box=L[2+n]
    return atoms, box
pa,_ = rd(f'../{poly}.acpype/{poly}_GMX.gro')
da,_ = rd('../drug.acpype/drug_GMX.gro')
def xyz(l): return [float(l[20:28]),float(l[28:36]),float(l[36:44])]
pc=[sum(xyz(l)[k] for l in pa)/len(pa) for k in range(3)]
# centre polymer at origin-ish, find its extent
rad=max(max(abs(xyz(l)[k]-pc[k]) for k in range(3)) for l in pa)
shift=[-pc[k]+3.0 for k in range(3)]
def mv(l,s):
    v=xyz(l)
    return l[:20]+''.join('%8.3f'%(v[k]+s[k]) for k in range(3))
P=[mv(l,shift) for l in pa]
dc=[sum(xyz(l)[k] for l in da)/len(da) for k in range(3)]
dshift=[3.0+rad+0.45-dc[0], 3.0-dc[1], 3.0-dc[2]]
D=[mv(l,dshift) for l in da]
# renumber
all_=[]
for i,l in enumerate(P+D):
    all_.append(l[:15]+'%5d'%((i+1)%100000)+l[20:])
open(out,'w').write('drug + polymer vacuum\n%5d\n'%len(all_)+'\n'.join(all_)+'\n   6.00000   6.00000   6.00000\n')
print(f'{poly}: polymer {len(pa)} + drug {len(da)} = {len(all_)} atoms, polymer radius {rad:.2f} nm')
