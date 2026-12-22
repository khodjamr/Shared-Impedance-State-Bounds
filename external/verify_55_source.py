"""Interval reconstruction of the five-element benchmark from the published decimal samples.
Running this file also performs the 11-port primary-source checks (import below).
"""
from verify_source import iv,adj,infnorm,Fscale,field_tick,sw,deg
from verify_55 import *
from build55 import SPEC55
from physical55 import here,ports
import hashlib
manifest=json.loads((here/'source_manifest.json').read_text())
hdrs=[manifest['pattern_headers'][str(i)].splitlines() for i in ports]
coord=lambda h:tuple(h[j].strip() for j in (12,15,18))
assert all(coord(h)==coord(hdrs[0]) and Fraction(h[23])==Fraction(1,2) and Fraction(h[24])==5_000_000_000 and h[28].strip()=='721 361' for h in hdrs)
assert '# GHz S MA R 50' in manifest['network_header']
arr=(here/'S_at_5_GHz.txt').read_text().split()
assert len(arr)==6051 and Fraction(arr[0])==5
def single(i,j):
    p=1+2*(55*(i-1)+j-1);m=iv.mpf(arr[p]);t=deg*iv.mpf(arr[p+1])
    return iv.mpc(m*iv.cos(t),m*iv.sin(t))
U=iv.zeros(10,6)
for i in range(5):U[i,0]=1/iv.sqrt(5);U[5+i,1+i]=1
S=U.T*iv.matrix([[single(i,j) for j in ports] for i in ports])*U
I=iv.eye(6);A=I-S;trial=A**-1
mid=iv.matrix([[iv.mpc(z.real.mid,z.imag.mid) for z in row] for row in trial.tolist()])
rho=infnorm(I-A*mid);assert rho<iv.mpf('1e-32') and infnorm(mid)<20
assert rho*infnorm(mid)/(1-rho)<iv.mpf('1e-29')
pad=iv.mpf(['-1e-29','1e-29'])
X=iv.matrix([[iv.mpc(z.real+pad,z.imag+pad) for z in r] for r in mid.tolist()])
T=iv.sqrt(50)*X
def check(M,r,i):
    hi=0
    for j in range(6):
        for k in range(6):
            for part,intval in ((M[j,k].real,r[j,k]),(M[j,k].imag,i[j,k])):
                gap=abs(part-iv.mpf(int(intval))/Q);assert gap.b<iv.mpf('1e-8');hi=max(hi,float(gap.b))
    return hi
def pos6(r,s):
    for k in range(1,7):
        a,b=bareiss([[(r[i,j],s[i,j]) for j in range(k)] for i in range(k)])
        assert a>0 and b==0
print('55-port reduced Z: max component discrepancy',check(100*X-50*I,zr55,zi55),flush=True)
pos6(zr55-(Q*101//100)*np.eye(6,dtype=object),np.zeros_like(zr55));assert np.trace(DD)<324*Q
raw=[(here/f'source_port_{p}.txt').read_text().splitlines() for p in ports]
assert all(len(r)==9050 for r in raw)
for k,((side,t0,t1),g) in enumerate(zip(SPEC55,ob['1'])):
    phi0=[0,156][side];M=iv.zeros(10,10)
    for it,th in enumerate(range(t0,t1+1)):
        er,ei=np.empty((50,10),dtype=object),np.empty((50,10),dtype=object)
        for ip in range(25):
            for j,col in enumerate(raw):
                ph,t,a,b,c,d=col[(side*25+ip)*181+th].split()
                assert Fraction(ph)==phi0+ip and Fraction(t)==th
                er[2*ip,j],ei[2*ip,j],er[2*ip+1,j],ei[2*ip+1,j]=map(field_tick,(a,b,c,d))
        w=np.repeat([sw(ip,25) for ip in range(25)],2)[:,None]
        G=er.T@(w*er)+ei.T@(w*ei);H=er.T@(w*ei)-ei.T@(w*er)
        c=sw(it,t1-t0+1)*iv.sin(deg*th)*(deg/3)**2/(377*Fscale**2)
        for j in range(10):
            for l in range(10):M[j,l]+=iv.mpc(c*int(G[j,l]),c*int(H[j,l]))
    r,s=map(objs,g);h=check(adj(T)*U.T*M*U*T,r,s);pos6(r,s);pos6(DD-r,-s)
    print('55-port sector','ABCD'[k],': max component discrepancy',h,flush=True)
# 6 sqrt(2) 1e-8 < 1e-7; use eps=1e-7, tr(Dhat)<324, so sqrt(tr)<18.
assert Fraction(1,10**7)*(2+Fraction(18,5))<Fraction(6,10**7)
print('CERTIFIED: all five-element bounds and witnesses transfer to the source decimals (1-degree quadrature of native 0.5-degree data); error < 0.0000006 in power fraction.',flush=True)
