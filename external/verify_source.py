"""Bridge the integer certificate to the authors' actual decimal CST exports.
Checks pinned Git blobs; encloses reduction of the native two-polarization samples
using exact decimal field products, positive composite Simpson quadrature and
outward-rounded interval trigonometry. Requires numpy and mpmath.
"""
from verify_certificate import *
from mpmath import iv
import hashlib
iv.dps=45
dat=HERE/'source11'; unit=iv.mpf(1); deg=iv.pi/180
def git_sha(b):return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
manifest=json.loads((HERE/'source_blob_manifest.json').read_text())
assert len(manifest)==12
for v in manifest:
    p=dat/Path(v['path']).name;b=p.read_bytes()
    assert len(b)==v['size'] and git_sha(b)==v['sha']
print('All twelve supplied files match the upstream Git blobs.',flush=True)
def adj(m):return iv.matrix([[iv.mpc(m[j,i].real,-m[j,i].imag) for j in range(m.rows)] for i in range(m.cols)])
def infnorm(m):return max(sum(abs(m[i,j]).b for j in range(m.cols)) for i in range(m.rows))
def enclose_native_z():
    p=dat/'MWS-run-0001.s11p';lines=p.read_text().splitlines();head=[l for l in lines if l.startswith('#')]
    assert any(v.lower().split()==['#','ghz','s','ma','r','50'] for v in head)
    rows=' '.join(l for l in lines if l and not l.startswith(('!','#'))).split()
    groups=[rows[i:i+243] for i in range(0,len(rows),243)]
    g,=[s for s in groups if Fraction(s[0])==5];assert len(g)==243
    def s(i,j):
        p=1+2*(11*i+j);mag,ang=iv.mpf(g[p]),deg*iv.mpf(g[p+1])
        return iv.mpc(mag*iv.cos(ang),mag*iv.sin(ang))
    I=iv.eye(11);A=I-iv.matrix([[s(i,j) for j in range(11)] for i in range(11)])
    trial=A**-1
    # Neumann residual check validates the inverse independently of the interval LU routine.
    mid=iv.matrix([[iv.mpc(z.real.mid,z.imag.mid) for z in row] for row in trial.tolist()])
    rr=infnorm(I-A*mid); assert rr<iv.mpf('1e-32') and infnorm(mid)<20
    err=rr*infnorm(mid)/(1-rr); assert err<iv.mpf('1e-29')
    pad=iv.mpf(['-1e-29','1e-29'])
    X=iv.matrix([[iv.mpc(z.real+pad,z.imag+pad) for z in row] for row in mid.tolist()])
    return 100*X-50*I,iv.sqrt(50)*X
def check_components(M,r,i):
    tol=iv.mpf('1e-8')
    high=0
    for j in range(11):
        for k in range(11):
            z=M[j,k]
            for v,a in ((z.real,r[j,k]),(z.imag,i[j,k])):
                err=abs(v-iv.mpf(int(a))/Q)
                assert err.b<tol
                high=max(high,float(err.b))
    return high
def pos(M,N):
    for k in range(1,12):
        f,g=bareiss([[(M[i,j],N[i,j]) for j in range(k)] for i in range(k)])
        assert f>0 and g==0
Z,T=enclose_native_z()
print('Z maximum component discrepancy (ohms):',check_components(Z,zr,zi))
pos(zr-(Q*101//100)*np.eye(11,dtype=object),np.zeros_like(zr))
assert np.trace(D)<Q*289
samples=[]
for port in range(1,12):
    with (dat/f'farfield_source_(f=5)_[{port}].ffs').open() as f:
        header=[next(f) for _ in range(31)]; table=f.readlines()
    assert len(table)==181*91 and Fraction(header[23])==Fraction(1,2) and Fraction(header[24])==5_000_000_000
    if port==1:ref_header=[header[j].strip() for j in (12,15,18)]
    assert ref_header==[header[j].strip() for j in (12,15,18)]
    samples.append(table)
Fscale=10**24
def field_tick(t):
    k=Fraction(t)*Fscale;assert k.denominator==1;return k.numerator
def sw(k,n):return 1 if k in (0,n-1) else (4 if k%2 else 2)
def sector(phi0):
    M=iv.zeros(11,11)
    for it,theta in enumerate(range(40,81,2)):
        er,ei=np.zeros((62,11),dtype=object),np.zeros((62,11),dtype=object)
        for ip,phi in enumerate(range(phi0,phi0+61,2)):
            ix=phi//2*91+theta//2
            for j,tab in enumerate(samples):
                ph,th,a,b,c,d=tab[ix].split()
                assert Fraction(ph)==phi and Fraction(th)==theta
                er[2*ip,j],ei[2*ip,j],er[2*ip+1,j],ei[2*ip+1,j]=map(field_tick,(a,b,c,d))
        w=np.repeat([sw(k,31) for k in range(31)],2)[:,None]
        G=er.T@(w*er)+ei.T@(w*ei);H=er.T@(w*ei)-ei.T@(w*er)
        # The only nonrational weights are sin(theta) and the radian conversion.
        c=sw(it,21)*iv.sin(deg*theta)*(2*deg/3)**2/(377*Fscale**2)
        for j in range(11):
            for k in range(11):
                M[j,k]+=iv.mpc(c*int(G[j,k]),c*int(H[j,k]))
    return adj(T)*M*T
for tag,ph,(r,i) in zip('AB',(150,240),[tuple(map(objs,x)) for x in O['native']]):
    print('Sector',tag,'maximum component discrepancy (ohms):',check_components(sector(ph),r,i),flush=True)
    pos(r,i);pos(D-r,-i)
# Spectral error of Z, D, or B no larger than 11 sqrt(2) 10^-8 < 2e-7.
# D_true>I; Dhat<289I; loaded principal block >5I (native or quantized).
# |h_true(u)-hhat(uhat)| <= 2eps + 17eps/5, cf. proof in REPORT.md.
assert Fraction(2,10**7)*(2+Fraction(17,5))<Fraction(11,10**7)
print('CERTIFIED: all native nine-row power bounds and fully loaded power ratios transfer to the source decimals within 0.0000011 in power fraction.',flush=True)
