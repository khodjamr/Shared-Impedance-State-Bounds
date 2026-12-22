"""Reduce Salmi et al.'s published 11-port network and embedded patterns. See README."""
from readmodel import *
import json
from pathlib import Path
HERE=Path(__file__).resolve().parent
SECTORS=((40,80,150,60),(40,80,240,60))
def build():
    S,E,m=getmodel()
    E0=E; ref=gram(E,0,180,0,360); acc=np.eye(11)-S.conj().T@S
    assert np.max(abs(S-S.T))<1e-12 and eigvalsh(acc-ref)[0]>0
    cal=np.sqrt(2*m[:,0]/ref.diagonal().real)
    Z,D,_=current_basis(S,ref,5)
    print("source checks: max network Pacc discrepancy (W), relative full-sphere P_rad shortfall range:",
          abs(acc.diagonal().real/2-m[:,1]).max(),min(1-1/cal**2),max(1-1/cal**2))
    print("Z resistance eigmin:",eigvalsh((Z+Z.conj().T)/2)[0])
    Q=10**8
    def pack(M):
        return [np.rint(a*Q).astype('int64').tolist() for a in (M.real,M.imag)]
    out=dict(scale=Q,Z=pack((Z+Z.T)/2),sectors_theta0_theta1_phi0_phispan=SECTORS)
    for kind in ('native','header_scaled','four_degree'):
        E=E0*cal[None,None,None,:] if kind=='header_scaled' else E0
        Bs=[gram(E,*v,h=4,rule="trap") if kind=='four_degree' else gram(E,*v) for v in SECTORS]
        out[kind]=[]
        for j,B in enumerate(Bs):
            _,_,C=current_basis(S,B,5);C=(C+C.conj().T)/2
            out[kind].append(pack(C))
            r=[[30,30,70,30,70,30,30,70,30,30],[-100,-100,30,30,30,30,30,30,-100,-100]][j]
            a,d=waves(S,r,5)
            print(kind,"AB"[j],"witness by independent power-wave solve",powers(B,a,d)[0])
        print(kind, "sector matrices constructed")
    return out
if __name__=='__main__':
    ob=build()
    (HERE/'reduced_model.json').write_text(json.dumps(ob,indent=1)+'\n')
