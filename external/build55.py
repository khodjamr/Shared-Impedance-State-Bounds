from physical55 import *
import json
SPEC55=[(1,112,140),(0,8,48),(0,104,120),(1,48,64)]
def pack(M):return [np.rint(x*1e8).astype('int64').tolist() for x in (M.real,M.imag)]
def build():
    S,E,raw=source();Z,D,f=current(S,grams(E,*SPEC55[0]))
    print('55-port array, reduced resistance min, D trace:',eigvalsh((Z+Z.conj().T)/2)[0],D.trace().real)
    ob={'scale':10**8,'Z':pack((Z+Z.T)/2)}
    words=[[250]*5,[-20]*5,[250,-100,250,250,-100],[-20,-20,-100,-100,-100]]
    for h in (1,2):
        L=[];out=[]
        for spec,word in zip(SPEC55,words):
            b=grams(E,*spec,step=h);C=current(S,b)[2];L.append(pack((C+C.conj().T)/2))
            a,d=af(S,np.array([word]));out.append((a[0].conj()@b@a[0]).real/d[0])
        ob[str(h)]=L;print('step',h,'witness power fractions (power-wave solve):',out)
    return ob
if __name__=='__main__':
    (here.parent/'array55_model.json').write_text(json.dumps(build(),indent=1)+'\n')
