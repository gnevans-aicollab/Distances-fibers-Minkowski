"""High precision values for the asymptotic and the boosted midpoint, lambda=1.
mpmath takes the elliptic parameter m=k^2. The correction is an optional numerical check.
"""
import csv
from pathlib import Path
import mpmath as mp

def evaluate(t):
    def x(r):
        return (4*mp.ellipe(1-r)-2*r*mp.ellipk(1-r))/mp.sqrt(2*r)
    r=mp.findroot(lambda u:x(u)-t,(mp.mpf(4)/t**2,mp.mpf(8)/t**2))
    f=mp.sqrt(4-2*r)*mp.ellipk(1-r)
    approx=mp.log(2*t*t)
    correction=(1-approx)/(t**4)
    b=mp.sqrt((1-r)/r)
    integrals=[mp.quad(lambda u:(1+2*(b*mp.sin(u))**2)**j/mp.sqrt(1+(b*mp.sin(u))**2),
                       [0,1/b,mp.pi/2]) for j in [0,1]]
    assert abs(mp.sqrt(2)*integrals[1]-t) < mp.mpf('1e-45')
    assert abs(mp.sqrt(2+4*b*b)*integrals[0]-f) < mp.mpf('1e-45')
    return f,approx,correction,f-approx,f-approx-correction,mp.sqrt(2)*b

def main():
    mp.mp.dps=70
    out=Path(__file__).resolve().parent/'results'
    out.mkdir(exist_ok=True)
    with (out/'asymptotic.csv').open('w',newline='') as file:
        writer=csv.writer(file)
        writer.writerow('T f leading correction residual_leading residual_corrected'.split())
        for t in [3,5,10,20,50,100,1000,10000]:
            f,lead,corr,a,b,_=evaluate(t)
            assert abs(b)<abs(a)
            print(t,mp.nstr(f,15),mp.nstr(a,10),mp.nstr(b,10))
            writer.writerow([t]+[mp.nstr(v,28) for v in [f,lead,corr,a,b]])
    tau,beta=mp.mpf('4.5'),mp.mpf('.35')
    xmax=evaluate(tau)[-1]
    midpoint=xmax*mp.cosh(beta)+tau*mp.sinh(beta)/2
    print('T=4.5, beta=0.35, rest xmax, boosted positive arc midpoint x',
          mp.nstr(xmax,14),mp.nstr(midpoint,14))
    assert midpoint>mp.mpf('2.6')
if __name__=='__main__': main()
