"""Numerical checks via uniform Clark masses, plus symbolic identities."""
import numpy as np
import sympy as sy
from scipy.optimize import brentq

def symbolic():
    z,k,d=sy.symbols('z k d', real=True)
    v=sy.sqrt(1-d*d)
    R=(1-k)/(1+k)
    den=1+(1+R)*d*z+R*z*z
    B=(z*z+(1+R)*d*z+R)/den
    t=k/v*(1+R)*(z+d*(1+z*z)/2)/den
    x=(z+1/z)/2
    J=(x+d)**2+k*k*(1-x*x)
    for err in [z*sy.diff(B,z)/(2*B)-k*(1+d*x)/J,
                t*t/B-1+(1-k**2/v**2)*(x+d)**2/J]:
        assert sy.cancel(err)==0
    values={d:sy.Rational(1,19), k:sy.Rational(18,19)}
    B,t=B.subs(values),t.subs(values)
    for s,scale in [(1,sy.Rational(10,9)),(-1,1)]:
        H=(1+B+s*2*t/sy.sqrt(sy.Rational(9,10)))/(1-B)
        assert sy.cancel(H-scale*(1+s*z)/(1-s*z))==0
    print('Four symbolic cell identities passed')


def matrix_tests():
    for n in range(2,129):
        j=np.arange(n)
        h=np.fft.fft(1/np.tan(np.pi*(j-.5)/n))/n
        assert abs(h[0])<1e-12
        assert np.max(abs(h[1:]+1j*np.exp(-1j*np.pi*j[1:]/n)))<1e-12
    print('Half-step grid multipliers checked at 127 orders')


def check(n,expected):
    # Solve for all phase nodes from a lifted single-factor phase.
    alpha=8/15
    def phase(x):
        return n*x-2*np.angle(1+alpha*np.exp(1j*x))
    nodes=[brentq(lambda x:phase(x)-2*np.pi*j,-.01,2*np.pi,
                  xtol=1e-15,rtol=1e-15) for j in range(n)]
    psi=2*np.pi*(np.arange(32768)+.419)/32768
    z=np.exp(1j*psi)
    H=sum((q+z)/(q-z) for q in np.exp(1j*np.array(nodes)))/n
    C=(H-1)/(H+1)
    k=18/19+5/n**2
    d=1/19
    D=(1+k)+2*d*C+(1-k)*C*C
    t=k/np.sqrt(1-d*d)*(2*C+d*(1+C*C))/D
    s=1j*np.sqrt(1-k*k/(1-d*d))*(C*C+2*d*C+1)/D
    assert np.max(abs(abs(t)**2+abs(s)**2-1))<1e-12
    assert np.max(abs(np.real(t*np.conj(s))))<1e-12
    impulse=np.fft.fft(t)/len(t)
    energy=abs(impulse[n])**2
    assert abs(energy-expected)<2e-12
    freqs=np.fft.fftfreq(len(t),1/len(t))
    tau=(np.fft.ifft(impulse*freqs*len(t))/t).real/n
    assert abs(tau.mean()-1)<1e-10
    assert min(tau)>.9 and max(tau)<1.1
    print(n,'slot %.10f'%energy,'sampled delay %.6f %.6f'%(min(tau),max(tau)))


if __name__=='__main__':
    symbolic()
    matrix_tests()
    check(128,.491007187915)
    check(160,.489720486247)
