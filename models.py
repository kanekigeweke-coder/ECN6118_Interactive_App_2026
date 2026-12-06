import numpy as np
from scipy.optimize import root

class Model:
    def __init__(self,tp,gamma=.3):
        self.tp=tp; self.a=.33; self.b=.96; self.psi=1.; self.gamma=gamma if tp=='TP8' else 0.
        self.capital=tp in ('TP5','TP7'); self.q0=(1. if tp=='TP5' else .04) if self.capital else .5 if tp=='TP6' else (.05 if tp=='TP8' and gamma>.1 else .1)
    def parameters(self,p): return (p,.04) if self.tp=='TP5' else (1.,p)
    def locus(self,k,p):
        Z,r=self.parameters(p); return (1+r)/r*self.a*Z*k**(self.a-1)
    def f(self,k,q): return q**self.gamma*k**self.a
    def r(self,k,q): return self.a*q**self.gamma*k**(self.a-1)
    def steady(self,q):
        if self.capital:
            Z,r=self.parameters(q); return ((1+r)*self.a*Z/r)**(1/(1-self.a)),1.
        if self.tp=='TP6': return ((1-self.a)/(q+1-self.b))**(1/self.a),1.
        k=(self.b*self.a*q**self.gamma/(1-self.b))**(1/(1-self.a)); return k,self.f(k,q)-q
    def simulate(self,q1,start,end,H=180):
        H=max(H,900) if self.capital else H
        q=np.full(H+1,self.q0); q[start:end if end is not None else H+1]=q1
        x0,y0=self.steady(self.q0); xf,yf=self.steady(q[-1]); a,b=self.a,self.b
        if min(y0,yf)<=0: raise ValueError('Équilibre non admissible.')
        def paths(z):
            x=np.r_[x0,np.exp(z),xf]
            if self.capital or self.tp=='TP6':
                y=1+np.diff(x)*self.psi; return x[1:],y
            y=x[:-1]+self.f(x[:-1],q[:-1])-q[:-1]-x[1:]; return x[:-1],y
        def residual(z):
            x,y=paths(z)
            if self.capital:
                Z,r=self.parameters(q[:H-1]); return y[1:]-(1+r)*(y[:-1]-self.a*Z*x[:-1]**(self.a-1))
            if self.tp=="TP6": return y[:-1]-(1-a)*x[:-1]**(-a)+q[:H-1]-b*y[1:]
            return y[1:]-b*y[:-1]*(1+self.r(x[1:],q[1:H]))
        sol=root(residual,np.log(np.linspace(x0,xf,H+1)[1:-1]),tol=1e-10, options={"band":(1,1)})
        x,y=paths(sol.x); err=np.max(abs(residual(sol.x)))
        if err>1e-8 or min(y)<=0 or not np.isfinite(err): raise ValueError('Transition non admissible ou convergence numérique insuffisante.')
        return dict(x=x,y=y,q=q[:H],initial=(x0,y0),final=(xf,yf),error=err,start=start,end=end)
