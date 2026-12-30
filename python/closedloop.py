"""Sampled sliding-mode (invariance) control: sigma = x - x*, D = Dmax if sigma>0 else 0,
decided every tau days and held (zero-order hold). Plant integrated with RK4, h <= tau/10."""
import numpy as np, droop as d, json, sys
D0, z0 = d.optimal_point(); xs = z0[0]; p = d.P; I = d.I_OPT
def f(z, D):
    x, q, S = z; m = d.mu(q, I); r = d.rho(S)
    return np.array([m*x - D*x, r - m*q, D*(p['Sin']-S) - r*x])
def run(Dmax, tau, days=4.0, settle=1.5):
    n_sub = max(10, int(np.ceil(tau/1e-4))); h = tau/n_sub
    z = z0.copy(); N = int(days/tau); Ds = np.empty(N); X = np.empty(N)
    for k in range(N):
        D = Dmax if z[0] > xs else 0.0
        for _ in range(n_sub):
            k1=f(z,D); k2=f(z+h/2*k1,D); k3=f(z+h/2*k2,D); k4=f(z+h*k3,D); z=z+h/6*(k1+2*k2+2*k3+k4)
        Ds[k]=D; X[k]=z[0]
    i0 = int(settle/tau); Dw = Ds[i0:]; on = (Dw>0).astype(int)
    rises = np.sum(np.diff(on)==1); span = len(Dw)*tau
    return dict(Dmax=Dmax, tau=tau, f_pulse=rises/span, Dbar=Dw.mean(),
                f_pred=Dw.mean()/(Dmax*tau), x_pp=np.ptp(X[i0:]), x_mean=X[i0:].mean())
if __name__ == '__main__':
    res=[]
    for tau in [0.0005, 0.001, 0.002]:
        for k in [1,2,5,10,25,50]:
            r = run(k*p['mumax'], tau); res.append(r)
            print('tau=%.4f Dmax=%3d mumax  f=%7.2f  pred=%7.2f  Dbar=%.4f  x_pp/x*=%.4f'%(tau,k,r['f_pulse'],r['f_pred'],r['Dbar'],r['x_pp']/xs), flush=True)
    json.dump(res, open('closedloop.json','w'), indent=1, default=float)
