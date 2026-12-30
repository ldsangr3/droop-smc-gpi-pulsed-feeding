import numpy as np, droop as d
D, z = d.optimal_point(); x, q, S = z; p = d.P; I = d.I_OPT
A = d.jac(0, z, D, I); B = np.array([-x, 0.0, p['Sin'] - S])
dmdq = p['mumax'] * d.muI(I) * p['KQ'] / q**2
drdS = p['rho'] * p['Ks'] / (S + p['Ks'])**2
m = d.monod_params(D, z)
Am = d.jac_monod(0, [x, S], D, m); Bm = np.array([-x, m['Sin'] - S])
dgdS = m['mum'] * m['K'] / (S + m['K'])**2
def G(A, B, C, w):
    return np.array([C @ np.linalg.solve(1j*wi*np.eye(len(B)) - A, B) for wi in w])
w = np.logspace(-2, 4, 600)            # rad/day
out = dict(w=w,
  Gx=G(A,B,np.array([1,0,0.]),w), Gq=G(A,B,np.array([0,1,0.]),w), GS=G(A,B,np.array([0,0,1.]),w),
  Gmu=G(A,B,np.array([0,dmdq,0.]),w), Gmu_monod=G(Am,Bm,np.array([0,dgdS]),w))
np.savez('linear.npz', **out)
print('A eig Droop', np.round(np.linalg.eigvals(A),4), ' Monod', np.round(np.linalg.eigvals(Am),4))
print('dmu/dq=%.4f  drho/dS=%.3f  dmu/dS(Monod)=%.3f'%(dmdq,drdS,dgdS))
ratio = np.abs(out['Gmu_monod'])/np.abs(out['Gmu'])
for wi in [0.1,1,6.28,62.8,628]:
    i=np.argmin(abs(w-wi)); print('w=%7.2f rad/d  |Gmu Droop|=%.3e  |Gmu Monod|=%.3e  buffer=%.1f'%(w[i],abs(out['Gmu'][i]),abs(out['Gmu_monod'][i]),ratio[i]))
# high-frequency slopes (dB/dec) between 1e3 and 1e4
for k in ['Gx','GS','Gq','Gmu','Gmu_monod']:
    g=np.abs(out[k]); i1=np.argmin(abs(w-3e3)); i2=np.argmin(abs(w-1e4))
    print(k,'slope %.1f dB/dec'%(20*np.log10(g[i2]/g[i1])/np.log10(w[i2]/w[i1])))
# relative degree check: CB, CAB
for name,C in [('x',[1,0,0]),('q',[0,1,0]),('S',[0,0,1])]:
    C=np.array(C,float); print('rel.deg', name, 'CB=%.3g'%(C@B), 'CAB=%.3g'%(C@A@B))
