import numpy as np, droop as d, json, time
D, z = d.optimal_point(); m = d.monod_params(D, z); P0 = D * z[0]
Ts = np.logspace(-3, 0, 10); Dmax = 20.0
rows = []
zg = None
for T in Ts:
    t0 = time.time()
    od, t, Z = d.orbit_stats(T, Dmax, D)
    om = d.monod_orbit_stats(T, Dmax, D, m)
    rows.append(dict(T=T,
        droop_mu_rel=od['mu_pp']/D, monod_mu_rel=om['mu_pp']/D,
        droop_x_rel=od['x_pp']/od['x_mean'], monod_x_rel=om['x_pp']/om['x_mean'],
        droop_q_rel=od['q_pp']/od['q_mean'], droop_S_mean=od['S_mean'], monod_S_mean=om['S_mean'],
        droop_pen=1-od['prod']/P0, monod_pen=1-om['prod']/P0, err=max(od['err'],om['err'])))
    print('T=%.4f  mu%% D=%.3f M=%.1f | pen%% D=%.3f M=%.3f | err %.1e | %.0fs'%(T,100*rows[-1]['droop_mu_rel'],100*rows[-1]['monod_mu_rel'],100*rows[-1]['droop_pen'],100*rows[-1]['monod_pen'],rows[-1]['err'],time.time()-t0), flush=True)
json.dump(rows, open('sweep.json','w'), indent=1, default=float)
