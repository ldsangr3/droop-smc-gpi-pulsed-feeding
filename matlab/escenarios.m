function escenarios(nombres)
%ESCENARIOS  Corre los escenarios del paper con Benattia_2014_Sliding.slx y guarda cada uno.
%
%   escenarios                      corre todos los escenarios de la tabla
%   escenarios('A1')                solo el Escenario A con D_max = mu_max
%   escenarios({'A1','A2','A3'})    varios
%
% Cada escenario se guarda en Simulacion/resultados/<nombre>.mat (tiempo, x, x*, D, mu,
% S, q, I_in y los parámetros usados) junto con un resumen <nombre>_resumen.txt con las
% cifras de estado estacionario. Los scripts de figuras (fig_spectra, ...) leen esos
% archivos, así que no hace falta volver a simular para rehacer una figura.
%
% Las variables del modelo (nDmax, f_falla, esc_Sin, tau) se pasan con
% Simulink.SimulationInput: no se tocan las del workspace ni hay que escribirlas a mano.
% Para agregar o cambiar un escenario, edita la tabla de abajo.

%% Tabla de escenarios (D_max = nDmax * mu_max; mu_max = 2 día^-1)
E = struct( ...
  'nombre',      {'A1',  'A2',  'A3',  'A4',  'A10', 'A25', 'A50', 'B'}, ...
  'nDmax',       { 1,     2,     3,     4,     10,    25,    50,    1 }, ...
  'f_falla',     { 1,     1,     1,     1,     1,     1,     1,     0.5 }, ...
  'esc_Sin',     { 0,     0,     0,     0,     0,     0,     0,     1 }, ...
  'tau',         { 1e-3,  1e-3,  1e-3,  1e-3,  1e-3,  1e-3,  1e-3,  1e-3 }, ...
  'descripcion', {'Escenario A, D_max = mu_max', ...
                  'Escenario A, D_max = 2 mu_max', ...
                  'Escenario A, D_max = 3 mu_max', ...
                  'Escenario A, D_max = 4 mu_max', ...
                  'Escenario A, D_max = 10 mu_max', ...
                  'Escenario A, D_max = 25 mu_max', ...
                  'Escenario A, D_max = 50 mu_max', ...
                  'Escenario B: escalones de S_in (días 10, 15, 20) y falla del 50 % (día 10)'});
tSS = [20 30];   % estado estacionario para el resumen (días)

%% Selección
if nargin < 1 || isempty(nombres), nombres = {E.nombre}; end
if ischar(nombres) || isstring(nombres), nombres = cellstr(nombres); end
[ok, idx] = ismember(nombres, {E.nombre});
if ~all(ok)
    error('Escenario desconocido: %s. Disponibles: %s', strjoin(nombres(~ok), ', '), strjoin({E.nombre}, ', '));
end

%% Carpetas y modelo
here   = fileparts(mfilename('fullpath'));
outDir = fullfile(here, 'resultados');
if ~exist(outDir, 'dir'), mkdir(outDir); end
oldDir = cd(here);  restore = onCleanup(@() cd(oldDir));   % el modelo está junto a este archivo
mdl = 'Benattia_2014_Sliding';
load_system(mdl);

%% Simulaciones
for k = idx(:)'
    e = E(k);
    fprintf('\n=== %s: %s ===\n', e.nombre, e.descripcion);
    in = Simulink.SimulationInput(mdl);
    in = in.setVariable('nDmax', e.nDmax);
    in = in.setVariable('f_falla', e.f_falla);
    in = in.setVariable('esc_Sin', e.esc_Sin);
    in = in.setVariable('tau', e.tau);
    in = in.setModelParameter('ReturnWorkspaceOutputs', 'on');
    t0  = tic;
    out = sim(in);
    fprintf('simulado en %.0f s\n', toc(t0));

    r = local_extract(out);
    r.escenario = e;
    r.modelo    = mdl;
    r.fecha     = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm'));
    save(fullfile(outDir, [e.nombre '.mat']), '-struct', 'r');
    txt = local_summary(r, tSS);
    fprintf('%s', txt);
    fid = fopen(fullfile(outDir, [e.nombre '_resumen.txt']), 'w');
    fprintf(fid, '%s: %s (simulado %s)\n%s', e.nombre, e.descripcion, r.fecha, txt);
    fclose(fid);
    fprintf('guardado en %s\n', fullfile(outDir, [e.nombre '.mat']));
end
end

%% ------------------------------------------------------------------ funciones locales
function r = local_extract(out)
% Señales de los scopes (Structure With Time) llevadas a un mismo vector de tiempo.
    X = out.get('X');  D = out.get('D');  S = out.get('S');  Q = out.get('Q');
    t = X.time(:);
    r.t    = t;
    r.x    = single(X.signals(1).values(:));
    r.xref = single(X.signals(2).values(:));
    r.D    = single(local_on(t, D.time, D.signals(1).values, 'previous'));
    r.mu   = single(local_on(t, D.time, D.signals(2).values, 'linear'));
    r.S    = single(local_on(t, S.time, S.signals(1).values, 'linear'));
    r.q    = single(local_on(t, Q.time, Q.signals(1).values, 'linear'));
    try
        I = out.get('Iin');
        r.I = single(local_on(t, I.time, I.signals(1).values, 'linear'));
    catch
        r.I = single(1600*max(0, -cos(2*pi*t)).^2 + 170);   % perfil del modelo
    end
end

function v = local_on(t, ts, vs, method)
% Lleva la señal (ts, vs) al tiempo t; si ya comparten tiempo, no interpola.
    vs = double(vs(:));  ts = ts(:);
    if numel(ts) == numel(t) && max(abs(ts - t)) < 1e-12
        v = vs;
    else
        [ts, iu] = unique(ts, 'last');
        v = interp1(ts, vs(iu), t, method, 'extrap');
    end
end

function txt = local_summary(r, tSS)
% Cifras de estado estacionario (las mismas definiciones que en fig_closedloop_*.m).
    t  = r.t;  x = double(r.x);  D = double(r.D);  mu = double(r.mu);
    S  = double(r.S);  q = double(r.q);  xs = median(double(r.xref(t >= tSS(1))));
    e  = r.escenario;
    ss = t >= tSS(1) & t <= tSS(2);
    on = D(ss) > 0;  nPul = sum(diff(on) == 1);
    Dmax = max(D(ss));                                 % D_max real en la ventana (con falla, la mitad)
    tOn  = mean(on)*diff(tSS)/max(nPul, 1)/e.tau;      % duración media de un pulso, en intervalos tau
    iR = find(x >= 0.98*xs, 1);  if isempty(iR), tR = NaN; else, tR = t(iR); end
    txt = sprintf(['  llega al 98%% de x* el día %.2f\n', ...
                   '  días %g-%g: x medio %.3f (mín %.3f, máx %.3f)\n', ...
                   '  D medio %.4f | mu medio %.4f | D_max %.4g | tau %.4g día\n', ...
                   '  %.1f pulsos/día (uno cada %.2f min), de %.2f intervalos tau | D_medio/(D_max*tau) = %.1f\n', ...
                   '  q medio %.4f | S medio %.5f\n'], ...
                   tR, tSS, mean(x(ss)), min(x(ss)), max(x(ss)), ...
                   mean(D(ss)), mean(mu(ss)), Dmax, e.tau, ...
                   nPul/diff(tSS), 1440*diff(tSS)/max(nPul, 1), tOn, mean(D(ss))/(Dmax*e.tau), ...
                   mean(q(ss)), mean(S(ss)));
end
