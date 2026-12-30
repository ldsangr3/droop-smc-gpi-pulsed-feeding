%% fig_closedloop_xD.m
% Figura "fig:nominal_xD" del manuscrito (sección 5.1.2). Sustituye a Graphics.m.
%   Fig_2a: biomasa x(t) y referencia x*; recuadro: rizado de x durante una hora (día 20).
%   Fig_2b: media móvil de D(t) y tasa de crecimiento mu(t); recuadro: pulsos de D(t).
%
% Uso: correr Benattia_2014_Sliding.slx y luego este script. Lee del workspace las
% variables que guardan los scopes "Scope1" (X: x y x*) y "D" (D: D y mu), en formato
% Structure With Time. No borra ni modifica esas variables.
%   Escenario A (nDmax = 1, f_falla = 1, esc_Sin = 0) -> ../Latex/Figures/Fig_2a.pdf y Fig_2b.pdf
%   Cualquier otro escenario                         -> ./figs_<escenario>/ (no pisa las del paper)
% El escenario se lee de nDmax, f_falla y esc_Sin: no los cambies entre la simulación
% y este script. Imprime en la consola las cifras de estado estacionario para el texto.
% Requiere MATLAB R2019b o posterior.

%% Ajustes
winZoom = 20.5 + [0 1]/24;   % ventana de los recuadros (días): 12:00-13:00 del día 20
winAvg  = 1/24;              % ventana de la media móvil de D (días): 1 hora
tSS     = [20 30];           % intervalo de estado estacionario para las cifras (días)

%% Datos de la simulación
if ~exist('X', 'var') || ~exist('D', 'var') || ~isstruct(X) || ~isstruct(D)
    error('No encuentro X y D en el workspace: corre primero Benattia_2014_Sliding.slx.');
end
tx  = X.time(:);
xv  = X.signals(1).values(:);     % biomasa x(t)
xrv = X.signals(2).values(:);     % referencia x*
tD  = D.time(:);
Dv  = D.signals(1).values(:);     % dilución D(t)
muv = D.signals(2).values(:);     % tasa de crecimiento mu(t)
if tx(1) > 0.5 || tD(1) > 0.5
    error(['Los scopes guardaron solo el final de la simulación (t empieza en %.1f días). ', ...
           'En los scopes "Scope1" y "D": Configuration Properties > Logging > ', ...
           'desmarcar "Limit data points to last".'], max(tx(1), tD(1)));
end
dtD   = median(diff(tD));                          % paso con que guardó el scope
if ~exist('tau', 'var'), tau = 1e-3; end          % intervalo de actuación (Zero-Order Hold)
Dbar  = movmean(Dv, max(1, round(winAvg/dtD)));    % dilución media que "percibe" el cultivo
xstar = median(xrv(tx >= tSS(1)));
Dmax  = max(Dv);

%% Escenario y carpetas de salida
if ~exist('nDmax', 'var'),   nDmax   = 1; end
if ~exist('f_falla', 'var'), f_falla = 1; end
if ~exist('esc_Sin', 'var'), esc_Sin = 0; end
here = fileparts(mfilename('fullpath'));
if nDmax == 1 && f_falla == 1 && esc_Sin == 0
    outDir  = fullfile(here, '..', 'Latex', 'Figures');   % figuras del paper (Escenario A)
    prevDir = here;
else
    outDir  = fullfile(here, sprintf('figs_nDmax%g_falla%g_Sin%g', nDmax, f_falla, esc_Sin));
    prevDir = outDir;
    if ~exist(outDir, 'dir'), mkdir(outDir); end
end

%% Cifras para el texto (estado estacionario)
ssx  = tx >= tSS(1) & tx <= tSS(2);
ssD  = tD >= tSS(1) & tD <= tSS(2);
onD  = Dv(ssD) > 0;
nPul = sum(diff(onD) == 1);
iRch = find(xv >= 0.98*xstar, 1);
if isempty(iRch), tRch = NaN; else, tRch = tx(iRch); end
fprintf('\n--- nDmax = %g, f_falla = %g, esc_Sin = %g ---\n', nDmax, f_falla, esc_Sin);
fprintf('x* = %.2f | x alcanza el 98%% de x* el día %.2f\n', xstar, tRch);
fprintf('Días %g-%g: x medio %.3f (mín %.3f, máx %.3f; rizado %.2f%% de x*)\n', tSS, ...
        mean(xv(ssx)), min(xv(ssx)), max(xv(ssx)), 100*(max(xv(ssx)) - min(xv(ssx)))/xstar);
fprintf('D medio %.4f | mu medio %.4f | D_max %.2f | tau = %.4g día | paso guardado %.4g día\n', ...
        mean(Dv(ssD)), mean(muv(ssD)), Dmax, tau, dtD);
fprintf('%.0f pulsos/día (uno cada %.1f min) | Ec. f = D_medio/(D_max*tau): %.0f pulsos/día\n', ...
        nPul/diff(tSS), 1440*diff(tSS)/nPul, mean(Dv(ssD))/(Dmax*tau));

%% Estilo (coherente con la Fig. 5)
FONT = 'Palatino Linotype';   % tipografía del paper (mathpazo)
FS   = 20;                    % rótulos (en el paper, a 0.49\linewidth, quedan a ~9 pt)
FSs  = 18;                    % marcas, leyenda y recuadros (~8 pt en el paper)
W = 15; H = 11.5;             % tamaño de cada figura (cm)
cX    = [0.13 0.13 0.13];     % biomasa
cRefS = [0.70 0.15 0.12];     % referencia x* = superficie de deslizamiento (rojo #b3261e)
cD    = [0.12 0.37 0.75];     % bomba / dilución (azul #1f5fbf)
cMu   = [0.18 0.49 0.20];     % crecimiento (verde #2e7d32, como en la Fig. 5)
cInk  = [0.13 0.13 0.13];     % texto y ejes
cBox  = [0.50 0.50 0.50];     % marco de la región ampliada y conectores

%% (a) Biomasa y referencia
[fig1, ax1] = local_figure(W, H);
plot(ax1, tx, xrv, '--', 'Color', cRefS, 'LineWidth', 1.3);
plot(ax1, tx, xv,  '-',  'Color', cX,    'LineWidth', 1.6);
xlim(ax1, [0 30]); xticks(ax1, 0:5:30);
ylim(ax1, [0 32]); yticks(ax1, 0:5:30);
xlabel(ax1, 'time  [day]');
ylabel(ax1, 'biomass  \itx\rm  [10^9 \mum^3 L^{-1}]');
text(ax1, 0.5, xstar + 0.5, 'reference \itx\rm^*', 'Color', cRefS, 'VerticalAlignment', 'bottom', ...
     'BackgroundColor', 'w', 'Margin', 1);
iHalf = find(xv >= 0.5*xstar, 1);
if ~isempty(iHalf)
    text(ax1, tx(iHalf) - 0.5, xv(iHalf), '\itx\rm(\itt\rm)', 'Color', cX, 'HorizontalAlignment', 'right');
end
local_axes(ax1, cInk, true);
% recuadro: rizado de x alrededor de x* durante una hora
k1  = tx >= winZoom(1) & tx <= winZoom(2);
yz1 = local_pad([min([xv(k1); xstar]) max([xv(k1); xstar])], 0.25);
in1 = local_inset(fig1, ax1, [0.42 0.17 0.54 0.46]);
plot(in1, tx(k1), xrv(k1), '--', 'Color', cRefS, 'LineWidth', 1.1);
plot(in1, tx(k1), xv(k1),  '-',  'Color', cX,    'LineWidth', 1.1);
xlim(in1, winZoom); ylim(in1, yz1);
local_clock_ticks(in1, winZoom, 30);
local_axes(in1, cInk, false);
local_link(fig1, ax1, in1, winZoom, yz1, cBox);

%% (b) Dilución media y tasa de crecimiento
[fig2, ax2] = local_figure(W, H);
hMu = plot(ax2, tD, muv,  '-', 'Color', cMu, 'LineWidth', 2.0);
hDb = plot(ax2, tD, Dbar, '-', 'Color', cD,  'LineWidth', 1.0);
xlim(ax2, [0 30]); xticks(ax2, 0:5:30);
ylim(ax2, [0 1.8]); yticks(ax2, 0:0.5:1.5);
xlabel(ax2, 'time  [day]');
ylabel(ax2, '\itD\rm, \mu  [day^{-1}]');
legend(ax2, [hMu hDb], {'growth rate \mu(\itt\rm)', sprintf('dilution \\itD\\rm, %g-h mean', 24*winAvg)}, ...
       'Location', 'southeast', 'Box', 'off', 'TextColor', cInk, 'AutoUpdate', 'off');
local_axes(ax2, cInk, true);
% recuadro: pulsos de D (todo o nada) y mu durante una hora
k2  = tD >= winZoom(1) & tD <= winZoom(2);
in2 = local_inset(fig2, ax2, [0.30 0.60 0.66 0.37]);
stairs(in2, tD(k2), Dv(k2), '-', 'Color', cD, 'LineWidth', 0.9);
plot(in2, tD(k2), muv(k2), '-', 'Color', cMu, 'LineWidth', 1.6);
xlim(in2, winZoom); ylim(in2, [0 1.5*Dmax]); yticks(in2, [0 Dmax]);
local_clock_ticks(in2, winZoom, 30);
text(in2, winZoom(1) + 0.02*diff(winZoom), 1.06*Dmax, ...
     sprintf('pulses of \\itD\\rm  (\\itD\\rm_{max} = %g)', Dmax), 'Color', cD, 'VerticalAlignment', 'bottom');
local_axes(in2, cInk, false);
local_link(fig2, ax2, in2, winZoom, local_pad([min([muv(k2); Dbar(k2)]) max([muv(k2); Dbar(k2)])], 0.3), cBox);

%% Tipografía y exportación
local_fonts(fig1, FONT, FS, FSs);
local_fonts(fig2, FONT, FS, FSs);
local_export(fig1, W, H, fullfile(outDir, 'Fig_2a.pdf'), fullfile(prevDir, 'Fig_2a_preview.png'));
local_export(fig2, W, H, fullfile(outDir, 'Fig_2b.pdf'), fullfile(prevDir, 'Fig_2b_preview.png'));

%% ------------------------------------------------------------------ funciones locales
function [fig, ax] = local_figure(W, H)
% Figura de tamaño fijo con tema claro y unos ejes principales.
    fig = figure('Color', 'w', 'WindowStyle', 'normal', 'Units', 'centimeters');
    try, theme(fig, 'light'); catch, end           % R2025a+: forzar tema claro
    fig.Position = [2 2 W H];
    ax = axes(fig, 'Units', 'normalized', 'Position', [0.16 0.20 0.80 0.75], 'Tag', 'main');
    hold(ax, 'on');
end

function ins = local_inset(fig, ax, a)
% Ejes de recuadro dentro de ax; a = [x0 y0 ancho alto] en fracciones de ax.
    p   = ax.Position;
    ins = axes(fig, 'Units', 'normalized', 'Tag', 'inset', ...
               'Position', [p(1) + a(1)*p(3), p(2) + a(2)*p(4), a(3)*p(3), a(4)*p(4)]);
    hold(ins, 'on');
end

function local_link(fig, ax, ins, xr, yr, c)
% Marca en ax la región ampliada y la une al recuadro con dos líneas.
    rectangle(ax, 'Position', [xr(1) yr(1) diff(xr) diff(yr)], 'EdgeColor', c, 'LineWidth', 0.8);
    f  = @(x, y) [ax.Position(1) + (x - ax.XLim(1))/diff(ax.XLim)*ax.Position(3), ...
                  ax.Position(2) + (y - ax.YLim(1))/diff(ax.YLim)*ax.Position(4)];
    r1 = f(xr(1), yr(1));  r2 = f(xr(2), yr(2));   % esquinas de la región (figura normalizada)
    q  = ins.Position;
    if q(2) > r2(2)      % recuadro por encima: borde superior de la región -> base del recuadro
        A = [r1(1) r2(2); r2(1) r2(2)];  B = [q(1) q(2); q(1) + q(3) q(2)];
    else                 % recuadro por debajo: borde inferior de la región -> techo del recuadro
        A = [r1(1) r1(2); r2(1) r1(2)];  B = [q(1) q(2) + q(4); q(1) + q(3) q(2) + q(4)];
    end
    for j = 1:2
        annotation(fig, 'line', [A(j,1) B(j,1)], [A(j,2) B(j,2)], 'Color', c, 'LineWidth', 0.6);
    end
end

function local_clock_ticks(ax, win, stepMin)
% Marcas del eje x en hora del día (hh:mm) cada stepMin minutos.
    tk  = win(1):stepMin/1440:win(2) + 1e-9;
    m   = round(mod(tk, 1)*1440);
    lab = arrayfun(@(v) sprintf('%02d:%02d', floor(v/60), mod(v, 60)), m, 'UniformOutput', false);
    set(ax, 'XTick', tk, 'XTickLabel', lab, 'XTickLabelRotation', 0);
end

function r = local_pad(r, f)
% Amplía el intervalo r una fracción f de su ancho por cada lado.
    d = diff(r);
    if d <= 0, d = max(abs(r(1)), 1)*1e-3; end
    r = r + [-1 1]*f*d;
end

function local_axes(ax, ink, isMain)
% Ejes sobrios con colores explícitos (independientes del tema). Los principales,
% sin caja y con rejilla horizontal tenue; los recuadros, con caja y sin rejilla.
    set(ax, 'Color', 'w', 'XColor', ink, 'YColor', ink, 'TickDir', 'out', 'Layer', 'top', ...
            'LineWidth', 0.7, 'TickLabelInterpreter', 'tex', 'XGrid', 'off', ...
            'GridColor', [0.88 0.88 0.88], 'GridAlpha', 1);
    if isMain   % rejilla por debajo de las curvas y de los rótulos
        set(ax, 'Box', 'off', 'YGrid', 'on', 'Layer', 'bottom');
    else
        set(ax, 'Box', 'on', 'YGrid', 'off');
    end
    ax.XLabel.Color = ink;  ax.YLabel.Color = ink;
    try, ax.Toolbar.Visible = 'off'; catch, end
    try, disableDefaultInteractivity(ax); catch, end
end

function local_fonts(fig, font, fs, fss)
% Tres tamaños como máximo: rótulos y textos de los ejes principales a fs; marcas,
% leyenda y todo lo de los recuadros a fss.
    set(findall(fig, '-property', 'FontName'), 'FontName', font);
    for ax = findall(fig, 'Type', 'axes')'
        ax.FontSize = fss;
        if strcmp(ax.Tag, 'main'), ax.LabelFontSizeMultiplier = fs/fss; end
    end
    for h = findall(fig, 'Type', 'text')'
        if strcmp(h.Parent.Tag, 'inset'), h.FontSize = fss; else, h.FontSize = fs; end
    end
    set(findall(fig, 'Type', 'legend'), 'FontSize', fss);
end

function local_export(fig, W, H, outPdf, outPng)
% PDF vectorial a tamaño fijo (W x H cm) y vista previa PNG.
    set(fig, 'PaperUnits', 'centimeters', 'PaperSize', [W H], 'PaperPosition', [0 0 W H], ...
             'InvertHardcopy', 'off');
    try
        print(fig, outPdf, '-dpdf', '-vector');      % R2022b+
    catch
        print(fig, outPdf, '-dpdf', '-painters');    % versiones anteriores
    end
    print(fig, outPng, '-dpng', '-r200');
    fprintf('Figura guardada en %s\n', outPdf);
end
