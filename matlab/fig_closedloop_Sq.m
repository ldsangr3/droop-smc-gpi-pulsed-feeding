%% fig_closedloop_Sq.m
% Figura "fig:nominal_Sq" del manuscrito (sección 5.1.2). Sustituye a Graphics_II.m.
%   Fig_3a: sustrato externo S(t)          (el pie de figura dice (a) S y (b) q)
%   Fig_3b: cuota intracelular q(t)
% Los dos recuadros muestran la MISMA hora (12:00-13:00 del día 20) en la MISMA escala
% relativa (desviación respecto de la media de esa hora, en %): en S se ve cada pulso;
% en q, la huella de los pulsos es casi nula.
%
% Uso: correr Benattia_2014_Sliding.slx y luego este script. Lee del workspace las
% variables de los scopes "S" y "Q" (Structure With Time) y, si existe, la luz Iin.
% No borra ni modifica esas variables.
%   Escenario A (nDmax = 1, f_falla = 1, esc_Sin = 0) -> ../Latex/Figures/Fig_3a.pdf y Fig_3b.pdf
%   Cualquier otro escenario                         -> ./figs_<escenario>/ (no pisa las del paper)
% Imprime en la consola las cifras de estado estacionario para el texto.
% Requiere MATLAB R2019b o posterior.

%% Ajustes
winZoom = 20.5 + [0 1]/24;   % ventana de los recuadros (días): 12:00-13:00 del día 20
tSS     = [20 30];           % intervalo de estado estacionario para las cifras (días)
winHF = 1/24;      % media móvil de 1 h: separa el rizado de los pulsos de la oscilación diaria
qmax  = 8.9969;    % cuota máxima, Ec. (qmax), en 10^-9 umol um^-3

%% Datos de la simulación
if ~exist('S', 'var') || ~exist('Q', 'var') || ~isstruct(S) || ~isstruct(Q)
    error('No encuentro S y Q en el workspace: corre primero Benattia_2014_Sliding.slx.');
end
tS = S.time(:);  sv = S.signals(1).values(:);    % sustrato S(t)
tQ = Q.time(:);  qv = Q.signals(1).values(:);    % cuota q(t)
if tS(1) > 0.5 || tQ(1) > 0.5
    error(['Los scopes guardaron solo el final de la simulación (t empieza en %.1f días). ', ...
           'En los scopes "S" y "Q": Configuration Properties > Logging > ', ...
           'desmarcar "Limit data points to last".'], max(tS(1), tQ(1)));
end
% noche = solo luz artificial (I_in = 170). Se toma del scope de la luz si guardó Iin;
% si no, del perfil del modelo: I_in = 1600*max(0, -cos(2*pi*t))^2 + 170.
if exist('Iin', 'var') && isstruct(Iin)
    tI = Iin.time(:);  nightI = Iin.signals(1).values(:) <= 170 + 1e-6;
else
    tI = tS;           nightI = cos(2*pi*tS) >= 0;
end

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
ssS = tS >= tSS(1) & tS <= tSS(2);
ssQ = tQ >= tSS(1) & tQ <= tSS(2);
nS  = max(1, round(winHF/median(diff(tS))));
nQ  = max(1, round(winHF/median(diff(tQ))));
hfS = std(sv(ssS) - movmean(sv(ssS), nS))/mean(sv(ssS));   % rizado rápido relativo
hfQ = std(qv(ssQ) - movmean(qv(ssQ), nQ))/mean(qv(ssQ));
fprintf('\n--- nDmax = %g, f_falla = %g, esc_Sin = %g ---\n', nDmax, f_falla, esc_Sin);
fprintf('Días %g-%g: S medio %.4f (mín %.4f, máx %.4f) umol/L\n', tSS, ...
        mean(sv(ssS)), min(sv(ssS)), max(sv(ssS)));
fprintf('Días %g-%g: q medio %.3f (mín %.3f, máx %.3f) x 1e-9 umol/um^3\n', tSS, ...
        mean(qv(ssQ)), min(qv(ssQ)), max(qv(ssQ)));
fprintf('Rizado rápido (desv. típica tras quitar la media móvil de 1 h): S %.1f%% | q %.3f%%\n', ...
        100*hfS, 100*hfQ);

%% Estilo (coherente con la Fig. 5)
FONT = 'Palatino Linotype';   % tipografía del paper (mathpazo)
FS   = 20;                    % rótulos (en el paper, a 0.49\linewidth, quedan a ~9 pt)
FSs  = 18;                    % marcas y recuadros (~8 pt en el paper)
W = 15; H = 11.5;             % tamaño de cada figura (cm)
cS     = [0.00 0.47 0.55];    % sustrato externo (verde azulado)
cQ     = [0.42 0.30 0.89];    % cuota de Droop (violeta #6a4ce2, como en las Figs. 16-19)
cRef   = [0.45 0.45 0.45];    % líneas de referencia
cInk   = [0.13 0.13 0.13];    % texto y ejes
cBox   = [0.50 0.50 0.50];    % marco de la región ampliada y conectores
cNight = [0.93 0.94 0.96];    % sombreado de noche (como en la Fig. 5)

%% (a) Sustrato externo
[fig1, ax1] = local_figure(W, H);
plot(ax1, tS, sv, '-', 'Color', cS, 'LineWidth', 1.4);
xlim(ax1, [0 30]); xticks(ax1, 0:5:30);
ylim(ax1, [0 1.05*max(sv)]);
xlabel(ax1, 'time  [day]');
ylabel(ax1, 'substrate  \itS\rm  [\mumol L^{-1}]');
local_axes(ax1, cInk, true);
% recuadros de S y q: misma hora y misma escala relativa (desviación respecto de su media)
kS    = tS >= winZoom(1) & tS <= winZoom(2);
kQ    = tQ >= winZoom(1) & tQ <= winZoom(2);
devS  = 100*(sv(kS)/mean(sv(kS)) - 1);
devQ  = 100*(qv(kQ)/mean(qv(kQ)) - 1);
yzRel = local_pad([min([devS; devQ]) max([devS; devQ])], 0.12);
fprintf('Hora del recuadro: S varía entre %+.0f%% y %+.0f%% de su media; q entre %+.3f%% y %+.3f%%\n', ...
        min(devS), max(devS), min(devQ), max(devQ));
in1 = local_inset(fig1, ax1, [0.38 0.36 0.58 0.58]);
local_night(in1, tI, nightI, winZoom, yzRel, cNight, cRef);
plot(in1, winZoom, [0 0], ':', 'Color', cRef, 'LineWidth', 0.9);
plot(in1, tS(kS), devS, '-', 'Color', cS, 'LineWidth', 1.0);
xlim(in1, winZoom); ylim(in1, yzRel);
local_clock_ticks(in1, winZoom, 30);
ylabel(in1, 'deviation  [%]');
local_axes(in1, cInk, false);
local_link(fig1, ax1, in1, winZoom, local_pad([min(sv(kS)) max(sv(kS))], 0.3), cBox);

%% (b) Cuota intracelular
[fig2, ax2] = local_figure(W, H);
plot(ax2, [0 8], [qmax qmax], ':', 'Color', cRef, 'LineWidth', 1.2);
text(ax2, 0.3, qmax + 0.1, '\itq\rm_{max}', 'Color', cRef, 'VerticalAlignment', 'bottom');
plot(ax2, tQ, qv, '-', 'Color', cQ, 'LineWidth', 1.6);
xlim(ax2, [0 30]); xticks(ax2, 0:5:30);
ylim(ax2, [max(1.8, floor(2*min(qv))/2 - 0.5), 10]);
xlabel(ax2, 'time  [day]');
ylabel(ax2, 'quota  \itq\rm  [10^{-9} \mumol \mum^{-3}]');
local_axes(ax2, cInk, true);
in2 = local_inset(fig2, ax2, [0.38 0.36 0.58 0.52]);
local_night(in2, tI, nightI, winZoom, yzRel, cNight, cRef);
plot(in2, winZoom, [0 0], ':', 'Color', cRef, 'LineWidth', 0.9);
plot(in2, tQ(kQ), devQ, '-', 'Color', cQ, 'LineWidth', 1.4);
xlim(in2, winZoom); ylim(in2, yzRel);
local_clock_ticks(in2, winZoom, 30);
ylabel(in2, 'deviation  [%]');
local_axes(in2, cInk, false);
local_link(fig2, ax2, in2, winZoom, local_pad([min(qv(kQ)) max(qv(kQ))], 0.3), cBox);

%% Tipografía y exportación
local_fonts(fig1, FONT, FS, FSs);
local_fonts(fig2, FONT, FS, FSs);
local_export(fig1, W, H, fullfile(outDir, 'Fig_3a.pdf'), fullfile(prevDir, 'Fig_3a_preview.png'));
local_export(fig2, W, H, fullfile(outDir, 'Fig_3b.pdf'), fullfile(prevDir, 'Fig_3b_preview.png'));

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

function local_night(ax, t, isNight, win, yl, c, cTxt)
% Sombrea las noches dentro de la ventana y rotula la primera noche completa.
    k  = t >= win(1) & t <= win(2);
    tt = t(k);  m = isNight(k);
    d  = diff([false; m(:); false]);
    i0 = find(d == 1);  i1 = find(d == -1) - 1;
    for j = 1:numel(i0)
        patch(ax, [tt(i0(j)) tt(i1(j)) tt(i1(j)) tt(i0(j))], [yl(1) yl(1) yl(2) yl(2)], c, ...
              'EdgeColor', 'none', 'HandleVisibility', 'off');
    end
    if ~isempty(i0)
        [~, jw] = max(tt(i1) - tt(i0));               % la noche más larga de la ventana
        text(ax, mean([tt(i0(jw)) tt(i1(jw))]), yl(2), 'night', 'Color', cTxt, ...
             'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
    end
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
% Tres tamaños como máximo: rótulos y textos de los ejes principales a fs; marcas
% y todo lo de los recuadros a fss.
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
