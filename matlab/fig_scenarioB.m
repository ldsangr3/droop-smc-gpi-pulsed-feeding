function fig_scenarioB(nombre)
%FIG_SCENARIOB  Figuras del Escenario B (sección 5.3) a partir de resultados/B.mat.
%
%   fig_scenarioB          usa el escenario 'B' -> figuras del paper
%   fig_scenarioB('X')     otro escenario guardado -> Simulacion/figs_X/
%
% Figuras:
%   Fig_8a  biomasa x(t) y referencia x* (días 8-30; el arranque es igual al del Escenario A)
%   Fig_8b  tasa de crecimiento mu, dilución media de 1 h y capacidad de la bomba D_max(t)
%   Fig_7a  variable de deslizamiento sigma = x - x* (días 0-30) y una hora de deslizamiento
%   Fig_7b  plano de fase (sigma, dsigma/dt), con dsigma/dt = (mu - D) x
%   Fig_8c  % del tiempo con la bomba encendida (media de 1 h), Escenario B frente al A1
%           (mismo modelo, controlador y luz, sin perturbaciones); necesita resultados/A1.mat
% Cifras: resultados/<nombre>_figuras.txt (tramos, falla, índices de error, alcanzabilidad).

if nargin < 1 || isempty(nombre), nombre = 'B'; end
here = fileparts(mfilename('fullpath'));
fmat = fullfile(here, 'resultados', [nombre '.mat']);
if ~isfile(fmat), error('No existe %s: corre primero escenarios(''%s'').', fmat, nombre); end
r = load(fmat);
if strcmp(nombre, 'B')
    outDir = fullfile(here, '..', 'Latex', 'Figures');   prevDir = here;
else
    outDir = fullfile(here, ['figs_' nombre]);           prevDir = outDir;
    if ~exist(outDir, 'dir'), mkdir(outDir); end
end

%% Datos y ajustes
t  = r.t(:);  x = double(r.x(:));  xr = double(r.xref(:));  D = double(r.D(:));
mu = double(r.mu(:));  q = double(r.q(:));  S = double(r.S(:));  e = r.escenario;
dt = median(diff(t));  xstar = median(xr(t > 20));
tEv   = [10 15 20];                      % cambios de S_in (y falla en el día 10)
tView = [8 30];                          % ventana de las Figs. 8a-b (días)
tReg  = 10;                              % fase regulada con perturbaciones (índices)
winZoom = 20.5 + [0 1]/24;               % una hora de deslizamiento (12:00-13:00 del día 20)
Dbar  = movmean(D, max(1, round((1/24)/dt)));
DmaxT = 2*e.nDmax*(1 - (1 - e.f_falla)*(t >= 10));     % capacidad de la bomba (falla en el día 10)
sig   = x - xstar;                       % variable de deslizamiento
nH    = max(1, round((1/24)/dt));        % ventana de 1 h (muestras)
onB   = 100*movmean(double(D > 0), nH);  % % del tiempo con la bomba encendida
refA  = 'A1';                            % escenario sin perturbaciones (Fig. 8c)
fA    = fullfile(here, 'resultados', [refA '.mat']);
hayA  = isfile(fA);
if hayA
    rA  = load(fA);  tA = rA.t(:);  DA = double(rA.D(:));  xA = double(rA.x(:));
    onA = 100*movmean(double(DA > 0), max(1, round((1/24)/median(diff(tA)))));
else
    warning('No existe %s: la Fig. 8c no se genera (corre primero escenarios(''%s'')).', fA, refA);
end
sigd  = (mu - D).*x;                     % su derivada, de la Ec. de la biomasa
iR    = find(sig >= 0, 1);  tR = t(iR);  % fin de la fase de alcance

%% Cifras (consola y archivo)
k   = t >= tReg;
IAE = trapz(t(k), abs(sig(k)));  ITAE = trapz(t(k), t(k).*abs(sig(k)));
txt = sprintf('%s: %s\n', nombre, e.descripcion);
txt = [txt sprintf('Fin de la fase de alcance (sigma = 0): día %.2f\n', tR)];
txt = [txt sprintf('Días %g-30: IAE %.4f | ITAE %.3f | MAE = IAE/%g %.5f (%.3f%% de x*) | |sigma| máx %.4f\n', ...
                   tReg, IAE, ITAE, 30 - tReg, IAE/(30 - tReg), 100*IAE/(30 - tReg)/xstar, max(abs(sig(k))))];
for b = [0.01 0.02 0.03]
    m = k & abs(sig) > b;
    txt = [txt sprintf('  |sigma| > %.2f: %.1f%% del tiempo; sigma*dsigma < 0 en %.1f%% de esos instantes\n', ...
                       b, 100*nnz(m)/nnz(k), 100*mean(sig(m).*sigd(m) < 0))]; %#ok<AGROW>
end
seg = [12 15; 17 20; 25 30];  lab = {'S_in 110 + falla', 'S_in 90 + falla', 'S_in 110 + falla'};
for i = 1:size(seg, 1)
    m  = t >= seg(i,1) & t < seg(i,2);
    on = D(m) > 0;  st = find(diff(on) == 1) + 1;  en = find(diff(on) == -1) + 1;
    en = en(en > st(1));  L = min(numel(st), numel(en));
    txt = [txt sprintf(['Días %g-%g (%s): x %.3f [%.3f, %.3f] | D %.4f | mu %.4f (máx %.3f) | D_max %.0f | ', ...
                        'bomba encendida %.1f%% | %.0f pulsos/día de %.2f tau | q %.3f | S %.4f\n'], ...
                       seg(i,:), lab{i}, mean(x(m)), min(x(m)), max(x(m)), mean(D(m)), mean(mu(m)), max(mu(m)), ...
                       max(D(m)), 100*mean(on), numel(st)/diff(seg(i,:)), ...
                       mean(en(1:L) - st(1:L))*dt/e.tau, mean(q(m)), mean(S(m)))]; %#ok<AGROW>
end
if hayA
    txt = [txt sprintf('Bomba encendida, %s / %s:', nombre, refA)];
    for i = 1:size(seg, 1)
        mB = t >= seg(i,1) & t < seg(i,2);  mA = tA >= seg(i,1) & tA < seg(i,2);
        txt = [txt sprintf('  días %g-%g %.1f%% / %.1f%%;', seg(i,:), 100*mean(D(mB) > 0), 100*mean(DA(mA) > 0))]; %#ok<AGROW>
    end
    if numel(tA) == numel(t) && max(abs(tA - t)) < 1e-9
        m0 = t < 10;
        txt = [txt sprintf('\n  antes del día 10: max|x_B - x_A| = %.1e, max|D_B - D_A| = %.1e\n', ...
                           max(abs(x(m0) - xA(m0))), max(abs(D(m0) - DA(m0))))];
    else
        txt = [txt sprintf('\n')];
    end
end
m = t >= 10;
txt = [txt sprintf('Intermediación tras la falla: mu máx %.3f < D_max %.0f (margen %.3f)\n', max(mu(m)), max(D(m)), max(D(m)) - max(mu(m)))];
fprintf('\n%s', txt);
fid = fopen(fullfile(here, 'resultados', [nombre '_figuras.txt']), 'w');  fprintf(fid, '%s', txt);  fclose(fid);

%% Estilo (coherente con las Figs. 6-7)
FONT = 'Palatino Linotype';  FS = 20;  FSs = 18;  W = 15;  H = 11.5;
cX   = [0.13 0.13 0.13];  cRefS = [0.70 0.15 0.12];  cD = [0.12 0.37 0.75];
cMu  = [0.18 0.49 0.20];  cInk  = [0.13 0.13 0.13];  cBox = [0.50 0.50 0.50];
cEv  = [0.45 0.45 0.45];  cReach = [0.93 0.94 0.96];  cOk = [0.91 0.96 0.91];
cRefA = [0.68 0.68 0.68];                % Escenario A, de fondo
kV   = t >= tView(1);

%% Fig_8a: biomasa
[fig1, ax1] = local_figure(W, H);
h1 = plot(ax1, t(kV), xr(kV), '--', 'Color', cRefS, 'LineWidth', 1.3);
h2 = plot(ax1, t(kV), x(kV), '-', 'Color', cX, 'LineWidth', 0.5);
yr = [min(x(kV)) max(x(kV))];  yl = [yr(1) - 0.60*diff(yr), yr(2) + 0.45*diff(yr)];
xlim(ax1, tView);  ylim(ax1, yl);
for j = 1:numel(tEv), xline(ax1, tEv(j), ':', 'Color', cEv, 'LineWidth', 1.0); end
text(ax1, tEv(1) + 0.2, yl(2), {'\itS\rm_{in} = 110', 'fault'}, 'VerticalAlignment', 'top', 'Color', cEv);
text(ax1, tEv(2) + 0.2, yl(2), '\itS\rm_{in} = 90',  'VerticalAlignment', 'top', 'Color', cEv);
text(ax1, tEv(3) + 0.2, yl(2), '\itS\rm_{in} = 110', 'VerticalAlignment', 'top', 'Color', cEv);
xlabel(ax1, 'time  [day]');
ylabel(ax1, 'biomass  \itx\rm  [10^9 \mum^3 L^{-1}]');
legend(ax1, [h2 h1], {'\itx\rm(\itt\rm)', 'reference \itx\rm^*'}, 'Location', 'southwest', ...
       'Orientation', 'horizontal', 'Box', 'off', 'TextColor', cInk, 'AutoUpdate', 'off');
local_axes(ax1, cInk, true);

%% Fig_8b: crecimiento, dilución media y capacidad de la bomba
[fig2, ax2] = local_figure(W, H);
plot(ax2, t(kV), DmaxT(kV), '--', 'Color', cD, 'LineWidth', 1.3);
hMu = plot(ax2, t(kV), mu(kV), '-', 'Color', cMu, 'LineWidth', 2.0);
hDb = plot(ax2, t(kV), Dbar(kV), '-', 'Color', cD, 'LineWidth', 1.0);
xlim(ax2, tView);  ylim(ax2, [0 2.3]);  yticks(ax2, 0:0.5:2);
for j = 1:numel(tEv), xline(ax2, tEv(j), ':', 'Color', cEv, 'LineWidth', 1.0); end
text(ax2, 22, 1.04, 'pump capacity \itD\rm_{max}', 'VerticalAlignment', 'bottom', 'Color', cD);
xlabel(ax2, 'time  [day]');
ylabel(ax2, '\itD\rm, \mu  [day^{-1}]');
legend(ax2, [hMu hDb], {'growth rate \mu', 'dilution \itD\rm, 1-h mean'}, 'Location', 'northeast', ...
       'Box', 'off', 'TextColor', cInk, 'AutoUpdate', 'off');
local_axes(ax2, cInk, true);

%% Fig_8c: bomba encendida, Escenario B frente al A (doble ancho, va debajo de las Figs. 8a-b)
if hayA
    W3 = 2*W;
    [fig5, ax5] = local_figure(W3, H);
    ax5.Position = [0.085 0.20 0.895 0.75];             % mismos márgenes en cm que las Figs. 8a-b
    kVA = tA >= tView(1);
    hA  = plot(ax5, tA(kVA), onA(kVA), '-', 'Color', cRefA, 'LineWidth', 2.6);
    hB  = plot(ax5, t(kV), onB(kV), '-', 'Color', cD, 'LineWidth', 1.0);
    xlim(ax5, tView);  ylim(ax5, [0 90]);  yticks(ax5, 0:20:80);
    for j = 1:numel(tEv), xline(ax5, tEv(j), ':', 'Color', cEv, 'LineWidth', 1.0); end
    xlabel(ax5, 'time  [day]');
    ylabel(ax5, 'pump on  [% of time]');
    legend(ax5, [hB hA], {'Scenario B', 'Scenario A (no disturbances)'}, 'Location', 'north', ...
           'Orientation', 'horizontal', 'Box', 'off', 'TextColor', cInk, 'AutoUpdate', 'off');
    local_axes(ax5, cInk, true);
end

%% Fig_7a: variable de deslizamiento
[fig3, ax3] = local_figure(W, H);
yl3 = [min(sig) - 2, 4];
patch(ax3, [0 tR tR 0], yl3([1 1 2 2]), cReach, 'EdgeColor', 'none', 'HandleVisibility', 'off');
plot(ax3, t, sig, '-', 'Color', cX, 'LineWidth', 1.2);
for j = 1:numel(tEv), xline(ax3, tEv(j), ':', 'Color', cEv, 'LineWidth', 1.0); end
xlim(ax3, [0 30]);  ylim(ax3, yl3);  xticks(ax3, 0:5:30);
text(ax3, tR/2, yl3(2), 'reaching', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'Color', cInk);
text(ax3, 30 - 0.3, yl3(2), 'sliding', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'Color', cInk);
xlabel(ax3, 'time  [day]');
ylabel(ax3, '\sigma = \itx\rm - \itx\rm^*  [10^9 \mum^3 L^{-1}]');
local_axes(ax3, cInk, true);
kz  = t >= winZoom(1) & t <= winZoom(2);
yz  = local_pad([min(sig(kz)) max(sig(kz))], 0.25);
in3 = local_inset(fig3, ax3, [0.42 0.14 0.54 0.48]);
plot(in3, winZoom, [0 0], ':', 'Color', cRefS, 'LineWidth', 1.0);
plot(in3, t(kz), sig(kz), '-', 'Color', cX, 'LineWidth', 1.0);
xlim(in3, winZoom);  ylim(in3, yz);
local_clock_ticks(in3, winZoom, 30);
local_axes(in3, cInk, false);
local_link(fig3, ax3, in3, winZoom, yz, cBox);

%% Fig_7b: plano de fase
[fig4, ax4] = local_figure(W, H);
xl4 = [min(sig) - 1, 2];  yl4 = local_pad([min(sigd) max(sigd)], 0.08);
patch(ax4, [xl4(1) 0 0 xl4(1)], [0 0 yl4(2) yl4(2)], cOk, 'EdgeColor', 'none', 'HandleVisibility', 'off');
patch(ax4, [0 xl4(2) xl4(2) 0], [yl4(1) yl4(1) 0 0], cOk, 'EdgeColor', 'none', 'HandleVisibility', 'off');
kA = t < tR;  kA(kA) = mod(find(kA), 50) == 0;          % fase de alcance (diezmada)
kS = t >= tR; kS(kS) = mod(find(kS), 40) == 0;          % deslizamiento (diezmado)
plot(ax4, sig(kA), sigd(kA), '-', 'Color', cX, 'LineWidth', 1.4);
plot(ax4, sig(kS), sigd(kS), '.', 'Color', cD, 'MarkerSize', 3);
xlim(ax4, xl4);  ylim(ax4, yl4);
text(ax4, xl4(1) + 0.03*diff(xl4), yl4(2), '\sigma d\sigma/dt < 0', 'VerticalAlignment', 'top', 'Color', cMu);
xlabel(ax4, '\sigma  [10^9 \mum^3 L^{-1}]');
ylabel(ax4, 'd\sigma/dt  [10^9 \mum^3 L^{-1} day^{-1}]');
local_axes(ax4, cInk, true);
kz2 = t >= 20 & t < 21;                                   % un día de deslizamiento, sin diezmar
in4 = local_inset(fig4, ax4, [0.10 0.10 0.42 0.45]);
xz  = local_pad([min(sig(kz2)) max(sig(kz2))], 0.15);  yz2 = local_pad([min(sigd(kz2)) max(sigd(kz2))], 0.10);
patch(in4, [xz(1) 0 0 xz(1)], [0 0 yz2(2) yz2(2)], cOk, 'EdgeColor', 'none', 'HandleVisibility', 'off');
patch(in4, [0 xz(2) xz(2) 0], [yz2(1) yz2(1) 0 0], cOk, 'EdgeColor', 'none', 'HandleVisibility', 'off');
plot(in4, sig(kz2), sigd(kz2), '.', 'Color', cD, 'MarkerSize', 3);
xlim(in4, xz);  ylim(in4, yz2);
local_axes(in4, cInk, false);
set(in4, 'Layer', 'top');
local_link(fig4, ax4, in4, xz, yz2, cBox);

%% Tipografía y exportación
for f = [fig1 fig2 fig3 fig4], local_fonts(f, FONT, FS, FSs); end
local_export(fig1, W, H, fullfile(outDir, 'Fig_8a.pdf'), fullfile(prevDir, 'Fig_8a_preview.png'));
local_export(fig2, W, H, fullfile(outDir, 'Fig_8b.pdf'), fullfile(prevDir, 'Fig_8b_preview.png'));
if hayA
    local_fonts(fig5, FONT, FS, FSs);
    local_export(fig5, W3, H, fullfile(outDir, 'Fig_8c.pdf'), fullfile(prevDir, 'Fig_8c_preview.png'));
end
local_export(fig3, W, H, fullfile(outDir, 'Fig_7a.pdf'), fullfile(prevDir, 'Fig_7a_preview.png'));
local_export(fig4, W, H, fullfile(outDir, 'Fig_7b.pdf'), fullfile(prevDir, 'Fig_7b_preview.png'));
end

%% ------------------------------------------------------------------ funciones locales
function [fig, ax] = local_figure(W, H)
    fig = figure('Color', 'w', 'WindowStyle', 'normal', 'Units', 'centimeters');
    try, theme(fig, 'light'); catch, end
    fig.Position = [2 2 W H];
    ax = axes(fig, 'Units', 'normalized', 'Position', [0.17 0.20 0.79 0.75], 'Tag', 'main');
    hold(ax, 'on');
end

function ins = local_inset(fig, ax, a)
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
    r1 = f(xr(1), yr(1));  r2 = f(xr(2), yr(2));
    q  = ins.Position;
    if q(2) > r2(2)
        A = [r1(1) r2(2); r2(1) r2(2)];  B = [q(1) q(2); q(1) + q(3) q(2)];
    elseif q(2) + q(4) < r1(2)
        A = [r1(1) r1(2); r2(1) r1(2)];  B = [q(1) q(2) + q(4); q(1) + q(3) q(2) + q(4)];
    else                 % recuadro al lado: borde izquierdo de la región -> borde derecho del recuadro
        A = [r1(1) r1(2); r1(1) r2(2)];  B = [q(1) + q(3) q(2); q(1) + q(3) q(2) + q(4)];
    end
    for j = 1:2
        annotation(fig, 'line', [A(j,1) B(j,1)], [A(j,2) B(j,2)], 'Color', c, 'LineWidth', 0.6);
    end
end

function local_clock_ticks(ax, win, stepMin)
    tk  = win(1):stepMin/1440:win(2) + 1e-9;
    m   = round(mod(tk, 1)*1440);
    lab = arrayfun(@(v) sprintf('%02d:%02d', floor(v/60), mod(v, 60)), m, 'UniformOutput', false);
    set(ax, 'XTick', tk, 'XTickLabel', lab, 'XTickLabelRotation', 0);
end

function r = local_pad(r, f)
    d = diff(r);
    if d <= 0, d = max(abs(r(1)), 1)*1e-3; end
    r = r + [-1 1]*f*d;
end

function local_axes(ax, ink, isMain)
    set(ax, 'Color', 'w', 'XColor', ink, 'YColor', ink, 'TickDir', 'out', ...
            'LineWidth', 0.7, 'TickLabelInterpreter', 'tex', 'XGrid', 'off', ...
            'GridColor', [0.88 0.88 0.88], 'GridAlpha', 1);
    if isMain
        set(ax, 'Box', 'off', 'YGrid', 'on', 'Layer', 'bottom');
    else
        set(ax, 'Box', 'on', 'YGrid', 'off', 'Layer', 'top');
    end
    ax.XLabel.Color = ink;  ax.YLabel.Color = ink;
    try, ax.Toolbar.Visible = 'off'; catch, end
    try, disableDefaultInteractivity(ax); catch, end
end

function local_fonts(fig, font, fs, fss)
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
    set(fig, 'PaperUnits', 'centimeters', 'PaperSize', [W H], 'PaperPosition', [0 0 W H], ...
             'InvertHardcopy', 'off');
    try
        print(fig, outPdf, '-dpdf', '-vector');
    catch
        print(fig, outPdf, '-dpdf', '-painters');
    end
    print(fig, outPng, '-dpng', '-r200');
    fprintf('Figura guardada en %s\n', outPdf);
end
