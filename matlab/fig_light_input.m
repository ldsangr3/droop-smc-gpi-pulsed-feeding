%% fig_light_input.m
% Figura 5 del manuscrito (sección 5.1.1): perfil de luz día/noche y factor de luz mu_I(t).
%   (a) irradiancia I_in(t) = I_p*max{0,-cos(2*pi*t)}^2 + Ibar  (Ec. 43, igual que el Simulink:
%       t en días desde la medianoche; amanece a las 6:00, máximo a las 12:00, anochece a las 18:00)
%   (b) factor de luz de Haldane mu_I(I_in(t))                  (Ec. 21)
% Sombreado: noche (solo luz artificial) y fotoinhibición (I_in > I_opt).
%
% Salida: ../Latex/Figures/I_in.pdf (vectorial, la que usa el paper)
%         ./I_in_preview.png         (vista previa)
% Requiere MATLAB R2020a o posterior (tiledlayout, exportgraphics).
% Fija tema claro, colores y tamaño explícitos: el resultado no depende del tema de
% MATLAB (R2025a usa tema oscuro por defecto) ni de que la figura esté acoplada.

clear; close all;

%% Parámetros (Tabla 1 y Ec. 43)
KsI  = 150;            % constante de saturación por luz   [umol m^-2 s^-1]
KiI  = 2000;           % constante de inhibición por luz   [umol m^-2 s^-1]
Ip   = 1600;           % contribución solar al mediodía    [umol m^-2 s^-1]
Ibar = 170;            % iluminación artificial constante  [umol m^-2 s^-1]
Iopt = sqrt(KsI*KiI);  % irradiancia óptima (Ec. 22)

muI = @(I) I./(I + KsI + I.^2/KiI);

%% Un día (t en días; eje horizontal en horas)
t  = linspace(0, 1, 4801);
th = 24*t;
I  = Ip*max(0, -cos(2*pi*t)).^2 + Ibar;
m  = muI(I);

%% Cifras que cita el texto de la sección 5.1.1 (para comprobar)
Imean = mean(I(1:end-1));
mmean = mean(m(1:end-1));
mopt  = muI(Iopt);
inhib = I > Iopt;
night = th < 6 | th > 18;
k     = find(diff(sign(I - Iopt)) ~= 0);              % cruces de I_opt
tc    = th(k) + (Iopt - I(k)).*(th(k+1) - th(k))./(I(k+1) - I(k));
fprintf('I_opt = %.1f | I pico = %.0f | I medio = %.0f\n', Iopt, max(I), Imean);
fprintf('mu_I: min %.3f | max %.3f | media diaria %.3f (%.0f%% bajo mu_I(I_opt) = %.3f)\n', ...
        min(m), max(m), mmean, 100*(1 - mmean/mopt), mopt);
fprintf('Fracción del día fotoinhibida: %.2f | cruces de I_opt: %.2f h y %.2f h\n', ...
        mean(inhib(1:end-1)), tc(1), tc(2));

%% Estilo (coherente con las demás figuras del manuscrito)
FONT   = 'Palatino Linotype';   % tipografía del paper (mathpazo)
FS     = 20;                    % tamaño de letra en pt (en el paper queda ~12 pt: 20*13.4/22)
cLight = [0.80 0.52 0.00];      % irradiancia (ámbar)
cGrow  = [0.18 0.49 0.20];      % factor de luz / crecimiento (verde, como en las Figs. 1-3)
cRef   = [0.45 0.45 0.45];      % líneas de referencia (gris medio)
cInk   = [0.13 0.13 0.13];      % texto y ejes
cInhib = [1.00 0.94 0.91];      % sombreado de fotoinhibición (suave)
cNight = [0.94 0.95 0.97];      % sombreado de noche (suave)
cWarn  = [0.62 0.27 0.16];      % rótulo de fotoinhibición

fig = figure('Color','w', 'WindowStyle','normal', 'Units','centimeters');
try, theme(fig, 'light'); catch, end           % R2025a+: forzar tema claro
W = 22; H = 17.5;                               % tamaño de la figura (cm); el .tex la escala a \linewidth
fig.Position = [2 2 W H];
tl  = tiledlayout(fig, 2, 1, 'TileSpacing','compact', 'Padding','compact');

%% (a) Irradiancia
ax1 = nexttile(tl); hold(ax1, 'on');
local_shade(ax1, local_spans(th, night), [0 2150], cNight);
local_shade(ax1, local_spans(th, inhib), [0 2150], cInhib);
plot(ax1, th, I, 'Color', cLight, 'LineWidth', 1.6);
yline(ax1, Iopt, '--', 'Color', cRef, 'LineWidth', 0.9);
text(ax1, 23.7, Iopt + 70, sprintf('\\itI\\rm_{opt} \\approx %.0f', Iopt), ...   % corto: la curva baja por aquí hacia las 15 h
     'HorizontalAlignment','right', 'VerticalAlignment','bottom', 'Color', cInk);
text(ax1, 12, max(I) + 40, sprintf('peak %.0f', max(I)), ...
     'HorizontalAlignment','center', 'VerticalAlignment','bottom', 'Color', cLight);
text(ax1, 0.3, 1250, {'night:', 'artificial light only'}, ...
     'HorizontalAlignment','left', 'VerticalAlignment','middle', 'Color', cInk);
ylabel(ax1, '\itI\rm_{in}  [\mumol m^{-2} s^{-1}]');
ylim(ax1, [0 2150]); yticks(ax1, 0:500:2000);
xlim(ax1, [0 24]);   xticks(ax1, 0:3:24); xticklabels(ax1, {});
local_axes(ax1, cInk);
local_panel(ax1, '(a)', cInk);

%% (b) Factor de luz mu_I(t)
ax2 = nexttile(tl); hold(ax2, 'on');
yl2 = [0.465 0.675];
local_shade(ax2, local_spans(th, night), yl2, cNight);
local_shade(ax2, local_spans(th, inhib), yl2, cInhib);
plot(ax2, th, m, 'Color', cGrow, 'LineWidth', 1.6);
yline(ax2, mopt,  '--', 'Color', cRef, 'LineWidth', 0.9);
yline(ax2, mmean, ':',  'Color', cRef, 'LineWidth', 1.1);
plot(ax2, tc, [mopt mopt], 'o', 'MarkerSize', 4.5, 'MarkerFaceColor', cGrow, 'MarkerEdgeColor', 'w');
text(ax2, 23.7, mopt + 0.004, sprintf('maximum %.2f', mopt), ...   % corto: no choca con el pico de las 16 h
     'HorizontalAlignment','right', 'VerticalAlignment','bottom', 'Color', cInk);
text(ax2, 0.3, mmean + 0.004, sprintf('daily mean %.2f', mmean), ...
     'HorizontalAlignment','left', 'VerticalAlignment','bottom', 'Color', cInk);
text(ax2, 12, 0.632, 'photoinhibition', 'HorizontalAlignment','center', 'Color', cWarn);
text(ax2, 12, 0.500, sprintf('noon = night level (%.2f)', muI(Ip + Ibar)), ...
     'HorizontalAlignment','center', 'VerticalAlignment','top', 'Color', cGrow);
ylabel(ax2, 'light factor \mu_I');
xlabel(ax2, 'time of day  [h]');
ylim(ax2, yl2); yticks(ax2, 0.50:0.05:0.65);
xlim(ax2, [0 24]); xticks(ax2, 0:3:24);
local_axes(ax2, cInk);
local_panel(ax2, '(b)', cInk);

%% Tipografía en toda la figura
set(findall(fig, '-property', 'FontName'), 'FontName', FONT);
set(findall(fig, '-property', 'FontSize'), 'FontSize', FS);

%% Exportar
% Se exporta con un tamaño de papel fijo (W x H cm): el resultado no depende del
% tamaño de la ventana en pantalla, y las letras quedan a FS pt en el PDF.
set(fig, 'PaperUnits','centimeters', 'PaperSize',[W H], 'PaperPosition',[0 0 W H], ...
         'InvertHardcopy','off');
here   = fileparts(mfilename('fullpath'));
outPdf = fullfile(here, '..', 'Latex', 'Figures', 'I_in.pdf');
try
    print(fig, outPdf, '-dpdf', '-vector');      % R2022b+
catch
    print(fig, outPdf, '-dpdf', '-painters');    % versiones anteriores
end
print(fig, fullfile(here, 'I_in_preview.png'), '-dpng', '-r300');
fprintf('Figura guardada en %s\n', outPdf);

%% ------------------------------------------------------------------ funciones locales
function S = local_spans(x, mask)
% Intervalos [inicio fin] donde mask es verdadero.
    d  = diff([false, mask, false]);
    i0 = find(d == 1);
    i1 = find(d == -1) - 1;
    S  = [x(i0).' x(i1).'];
end

function local_shade(ax, S, yl, c)
% Sombrea los intervalos S en el eje ax, por detrás de las curvas.
    for j = 1:size(S, 1)
        patch(ax, [S(j,1) S(j,2) S(j,2) S(j,1)], [yl(1) yl(1) yl(2) yl(2)], c, ...
              'EdgeColor', 'none', 'HandleVisibility', 'off');
    end
end

function local_panel(ax, lab, ink)
% Rótulo del panel como título alineado a la izquierda: tiledlayout le reserva espacio,
% así que no se recorta en el borde superior de la figura (un text() fuera de los ejes sí).
    try, ax.TitleHorizontalAlignment = 'left'; catch, end     % R2020b+
    title(ax, lab, 'FontWeight', 'bold', 'Color', ink);
end

function local_axes(ax, ink)
% Ejes sobrios con colores explícitos (independientes del tema): fondo blanco,
% sin caja, marcas hacia fuera, rejilla tenue y sin barra de herramientas.
    set(ax, 'Color', 'w', 'XColor', ink, 'YColor', ink, ...
            'Box', 'off', 'TickDir', 'out', 'Layer', 'top', 'LineWidth', 0.7, ...
            'TickLabelInterpreter', 'tex', 'XGrid', 'off', 'YGrid', 'on', ...
            'GridColor', [0.88 0.88 0.88], 'GridAlpha', 1);
    ax.XLabel.Color = ink;  ax.YLabel.Color = ink;
    try, ax.Toolbar.Visible = 'off'; catch, end
    try, disableDefaultInteractivity(ax); catch, end
end
