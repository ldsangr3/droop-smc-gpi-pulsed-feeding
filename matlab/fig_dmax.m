function fig_dmax(nombres)
%FIG_DMAX  Efecto del tamaño del actuador D_max (sección 5.1.4), a partir de los escenarios
%          guardados por escenarios.m.
%
%   fig_dmax                      usa A1, A2, A3, A4, A10, A25 y A50
%   fig_dmax({'A1','A4','A50'})   un subconjunto
%
% Figuras (en ../Latex/Figures/):
%   Fig_Dmax_freq.pdf    (a) espectro de D para cada D_max, uno sobre otro (dónde cae el ritmo);
%                        (b) pulsos por día frente a D_max, con la ley f = D/(D_max*tau);
%                        (c) caída de la biomasa en cada pulso frente a Delta = D_max*tau,
%                            con la ley 1 - exp(-Delta).
%   Fig_Dmax_buffer.pdf  atenuación de mu respecto de D en la frecuencia fundamental de los
%                        pulsos, simulada y predicha por el análisis lineal de la Sección 3.2.
% Cifras: resultados/Dmax_resumen.txt
%
% Método: días 20-30; fluctuaciones relativas v/mean(v) - 1; densidad espectral por Welch
% con ventanas Hann de 2 días y 50 % de solape (resolución 0.5 día^-1, suficiente para los
% 5.6 pulsos/día de A50). La frecuencia fundamental es la de la ley de pulsos.

if nargin < 1 || isempty(nombres)
    nombres = {'A1', 'A2', 'A3', 'A4', 'A10', 'A25', 'A50'};
end
if ischar(nombres) || isstring(nombres), nombres = cellstr(nombres); end
here   = fileparts(mfilename('fullpath'));
outDir = fullfile(here, '..', 'Latex', 'Figures');

%% Ajustes
tSS  = [20 30];          % estado estacionario (días)
Tw   = 2;                % ventana de Welch (días)
fLim = [1 1000];         % banda del espectro (día^-1)
KQ = 1.8; rho_m = 9.3; Ks = 0.105;   % Tabla 1
xstar = 28;

%% Cálculos por escenario
n = numel(nombres);
for i = 1:n
    fmat = fullfile(here, 'resultados', [nombres{i} '.mat']);
    if ~isfile(fmat), error('No existe %s: corre primero escenarios(''%s'').', fmat, nombres{i}); end
    r  = load(fmat);
    t  = r.t(:);  dt = median(diff(t));  fs = 1/dt;
    k  = t >= tSS(1) & t < tSS(2);
    D  = double(r.D(k));  mu = double(r.mu(k));  x = double(r.x(k));
    S  = double(r.S(k));  q  = double(r.q(k));
    e  = r.escenario;
    s.nombre = nombres{i};  s.nDmax = e.nDmax;  s.tau = e.tau;
    s.Dmax = max(D);  s.Delta = s.Dmax*s.tau;
    s.Dm = mean(D);  s.mum = mean(mu);  s.qm = mean(q);  s.Sm = mean(S);  s.xm = mean(x);
    s.xmin = min(x);  s.Smax = max(S);  s.prod = s.Dm*s.xm;
    on = D > 0;  st = find(diff(on) == 1) + 1;  en = find(diff(on) == -1) + 1;
    en = en(en > st(1));  L = min(numel(st), numel(en));
    s.npul = numel(st)/diff(tSS);  s.law = s.Dm/(s.Dmax*s.tau);
    s.dur  = mean(en(1:L) - st(1:L))*dt/s.tau;            % duración media de un pulso (en tau)
    [s.f, s.PD] = local_welch(D/s.Dm - 1, fs, Tw);
    [~, Pmu]    = local_welch(mu/s.mum - 1, fs, Tw);
    [~, k0] = min(abs(s.f - s.law));
    [~, j]  = max(s.PD(k0-1:k0+1));  k0 = k0 - 2 + j;      % máximo de D junto al fundamental
    s.f0  = s.f(k0);
    s.att = 10*log10(Pmu(k0)/s.PD(k0));
    w     = 2*pi*s.f0;
    s.wc  = s.mum*KQ/(s.qm - KQ);                          % esquina de la cuota (Ec. corner)
    s.pS  = rho_m*Ks*s.xm/(s.Sm + Ks)^2 + s.Dm;            % polo del sustrato (linealizado)
    s.thQ  = 20*log10(s.wc/sqrt(w^2 + s.wc^2));
    s.thQS = s.thQ - 10*log10(1 + (w/s.pS)^2);
    if i == 1, Rs = s; else, Rs(i) = s; end
end

%% Cifras (consola y archivo)
txt = sprintf('Días %g-%g; Welch Hann de %g días, 50%% de solape (resolución %.2f día^-1)\n', ...
              tSS, Tw, Rs(1).f(2) - Rs(1).f(1));
txt = [txt sprintf('%-4s %6s %7s %9s %9s %6s %8s %9s %8s %8s %9s %9s %9s %8s %9s\n', 'esc', 'D_max', 'Delta', ...
       'pulsos/d', 'ley', 'dur', 'x min', 'x*e^-D', 'x medio', 'f0', 'mu/D sim', 'teo Q+S', 'teo Q', 'Smax/Ks', 'prod D*x')];
for s = Rs
    txt = [txt sprintf('%-4s %6.0f %7.3f %9.1f %9.1f %6.2f %8.3f %9.3f %8.3f %8.1f %9.1f %9.1f %9.1f %8.1f %9.3f\n', ...
           s.nombre, s.Dmax, s.Delta, s.npul, s.law, s.dur, s.xmin, xstar*exp(-s.Delta), s.xm, s.f0, ...
           s.att, s.thQS, s.thQ, s.Smax/Ks, s.prod)]; %#ok<AGROW>
end
fprintf('\n%s', txt);
fid = fopen(fullfile(here, 'resultados', 'Dmax_resumen.txt'), 'w');  fprintf(fid, '%s', txt);  fclose(fid);

%% Estilo
FONT = 'Palatino Linotype';  FS = 20;  FSs = 18;
cInk = [0.13 0.13 0.13];  cRef = [0.45 0.45 0.45];  cMu = [0.18 0.49 0.20];
% rampa de un solo tono (azul de la bomba) de D_max pequeño (claro) a grande (oscuro)
c0 = [0.55 0.72 0.95];  c1 = [0.05 0.18 0.45];
ramp = @(i) c0 + (c1 - c0)*(i - 1)/max(n - 1, 1);
labN = @(s) local_mult(s.nDmax);

%% Fig_Dmax_freq: (a) espectros de D apilados, (b) ley de pulsos, (c) ley del rizado
W = 26; H = 15;
fig1 = local_figure(W, H);
axA = axes(fig1, 'Units', 'normalized', 'Position', [0.06 0.14 0.43 0.80]);  hold(axA, 'on');
axB = axes(fig1, 'Units', 'normalized', 'Position', [0.66 0.62 0.31 0.32]);  hold(axB, 'on');
axC = axes(fig1, 'Units', 'normalized', 'Position', [0.66 0.14 0.31 0.32]);  hold(axC, 'on');
gap = 45;                                   % separación entre espectros (dB)
for i = 1:n
    s = Rs(i);  sel = s.f >= fLim(1) & s.f <= fLim(2);
    off = -gap*(i - 1);
    plot(axA, s.f(sel), 10*log10(s.PD(sel)) + off, '-', 'Color', ramp(i), 'LineWidth', 0.9);
    [~, k0] = min(abs(s.f - s.f0));
    plot(axA, s.f0, 10*log10(s.PD(k0)) + off + 6, 'v', 'MarkerSize', 7, ...
         'MarkerFaceColor', ramp(i), 'MarkerEdgeColor', 'none');
    text(axA, fLim(2)*1.12, median(10*log10(s.PD(sel))) + off, labN(s), 'Color', ramp(i), ...
         'VerticalAlignment', 'middle', 'Clipping', 'off');
end
set(axA, 'XScale', 'log', 'YTick', []);  xlim(axA, fLim);
yl = [-gap*(n - 1) - 90, 15];  ylim(axA, yl);
plot(axA, fLim(1)*[1.3 1.3], yl(1) + 8 + [0 40], '-', 'Color', cInk, 'LineWidth', 1.2);   % barra de escala
text(axA, fLim(1)*1.45, yl(1) + 28, '40 dB', 'Color', cInk, 'VerticalAlignment', 'middle');
xlabel(axA, 'frequency  [day^{-1}]');
text(axA, 0, 1.02, '\bf(a)\rm  PSD of \itD\rm for each \itD\rm_{max}', 'Units', 'normalized', ...
     'VerticalAlignment', 'bottom', 'Color', cInk);
axA.YAxis.Visible = 'off';

% (b) pulsos por día
xn = [Rs.nDmax];  Dbar = mean([Rs.Dm]);  tauv = Rs(1).tau;
xx = logspace(log10(min(xn)/1.5), log10(max(xn)*1.5), 50);
plot(axB, xx, Dbar./(2*xx*tauv), '-', 'Color', cRef, 'LineWidth', 1.2);
for i = 1:n
    plot(axB, Rs(i).nDmax, Rs(i).npul, 'o', 'MarkerSize', 8, 'MarkerFaceColor', ramp(i), 'MarkerEdgeColor', 'w');
end
set(axB, 'XScale', 'log', 'YScale', 'log');  xlim(axB, xx([1 end]));
xticklabels(axB, {});  ylabel(axB, 'pulses per day');
text(axB, 0.97, 0.92, '\itf\rm = \itD\rm/(\itD\rm_{max}\tau)', 'Units', 'normalized', ...
     'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'Color', cRef);
text(axB, 0, 1.04, '\bf(b)', 'Units', 'normalized', 'VerticalAlignment', 'bottom', 'Color', cInk);

% (c) caída de la biomasa en cada pulso, (x* - x_min)/x*, frente a Delta
dd = logspace(log10(min([Rs.Delta])/1.5), log10(max([Rs.Delta])*1.5), 50);
plot(axC, dd/tauv/2, 100*(1 - exp(-dd)), '-', 'Color', cRef, 'LineWidth', 1.2);
for i = 1:n
    plot(axC, Rs(i).nDmax, 100*(xstar - Rs(i).xmin)/xstar, 's', 'MarkerSize', 8, ...
         'MarkerFaceColor', ramp(i), 'MarkerEdgeColor', 'w');
end
set(axC, 'XScale', 'log', 'YScale', 'log');  xlim(axC, xx([1 end]));
xlabel(axC, '\itD\rm_{max} / \mu_{max}');
ylabel(axC, 'biomass drop  [%]');
text(axC, 0.03, 0.92, '1 - e^{-\Delta},  \Delta = \itD\rm_{max}\tau', 'Units', 'normalized', ...
     'VerticalAlignment', 'top', 'Color', cRef);
text(axC, 0, 1.04, '\bf(c)', 'Units', 'normalized', 'VerticalAlignment', 'bottom', 'Color', cInk);
for ax = [axA axB axC], local_axes(ax, cInk); end
set(axA, 'YGrid', 'off');
local_fonts(fig1, FONT, FS, FSs);

%% Fig_Dmax_buffer: atenuación de mu respecto de D en el fundamental de los pulsos
% Disposición: la línea de 0 dB lleva su rótulo encima (arriba a la izquierda); la leyenda va
% arriba a la derecha, bajo esa línea, en la zona vacía por encima de los datos.
W2 = 18; H2 = 12.5;
fig2 = local_figure(W2, H2);
ax = axes(fig2, 'Units', 'normalized', 'Position', [0.15 0.19 0.81 0.77]);  hold(ax, 'on');
f0 = [Rs.f0];
ff = logspace(log10(min(f0)/2), log10(max(f0)*2), 200);  wc = mean([Rs.wc]);
yl2 = [-85 8];
plot(ax, ff, zeros(size(ff)), ':', 'Color', cRef, 'LineWidth', 1.2);
text(ax, ff(1)*1.12, 0.8, 'no storage: \mu follows \itD', 'Color', cRef, 'VerticalAlignment', 'bottom');
hQ = plot(ax, ff, 20*log10(wc./sqrt((2*pi*ff).^2 + wc^2)), '-', 'Color', cMu, 'LineWidth', 1.4);
hT = plot(ax, f0, [Rs.thQS], 'o', 'MarkerSize', 11, 'MarkerEdgeColor', cMu, 'LineWidth', 1.2);
for i = 1:n
    plot(ax, Rs(i).f0, Rs(i).att, 'o', 'MarkerSize', 7, 'MarkerFaceColor', ramp(i), 'MarkerEdgeColor', 'none');
    text(ax, Rs(i).f0, Rs(i).att + 4, sprintf('%g', Rs(i).nDmax), 'Color', ramp(i), ...
         'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
end
hS = plot(ax, NaN, NaN, 'o', 'MarkerSize', 7, 'MarkerFaceColor', ramp(ceil(n/2)), ...
          'MarkerEdgeColor', 'none');                      % solo para la leyenda (color medio de la rampa)
set(ax, 'XScale', 'log');  xlim(ax, ff([1 end]));  ylim(ax, yl2);
xlabel(ax, 'pulse frequency  [day^{-1}]');
ylabel(ax, '\mu relative to \itD\rm  [dB]');
lg = legend(ax, [hS hT hQ], {'simulation', 'theory: quota + substrate pole', 'theory: quota only'}, ...
            'Location', 'northeast', 'Box', 'off', 'TextColor', cInk, 'AutoUpdate', 'off');
title(lg, 'numbers: \itD\rm_{max} / \mu_{max}', 'FontWeight', 'normal', 'Color', cInk);
local_axes(ax, cInk);
local_fonts(fig2, FONT, FS, FSs);
% Leyenda pegada a la derecha con su borde superior en -4 dB, bajo la línea de 0 dB.
% Va después de local_fonts, porque el tamaño de letra cambia el tamaño de la leyenda.
lg.Units = 'normalized';  p = lg.Position;  a = ax.Position;
yTop = a(2) + a(4)*(-4 - yl2(1))/diff(yl2);
lg.Position = [a(1) + a(3) - p(3), yTop - p(4), p(3), p(4)];

%% Exportar
local_export(fig1, W, H, fullfile(outDir, 'Fig_Dmax_freq.pdf'), fullfile(here, 'Fig_Dmax_freq_preview.png'));
local_export(fig2, W2, H2, fullfile(outDir, 'Fig_Dmax_buffer.pdf'), fullfile(here, 'Fig_Dmax_buffer_preview.png'));
end

%% ------------------------------------------------------------------ funciones locales
function s = local_mult(m)
% Rótulo "D_max = m mu_max" corto.
    if m == 1, s = '\mu_{max}'; else, s = sprintf('%g\\mu_{max}', m); end
end

function [f, P] = local_welch(y, fs, Tw)
% PSD unilateral por Welch: ventanas Hann de Tw días, 50 % de solape.
    y = y(:);  n = round(Tw*fs);  w = 0.5 - 0.5*cos(2*pi*(0:n-1)'/(n - 1));  U = sum(w.^2);
    step = floor(n/2);  i0 = 1:step:(numel(y) - n + 1);
    m = floor(n/2) + 1;  P = zeros(m, 1);
    for i = i0
        s = y(i:i+n-1);  s = (s - mean(s)).*w;
        Z = fft(s);  P = P + abs(Z(1:m)).^2;
    end
    P = P/(numel(i0)*fs*U);  P(2:end-1) = 2*P(2:end-1);
    f = (0:m-1)'*fs/n;
end

function fig = local_figure(W, H)
    fig = figure('Color', 'w', 'WindowStyle', 'normal', 'Units', 'centimeters');
    try, theme(fig, 'light'); catch, end
    fig.Position = [2 2 W H];
end

function local_axes(ax, ink)
    set(ax, 'Color', 'w', 'XColor', ink, 'YColor', ink, 'TickDir', 'out', 'Layer', 'bottom', ...
            'LineWidth', 0.7, 'TickLabelInterpreter', 'tex', 'Box', 'off', ...
            'XGrid', 'off', 'YGrid', 'on', 'GridColor', [0.88 0.88 0.88], 'GridAlpha', 1, ...
            'YMinorGrid', 'off');
    ax.XLabel.Color = ink;  ax.YLabel.Color = ink;
    try, ax.Toolbar.Visible = 'off'; catch, end
    try, disableDefaultInteractivity(ax); catch, end
end

function local_fonts(fig, font, fs, fss)
    set(findall(fig, '-property', 'FontName'), 'FontName', font);
    for ax = findall(fig, 'Type', 'axes')'
        ax.FontSize = fss;  ax.LabelFontSizeMultiplier = fs/fss;
    end
    for h = findall(fig, 'Type', 'text')'
        h.FontSize = fss;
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
