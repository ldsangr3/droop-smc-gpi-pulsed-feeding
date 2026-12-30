function fig_spectra(nombre)
%FIG_SPECTRA  Espectros de la sección 5.1.3 a partir de un escenario guardado por escenarios.m.
%
%   fig_spectra           usa el escenario 'A1' (D_max = mu_max) -> figuras del paper
%   fig_spectra('A2')     cualquier otro escenario -> Simulacion/figs_<nombre>/
%
% Método (para citarlo en el paper):
%   - régimen estacionario, días 20-30: 10 ciclos de luz exactos, muestreo del scope (tau/10);
%   - fluctuaciones relativas v/mean(v) - 1 (adimensionales: x, S, q, mu y D en la misma escala);
%   - densidad espectral de potencia por Welch: ventanas Hann de 1 día, 50 % de solape
%     (resolución 1 día^-1);
%   - armónicos de la luz: FFT de los 10 días completos, sin ventana (ciclos enteros, sin fuga);
%   - predicción de la Sección 3.2: |delta mu / delta D| = (w_c/sqrt(w^2 + w_c^2)) /
%     sqrt(1 + (w/p_S)^2), con w_c = mu*K_Q/(q - K_Q) y el polo del sustrato
%     p_S = rho_m*K_s*x/(S + K_s)^2 + D, evaluados en las medias del escenario.
% Salidas: Fig_4.pdf (espectros) y Fig_5.pdf (armónicos de la luz), vistas previas PNG y
% resultados/<nombre>_espectros.txt con las cifras que cita el texto.

if nargin < 1 || isempty(nombre), nombre = 'A1'; end
here = fileparts(mfilename('fullpath'));
fmat = fullfile(here, 'resultados', [nombre '.mat']);
if ~isfile(fmat)
    error('No existe %s: corre primero escenarios(''%s'').', fmat, nombre);
end
r = load(fmat);
if strcmp(nombre, 'A1')
    outDir = fullfile(here, '..', 'Latex', 'Figures');   prevDir = here;
else
    outDir = fullfile(here, ['figs_' nombre]);           prevDir = outDir;
    if ~exist(outDir, 'dir'), mkdir(outDir); end
end

%% Ajustes
tSS  = [20 30];      % ventana de análisis (días): número entero de ciclos de luz
Tw   = 1;            % ventana de Welch (días)
fLim = [1 2000];     % banda que se muestra (día^-1)
nH   = 6;            % armónicos de la luz que se muestran
KQ = 1.8; rho_m = 9.3; Ks = 0.105;   % Tabla 1 (para la predicción de la Sección 3.2)

%% Señales relativas en estado estacionario
t  = r.t(:);
dt = median(diff(t));  fs = 1/dt;
k  = t >= tSS(1) & t < tSS(2);
if max(abs(diff(t(k)) - dt)) > 1e-9*dt
    error('El tiempo guardado no es uniforme: revisa que el solver sea de paso fijo.');
end
names = {'D', 'S', 'x', 'q', 'mu'};
V = struct();  M = struct();
for j = 1:numel(names)
    v = double(r.(names{j})(k));  v = v(:);
    M.(names{j}) = mean(v);
    V.(names{j}) = v/mean(v) - 1;
end
N = nnz(k);

%% Densidad espectral (Welch) y predicción de la Sección 3.2
P = struct();
for j = 1:numel(names)
    [f, P.(names{j}), nSeg] = local_welch(V.(names{j}), fs, Tw);
end
w    = 2*pi*f;
wc   = M.mu*KQ/(M.q - KQ);                              % esquina del amortiguador (rad/día)
pS   = rho_m*Ks*M.x/(M.S + Ks)^2 + M.D;                 % polo del sustrato (rad/día)
H2   = (wc^2./(w.^2 + wc^2))./(1 + (w/pS).^2);
Ppred = H2.*P.D;                                         % mu predicho a partir de D

% pico principal de los pulsos y cifras en ese pico
band = f > 20 & f < fs/2;
[~, iP] = max(P.D.*band);
fP = f(iP);
dB = @(p) 10*log10(p);

%% Armónicos de la luz (FFT de los 10 días, sin ventana)
T  = N*dt;                                   % = 10 días
F  = (0:floor(N/2))'/T;
A  = struct();
for j = 1:numel(names)
    Z = fft(V.(names{j}));  Z = 2*abs(Z(1:floor(N/2)+1))/N;
    A.(names{j}) = arrayfun(@(h) Z(round(h*T) + 1), 1:nH);   % amplitud relativa en h día^-1
end

%% Cifras para el texto (consola y archivo)
on = double(r.D(k)) > 0;
gaps = diff(find(diff(on) == 1))*dt/r.escenario.tau;
g = round(gaps);  [gu, ~, gi] = unique(g);  gc = accumarray(gi, 1)/numel(g)*100;
txt = sprintf('%s: %s\n', nombre, r.escenario.descripcion);
txt = [txt sprintf('Welch: %d ventanas Hann de %g día, 50%% de solape; resolución %.2f día^-1; Nyquist %.0f día^-1\n', ...
                   nSeg, Tw, f(2) - f(1), fs/2)];
txt = [txt sprintf('Medias días %g-%g: D %.4f, mu %.4f, q %.4f, S %.5f, x %.3f\n', tSS, M.D, M.mu, M.q, M.S, M.x)];
txt = [txt sprintf('Pulsos: %.1f por día; espaciado (múltiplos de tau): %s\n', ...
                   sum(diff(on) == 1)/diff(tSS), strjoin(arrayfun(@(a, b) sprintf('%d tau %.1f%%', a, b), gu(:)', gc(:)', 'UniformOutput', false), ', '))];
txt = [txt sprintf('Pico principal de D: %.0f día^-1\n', fP)];
txt = [txt sprintf('PSD relativa en ese pico [dB]: D %.1f | S %.1f | x %.1f | q %.1f | mu %.1f\n', ...
                   dB(P.D(iP)), dB(P.S(iP)), dB(P.x(iP)), dB(P.q(iP)), dB(P.mu(iP)))];
txt = [txt sprintf('S - q en el pico: %.1f dB\n', dB(P.S(iP)/P.q(iP)))];
txt = [txt sprintf('mu respecto de D en el pico: medido %.1f dB | Sección 3.2 %.1f dB (w_c = %.3f, p_S = %.0f rad/día)\n', ...
                   dB(P.mu(iP)/P.D(iP)), dB(H2(iP)), wc, pS)];
for j = 1:numel(names)
    txt = [txt sprintf('Armónicos de la luz, %-2s (%% de la media): %s\n', names{j}, ...
           strjoin(arrayfun(@(h) sprintf('%d: %.3f', h, 100*A.(names{j})(h)), 1:nH, 'UniformOutput', false), ' | '))]; %#ok<AGROW>
end
fprintf('\n%s', txt);
fid = fopen(fullfile(here, 'resultados', [nombre '_espectros.txt']), 'w');  fprintf(fid, '%s', txt);  fclose(fid);

%% Estilo (coherente con las Figs. 5-7)
FONT = 'Palatino Linotype';  FS = 20;  FSs = 18;
c.D  = [0.12 0.37 0.75];   % bomba / dilución
c.S  = [0.00 0.47 0.55];   % sustrato externo
c.x  = [0.13 0.13 0.13];   % biomasa
c.q  = [0.42 0.30 0.89];   % cuota de Droop
c.mu = [0.18 0.49 0.20];   % crecimiento
cRef = [0.45 0.45 0.45];  cInk = [0.13 0.13 0.13];
lab.D = '\itD';  lab.S = '\itS';  lab.x = '\itx';  lab.q = '\itq';  lab.mu = '\mu';
sel = f >= fLim(1) & f <= fLim(2);

%% Fig_4: espectros (a) lo que impone la bomba al medio, (b) lo que llega al cultivo
W = 18; H = 16;
fig1 = local_figure(W, H);
ax1 = axes(fig1, 'Units', 'normalized', 'Position', [0.15 0.57 0.77 0.34], 'Tag', 'main');  hold(ax1, 'on');
ax2 = axes(fig1, 'Units', 'normalized', 'Position', [0.15 0.14 0.77 0.34], 'Tag', 'main');  hold(ax2, 'on');
grp = {{'D', 'S'}, {'x', 'q', 'mu'}};
axs = [ax1 ax2];
sp = sel & f > 20;   % la predicción solo vale donde D es la causa (sin contenido de la luz)
hPred = plot(ax2, f(sp), dB(Ppred(sp)), '-', 'Color', [0.70 0.85 0.70], 'LineWidth', 4.5);  % por detrás
lw = struct('D', 2.2, 'S', 0.8, 'x', 0.8, 'q', 0.8, 'mu', 0.8);
cl = c;  cl.D = [0.55 0.70 0.92];   % D más clara y gruesa: S (encima) casi la copia
for g = 1:2
    for nm = grp{g}
        plot(axs(g), f(sel), dB(P.(nm{1})(sel)), '-', 'Color', cl.(nm{1}), 'LineWidth', lw.(nm{1}));
    end
end
for g = 1:2
    ax = axs(g);
    set(ax, 'XScale', 'log');  xlim(ax, fLim);
    allv = [];
    for nm = grp{g}, allv = [allv; dB(P.(nm{1})(sel))]; end %#ok<AGROW>
    ylim(ax, local_range(allv));
    xline(ax, fP, ':', 'Color', cRef, 'LineWidth', 1.0);
    local_axes(ax, cInk);
    % rótulos directos al final de cada curva, separados si chocan
    local_endlabels(ax, f, cellfun(@(nm) P.(nm), grp{g}, 'UniformOutput', false), fLim, ...
                    cellfun(@(nm) c.(nm), grp{g}, 'UniformOutput', false), ...
                    cellfun(@(nm) lab.(nm), grp{g}, 'UniformOutput', false));
end
xticklabels(ax1, {});
xlabel(ax2, 'frequency  [day^{-1}]');
ylabel(ax1, 'PSD  [dB]');  ylabel(ax2, 'PSD  [dB]');
text(ax1, 0, 1.04, '\bf(a)\rm  medium and pump', 'Units', 'normalized', 'VerticalAlignment', 'bottom', 'Color', cInk);
text(ax2, 0, 1.04, '\bf(b)\rm  culture', 'Units', 'normalized', 'VerticalAlignment', 'bottom', 'Color', cInk);
yl = ylim(ax1);
text(ax1, fP/1.1, yl(2), sprintf('%.0f day^{-1}', fP), 'Color', cRef, ...
     'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');   % a la izquierda: a la derecha están los armónicos
legend(ax2, hPred, '\mu predicted from \itD\rm (Sec. 3.2)', 'Location', 'southwest', ...
       'Box', 'off', 'TextColor', cInk, 'AutoUpdate', 'off');
local_fonts(fig1, FONT, FS, FSs);

%% Fig_5: armónicos de la luz (amplitud relativa, escala log; marcadores desplazados por serie)
W2 = 18; H2f = 10;
fig2 = local_figure(W2, H2f);
ax3 = axes(fig2, 'Units', 'normalized', 'Position', [0.14 0.22 0.83 0.72], 'Tag', 'main');  hold(ax3, 'on');
mk  = struct('D', 's', 'S', 'd', 'x', 'v', 'q', '^', 'mu', 'o');
ord = {'mu', 'D', 'S', 'q', 'x'};
off = linspace(-0.24, 0.24, numel(ord));
hl  = gobjects(1, numel(ord));
for j = 1:numel(ord)
    nm = ord{j};
    a = 100*A.(nm);  a(a <= 0) = NaN;
    hl(j) = plot(ax3, (1:nH) + off(j), a, 'LineStyle', 'none', 'Marker', mk.(nm), 'MarkerSize', 8, ...
                 'MarkerFaceColor', c.(nm), 'MarkerEdgeColor', 'w');
end
set(ax3, 'YScale', 'log');  xlim(ax3, [0.5 nH + 0.5]);  xticks(ax3, 1:nH);
xlabel(ax3, 'harmonic of the light cycle  [day^{-1}]');
ylabel(ax3, 'amplitude  [% of mean]');
local_axes(ax3, cInk);
set(ax3, 'XMinorTick', 'off', 'YMinorGrid', 'off', 'YMinorTick', 'on');
lg = legend(ax3, hl, cellfun(@(nm) lab.(nm), ord, 'UniformOutput', false), 'Orientation', 'horizontal', ...
            'Box', 'off', 'TextColor', cInk);
local_fonts(fig2, FONT, FS, FSs);
% leyenda en una fila, centrada en la franja vacía entre las dos familias de puntos
yl = log10(ylim(ax3));  ymid = log10(sqrt(max(100*A.q)*min(100*A.mu)));      % punto medio (log) entre ambas
fy = (ymid - yl(1))/diff(yl);
pa = ax3.Position;  lg.Units = 'normalized';  pl = lg.Position;
lg.Position = [pa(1) + (pa(3) - pl(3))/2, pa(2) + fy*pa(4) - pl(4)/2, pl(3), pl(4)];

%% Exportar
local_export(fig1, W, H, fullfile(outDir, 'Fig_4.pdf'), fullfile(prevDir, 'Fig_4_preview.png'));
local_export(fig2, W2, H2f, fullfile(outDir, 'Fig_5.pdf'), fullfile(prevDir, 'Fig_5_preview.png'));
end

%% ------------------------------------------------------------------ funciones locales
function [f, P, nSeg] = local_welch(y, fs, Tw)
% PSD unilateral por Welch: ventanas Hann de Tw días, 50 % de solape.
    n = round(Tw*fs);  w = 0.5 - 0.5*cos(2*pi*(0:n-1)'/(n - 1));  U = sum(w.^2);
    step = floor(n/2);  i0 = 1:step:(numel(y) - n + 1);  nSeg = numel(i0);
    m = floor(n/2) + 1;  P = zeros(m, 1);
    for i = i0
        s = y(i:i+n-1);  s = (s - mean(s)).*w;
        Z = fft(s);  P = P + abs(Z(1:m)).^2;
    end
    P = P/(nSeg*fs*U);  P(2:end-1) = 2*P(2:end-1);
    f = (0:m-1)'*fs/n;
end

function r = local_range(v)
% Límites del eje y en dB: del percentil 1 al máximo, con margen (sin toolboxes).
    v = sort(v(isfinite(v)));
    lo = v(max(1, round(0.01*numel(v))));  hi = v(end);
    pad = 0.06*(hi - lo);
    r = [lo - pad, hi + pad];
end

function local_endlabels(ax, f, Ps, fLim, cols, labs)
% Rótulos a la derecha del final de cada curva, con una separación mínima entre ellos.
    k  = f >= fLim(2)/3 & f <= fLim(2);
    y  = cellfun(@(P) 10*log10(median(P(k))), Ps);
    yl = ylim(ax);  gap = 0.09*diff(yl);
    [ys, o] = sort(y);
    for i = 2:numel(ys), ys(i) = max(ys(i), ys(i-1) + gap); end
    ys = min(ys, yl(2) - 0.02*diff(yl));
    for i = numel(ys)-1:-1:1, ys(i) = min(ys(i), ys(i+1) - gap); end
    for i = 1:numel(o)
        text(ax, fLim(2)*1.08, ys(i), labs{o(i)}, 'Color', cols{o(i)}, ...
             'VerticalAlignment', 'middle', 'Clipping', 'off');
    end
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
            'XMinorTick', 'on');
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
        h.FontSize = fs;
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
