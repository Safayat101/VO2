clear; clc; close all;

%% ============================================================
% Unified 0.02 GHz Spectral Grid Re-Plot at Exact n_a = 1.360
%   Reproduces exact peak frequencies (4.9135 / 5.3756 THz at da = 19.5 um)
%   and thermal frequency shifts (462.1, 304.1, 238.4, 208.7 GHz)
%   across da = [19.5, 21.5, 22.5, 23.0] um to match text and Table 2.
%
% Structure:
%   Air / (SiO2/Si)^4 / Analyte(na=1.360) / VO2(7 um) / (SiO2/Si)^7 / Air
%% ============================================================

%% 1. Physical Constants & Nominal Layer Parameters
c  = 3e8;
N_top    = 4;
N_bottom = 7;
lambda0  = 60e-6;

eps_SiO2 = 3.90;
eps_Si   = 11.90;
n_SiO2   = sqrt(eps_SiO2);
n_Si     = sqrt(eps_Si);

d_SiO2 = lambda0 / (4 * n_SiO2);   % 7.60 um
d_Si   = lambda0 / (4 * n_Si);     % 4.35 um
d_VO2  = 7.0e-6;
n_a    = 1.360;                    % Exact analyte refractive index

%% 2. VO2 Drude Optical Model Parameters (Insulating 300 K vs. Metallic 350 K)
eps_inf   = 12.0;
sigma_ins = 2e2;                   % 300 K insulating conductivity (S/m)
sigma_met = 2e5;                   % 350 K metallic conductivity (S/m)
sigma0    = 3e5;
wp0       = 1.4e15;
gamma     = 5.75e13;

%% 3. Unified Uniform 0.02 GHz Spectral Grid
df_THz   = 0.02e-3;                % Exact 0.02 GHz uniform step
freq_THz = (4.45 : df_THz : 5.65).';
omega    = 2 * pi * freq_THz * 1e12;

%% 4. Cavity Thicknesses Matching Table 2 Shifts
da_list_um = [19.5, 21.5, 22.5, 23.0];
nCases     = numel(da_list_um);

A_ins_all = zeros(numel(freq_THz), nCases);
A_met_all = zeros(numel(freq_THz), nCases);

f_ins_vec   = zeros(nCases, 1);
A_ins_peak  = zeros(nCases, 1);
FWHM_ins    = zeros(nCases, 1);
Q_ins_vec   = zeros(nCases, 1);

f_met_vec   = zeros(nCases, 1);
A_met_peak  = zeros(nCases, 1);
FWHM_met    = zeros(nCases, 1);
Q_met_vec   = zeros(nCases, 1);
shift_GHz   = zeros(nCases, 1);

for idx = 1:nCases
    da = da_list_um(idx) * 1e-6;

    % Insulating state (300 K)
    A_ins = calc_A_drude_vec(omega, c, N_top, N_bottom, n_SiO2, n_Si, n_a, ...
                             d_SiO2, d_Si, da, d_VO2, eps_inf, sigma_ins, sigma0, wp0, gamma);
    A_ins_all(:, idx) = A_ins;
    [f_ins_vec(idx), A_ins_peak(idx), FWHM_ins(idx), Q_ins_vec(idx)] = ...
        extractPeakSpline_local(freq_THz, A_ins, [4.50 5.20]);

    % Metallic state (350 K)
    A_met = calc_A_drude_vec(omega, c, N_top, N_bottom, n_SiO2, n_Si, n_a, ...
                             d_SiO2, d_Si, da, d_VO2, eps_inf, sigma_met, sigma0, wp0, gamma);
    A_met_all(:, idx) = A_met;
    [f_met_vec(idx), A_met_peak(idx), FWHM_met(idx), Q_met_vec(idx)] = ...
        extractPeakSpline_local(freq_THz, A_met, [4.70 5.55]);

    shift_GHz(idx) = (f_met_vec(idx) - f_ins_vec(idx)) * 1000;
end

%% 5. Print & Export Exact Table 2 Verification
Table2_Check = table(da_list_um.', f_ins_vec, A_ins_peak, FWHM_ins*1000, Q_ins_vec, ...
                     f_met_vec, A_met_peak, FWHM_met*1000, Q_met_vec, shift_GHz, ...
    'VariableNames', {'da_um','f_ins_THz','A_ins','FWHM_ins_GHz','Q_ins', ...
                      'f_met_THz','A_met','FWHM_met_GHz','Q_met','Shift_GHz'});

fprintf('\n=========================================================================================\n');
fprintf(' Unified 0.02 GHz Grid Verification at Exact n_a = 1.360 (Table 2 Benchmark)\n');
fprintf('=========================================================================================\n');
disp(Table2_Check);
writetable(Table2_Check, 'Table2_unified_0p02GHz_verification.csv');

%% 6. Publication-Grade 2-Panel Re-Plot (Times New Roman)
fontName      = 'Times New Roman';
fontSizeAxis  = 13.5;
fontSizeLabel = 15.5;
fontSizePanel = 16.5;

colors = [ ...
    0.8500 0.1500 0.1500; ... % da = 19.5 um (Crimson)
    0.0000 0.4470 0.7410; ... % da = 21.5 um (Royal Blue)
    0.1333 0.5451 0.1333; ... % da = 22.5 um (Forest Green)
    0.4940 0.1840 0.5560];    % da = 23.0 um (Deep Purple)

fig = figure('Color', 'w', 'Units', 'pixels', 'Position', [60 60 1420 580]);
set(fig, 'Renderer', 'painters', 'PaperPositionMode', 'auto', 'InvertHardcopy', 'off');

%% --- Panel (a): Nominal Cavity Switching Spectra (da = 19.5 um, na = 1.360) ---
ax1 = axes('Position', [0.075 0.155 0.405 0.775]);
hold(ax1, 'on');

pIns = plot(ax1, freq_THz, A_ins_all(:, 1), '--', 'Color', [0.00 0.45 0.74], 'LineWidth', 2.3);
pMet = plot(ax1, freq_THz, A_met_all(:, 1), '-',  'Color', [0.85 0.15 0.15], 'LineWidth', 2.4);

% Mark exact peak coordinates
plot(ax1, f_ins_vec(1), A_ins_peak(1), 'o', 'MarkerSize', 7.5, ...
    'MarkerFaceColor', [0.00 0.45 0.74], 'MarkerEdgeColor', 'k', 'HandleVisibility', 'off');
plot(ax1, f_met_vec(1), A_met_peak(1), 's', 'MarkerSize', 7.5, ...
    'MarkerFaceColor', [0.85 0.15 0.15], 'MarkerEdgeColor', 'k', 'HandleVisibility', 'off');

% Horizontal shift arrow between 4.9135 THz and 5.3756 THz
yArrow = 0.62;
plot(ax1, [f_ins_vec(1) f_met_vec(1)], [yArrow yArrow], 'k-', 'LineWidth', 1.4, 'HandleVisibility', 'off');
plot(ax1, [f_ins_vec(1) f_ins_vec(1)], [yArrow-0.03 yArrow+0.03], 'k-', 'LineWidth', 1.4, 'HandleVisibility', 'off');
plot(ax1, [f_met_vec(1) f_met_vec(1)], [yArrow-0.03 yArrow+0.03], 'k-', 'LineWidth', 1.4, 'HandleVisibility', 'off');
text(ax1, mean([f_ins_vec(1) f_met_vec(1)]), yArrow + 0.035, ...
    sprintf('$\\Delta f = %.1f\\ \\mathrm{GHz}$', shift_GHz(1)), ...
    'Interpreter', 'latex', 'FontName', fontName, 'FontSize', 12.5, ...
    'HorizontalAlignment', 'center', 'BackgroundColor', 'w', 'Margin', 2);

text(ax1, f_ins_vec(1) - 0.015, A_ins_peak(1) + 0.045, ...
    sprintf('$f_{\\mathrm{ins}} = %.4f\\ \\mathrm{THz}$\n($A = %.3f$)', f_ins_vec(1), A_ins_peak(1)), ...
    'Interpreter', 'latex', 'FontName', fontName, 'FontSize', 11, 'HorizontalAlignment', 'center');

text(ax1, f_met_vec(1) - 0.02, A_met_peak(1) + 0.035, ...
    sprintf('$f_{\\mathrm{met}} = %.4f\\ \\mathrm{THz}$\n($A = %.3f$)', f_met_vec(1), A_met_peak(1)), ...
    'Interpreter', 'latex', 'FontName', fontName, 'FontSize', 11, 'HorizontalAlignment', 'center');

xlim(ax1, [4.65 5.60]);
ylim(ax1, [0 1.09]);
xlabel(ax1, 'Frequency, $f$ (THz)', 'Interpreter', 'latex', 'FontName', fontName, 'FontSize', fontSizeLabel);
ylabel(ax1, 'Absorptance, $A(f)$', 'Interpreter', 'latex', 'FontName', fontName, 'FontSize', fontSizeLabel);

leg1 = legend(ax1, [pIns, pMet], { ...
    'Insulating $\mathrm{VO}_2$ ($300\ \mathrm{K}$)', ...
    'Metallic $\mathrm{VO}_2$ ($350\ \mathrm{K}$)'}, ...
    'Interpreter', 'latex', 'Location', 'northwest', 'FontName', fontName, 'FontSize', 11, 'Box', 'on');
leg1.Color = 'w'; leg1.EdgeColor = [0.75 0.75 0.75];

text(ax1, 0.96, 0.94, '(a)', 'Units', 'normalized', 'FontName', fontName, ...
    'FontSize', fontSizePanel, 'FontWeight', 'bold', 'HorizontalAlignment', 'right');
formatAxis(ax1, fontName, fontSizeAxis);
hold(ax1, 'off');

%% --- Panel (b): Multi-Cavity Switching Spectra (Table 2 Shifts) ---
ax2 = axes('Position', [0.555 0.155 0.415 0.775]);
hold(ax2, 'on');

legHandles = gobjects(nCases, 1);
legLabels  = cell(nCases, 1);

for idx = 1:nCases
    % Dashed = Insulating (300 K), Solid = Metallic (350 K)
    plot(ax2, freq_THz, A_ins_all(:, idx), '--', 'Color', colors(idx, :), ...
        'LineWidth', 1.7, 'HandleVisibility', 'off');
    legHandles(idx) = plot(ax2, freq_THz, A_met_all(:, idx), '-', ...
        'Color', colors(idx, :), 'LineWidth', 2.2);
    legLabels{idx} = sprintf('$d_a = %.1f\\,\\mu\\mathrm{m}$ ($\\Delta f = %.1f\\ \\mathrm{GHz}$)', ...
        da_list_um(idx), shift_GHz(idx));
end

xlim(ax2, [4.50 5.55]);
ylim(ax2, [0 1.12]);
xlabel(ax2, 'Frequency, $f$ (THz)', 'Interpreter', 'latex', 'FontName', fontName, 'FontSize', fontSizeLabel);
ylabel(ax2, 'Absorptance, $A(f)$', 'Interpreter', 'latex', 'FontName', fontName, 'FontSize', fontSizeLabel);

leg2 = legend(ax2, legHandles, legLabels, 'Interpreter', 'latex', 'Location', 'north', ...
    'NumColumns', 2, 'FontName', fontName, 'FontSize', 9.8, 'Box', 'on');
leg2.Color = 'w'; leg2.EdgeColor = [0.75 0.75 0.75];

text(ax2, 0.03, 0.78, 'Dashed: $300\ \mathrm{K}$ (Ins.)  |  Solid: $350\ \mathrm{K}$ (Met.)', ...
    'Interpreter', 'latex', 'Units', 'normalized', 'FontName', fontName, 'FontSize', 10.5, ...
    'BackgroundColor', 'w', 'EdgeColor', [0.8 0.8 0.8], 'Margin', 3);

text(ax2, 0.96, 0.94, '(b)', 'Units', 'normalized', 'FontName', fontName, ...
    'FontSize', fontSizePanel, 'FontWeight', 'bold', 'HorizontalAlignment', 'right');
formatAxis(ax2, fontName, fontSizeAxis);
hold(ax2, 'off');

%% 7. Export High-Resolution Publication Files (.fig, .eps, .emf)
outName = 'fig_replot_unified_0p02GHz';
savefig(fig, [outName '.fig']);
exportgraphics(fig, [outName '.eps'], 'ContentType', 'vector', 'BackgroundColor', 'white');
if ispc
    print(fig, [outName '.emf'], '-dmeta', '-r600');
end
fprintf('Exported %s.fig, .eps, and .emf successfully.\n', outName);

%% ============================================================
% Local Vectorized TMM & Spline Peak-Extraction Functions
%% ============================================================
function A = calc_A_drude_vec(omega, c, N_top, N_bottom, n1, n2, na, ...
                              d1, d2, da, dv, eps_inf, sigma, sigma0, wp0, gamma)
    eps_vo2 = eps_inf - (sigma / sigma0) * wp0^2 ./ (omega.^2 + 1i * gamma .* omega);
    nv = sqrt(eps_vo2);
    k0 = omega / c;

    del1 = k0 * n1 * d1;
    c1 = cos(del1); s1 = sin(del1);

    del2 = k0 * n2 * d2;
    c2 = cos(del2); s2 = sin(del2);

    b11 = c1.*c2 - (n2/n1).*s1.*s2;
    b12 = -1i*( (1/n2).*c1.*s2 + (1/n1).*s1.*c2 );
    b21 = -1i*( n1.*s1.*c2 + n2.*c1.*s2 );
    b22 = c1.*c2 - (n1/n2).*s1.*s2;

    [t11, t12, t21, t22] = matPow2x2_vec(b11, b12, b21, b22, N_top);
    [p11, p12, p21, p22] = matPow2x2_vec(b11, b12, b21, b22, N_bottom);

    dela = k0 * na * da;
    a11 = cos(dela); a12 = (-1i/na)*sin(dela);
    a21 = (-1i*na)*sin(dela); a22 = a11;

    delv = k0 .* nv * dv;
    v11 = cos(delv); v12 = (-1i ./ nv) .* sin(delv);
    v21 = (-1i .* nv) .* sin(delv); v22 = v11;

    [m11, m12, m21, m22] = matMul2x2_vec(t11, t12, t21, t22, a11, a12, a21, a22);
    [m11, m12, m21, m22] = matMul2x2_vec(m11, m12, m21, m22, v11, v12, v21, v22);
    [m11, m12, m21, m22] = matMul2x2_vec(m11, m12, m21, m22, p11, p12, p21, p22);

    den = m11 + m12 + m21 + m22;
    r   = (m11 + m12 - m21 - m22) ./ den;
    t   = 2 ./ den;
    A   = max(0, min(1, real(1 - abs(r).^2 - abs(t).^2)));
end

function [c11, c12, c21, c22] = matMul2x2_vec(a11, a12, a21, a22, b11, b12, b21, b22)
    c11 = a11.*b11 + a12.*b21;
    c12 = a11.*b12 + a12.*b22;
    c21 = a21.*b11 + a22.*b21;
    c22 = a21.*b12 + a22.*b22;
end

function [p11, p12, p21, p22] = matPow2x2_vec(m11, m12, m21, m22, N)
    p11 = ones(size(m11)); p12 = zeros(size(m11));
    p21 = zeros(size(m11)); p22 = ones(size(m11));
    for k = 1:N
        [p11, p12, p21, p22] = matMul2x2_vec(p11, p12, p21, p22, m11, m12, m21, m22);
    end
end

function [fPeak, APeak, fwhmTHz, Qfactor] = extractPeakSpline_local(freq_THz, A, winTHz)
    idxWin = find(freq_THz >= winTHz(1) & freq_THz <= winTHz(2));
    fwin   = freq_THz(idxWin);
    Awin   = A(idxWin);

    [~, idxMax] = max(Awin);
    i1 = max(1, idxMax - 12);
    i2 = min(numel(fwin), idxMax + 12);
    f_fine = linspace(fwin(i1), fwin(i2), 1000).';
    A_fine = interp1(fwin(i1:i2), Awin(i1:i2), f_fine, 'spline');
    [APeak, idxFine] = max(A_fine);
    fPeak = f_fine(idxFine);

    halfMax  = APeak / 2;
    leftIdx  = find(Awin(1:idxMax) <= halfMax, 1, 'last');
    rightRel = find(Awin(idxMax:end) <= halfMax, 1, 'first');

    if isempty(leftIdx) || isempty(rightRel)
        fwhmTHz = NaN; Qfactor = NaN; return;
    end
    rightIdx = idxMax + rightRel - 1;

    fLeft  = fwin(leftIdx) + (halfMax - Awin(leftIdx)) * (fwin(leftIdx+1) - fwin(leftIdx)) / (Awin(leftIdx+1) - Awin(leftIdx));
    fRight = fwin(rightIdx-1) + (halfMax - Awin(rightIdx-1)) * (fwin(rightIdx) - fwin(rightIdx-1)) / (Awin(rightIdx) - Awin(rightIdx-1));

    fwhmTHz = fRight - fLeft;
    Qfactor = fPeak / fwhmTHz;
end

function formatAxis(ax, fontName, fontSizeAxis)
    set(ax, 'FontName', fontName, 'FontSize', fontSizeAxis, ...
        'LineWidth', 1.15, 'Box', 'on', 'TickDir', 'in', ...
        'TickLength', [0.012 0.012], 'XMinorTick', 'on', ...
        'YMinorTick', 'on', 'Layer', 'top');
    grid(ax, 'on'); ax.GridAlpha = 0.14;
end