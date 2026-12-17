%-------------------------------------------------------------------------------%
% GENERATE FIGURES
% By Benjamin Keedwell (2026)
%-------------------------------------------------------------------------------%
% Generate requested figure for paper.
%-------------------------------------------------------------------------------%
% INPUTS
% fig - Requested figure ('TOF', 'Waveforms', 'PTT', 'Perc', 'TTF', 'Window', 
%                         'TTU') (string)
%-------------------------------------------------------------------------------%

function GenerateFigures(fig)

% Figure 1a: TOF MIP
if strcmp(fig, 'TOF')

    addpath(genpath('/Users/benjaminkeedwell/Data_Storage/Physiological_Variation_Study/20260429_J/TOF'))

    sag = dicomread('MR.1.3.12.2.1107.5.2.43.66050.2026042911041395934504424');
    cor = dicomread('MR.1.3.12.2.1107.5.2.43.66050.2026042911041396229104425');

    sli = [33, 80, 127, 175, 222];

    clr = [0.0902 0.4667 0.7019  % Blue
           0.9608 0.4980 0.1373  % Orange
           0.2706 0.6275 0.3333  % Green
           0.9412 0.2314 0.1255  % Red
           0.6000 0.3020 0.6392  % Purple
          ];

    figure
    set(gcf, 'WindowState', 'maximized');
    imshow(rot90(sag, 2), [])
    for i = 1:5
        yline(sli(i)+1, 'Color', clr(i,:), 'LineWidth', 5, 'Alpha', 1)
    end

    figure
    set(gcf, 'WindowState', 'maximized');
    imshow(rot90(cor, 2), [])
    for i = 1:5
        yline(sli(i)+1, 'Color', clr(i,:), 'LineWidth', 5, 'Alpha', 1)
    end

end

% Figure 1d: Waveforms
if strcmp(fig, 'Waveforms')

    load('20260429_J/TS_J_1_LICA.mat', 'ts_phs', 'TR', 'TE')

    VENC = 50;

    [NSli, NCph] = size(ts_phs);

    ts_vel = ts_phs ./ pi * VENC;

    t = ((1:NCph) * TR) + TE;

    clr = [0.0902 0.4667 0.7019  % Blue
           0.9608 0.4980 0.1373  % Orange
           0.2706 0.6275 0.3333  % Green
           0.9412 0.2314 0.1255  % Red
           0.6000 0.3020 0.6392  % Purple
          ];

    figure
    set(gcf, 'WindowState', 'maximized');
    legpd = cell(NSli, 1);
    hold on
    for i = 1:NSli
        plot(t, ts_vel(i,:), 'Color', clr(i,:), 'LineStyle', '-', 'LineWidth', 3, 'Marker', '.', 'MarkerSize', 18);
        legpd{i} = append('Slice ', string(i));
    end
    legend(legpd, 'Location', 'northwest');
    legend('boxoff')
    xlabel('Time (ms)');
    ylabel('Velocity (cm/s)');
    xlim([0, 220])
    pbaspect([1.1,1,1])
    fontsize(36, 'points')
    ax = gca;
    ax.LineWidth = 4.0;
    box on

end

% Figure 2: PTT Methods
if strcmp(fig, 'PTT')

    load('20260429_J/TS_J_1_LICA.mat', 'ts_phs')

    PTTFilterCorr(ts_phs, 1, 0, 80, 'Pearsons', 2);

    PATFilterUpstroke(ts_phs, 1, 2);

    PATFilterTangents(ts_phs, 1, 20, 80, [], 1, 2);

    PATFilterTangents(ts_phs, 1, 20, 80, 30, 1, 2);

end

% Figure S3: TTF Methods Example
if strcmp(fig, 'TTF')

    load('20260317_B/TS_B_3_LICA.mat', 'ts_phs')

    PATFilterTangents(ts_phs, 1, 20, 80, [], 1, 3);

    PATFilterTangents(ts_phs, 1, 20, 80, 30, 1, 3);

end

% Figure S(TEMP)(B): TTU Outlier
if strcmp(fig, 'TTU')

    load('20260415_G/TS_G_4_RICA.mat', 'ts_phs')

    PATFilterUpstroke(ts_phs, 1, 3);

end

% Figure S(TEMP): TTF Sliding Window Sensitivity
if strcmp(fig, 'Window')

    win = 5:5:55;

    vessel = {'LICA', 'RICA'};
    
    clr = [                       % (NPar, 3)
        0.0000, 0.4470, 0.7410;   % Blue
        0.8500, 0.3250, 0.0980;   % Orange
        0.9290, 0.6940, 0.1250;   % Yellow
        0.4940, 0.1840, 0.5560;   % Purple
        0.4660, 0.6740, 0.1880;   % Green
        0.3010, 0.7450, 0.9330;   % Cyan
        0.6350, 0.0780, 0.1840;   % Dark red
        0.0000, 0.0000, 0.0000;   % Black
        1.0000, 0.0000, 1.0000;   % Magenta
        0.5000, 0.5000, 0.5000];  % Grey
    
    direc = {'20260306_A', '20260317_B', '20260320_C', ...
             '20260327_D', '20260401_E', '20260409_F', ...
             '20260415_G', '20260416_1_H', '20260416_2_I', ...
             '20260429_J'};

    NPar = length(direc);
    NVes = length(vessel);
    NWin = length(win);

    for i = 1:NPar
        for j = 1:NVes
            for k = 1:NWin
                load(fullfile(direc{i}, 'Supporting_Information', ['PWV_' direc{i}(end) '_' vessel{j} '_' num2str(win(k)) 'pc.mat']), 'pwv', 'Method', 'PrePro')
                if i == 1 && j == 1 && k == 1
                    [NRep, ~, ~] = size(pwv);
                    pwv_load = zeros(NPar, NVes, NWin, NRep);
                end
                pwv_load(i,j,k,:) = pwv(:, strcmp(Method, 'TTF Sliding'), strcmp(PrePro, 'Filtered'));
            end
        end
    end
    pwv = pwv_load; %(NPar NVes NWin NRep)

    pwv_mn = squeeze(mean(mean(pwv, 2), 4)); %(NPar NWin)
    pwv_sd = squeeze(std(mean(pwv, 2), [], 4)); %(NPar NWin)
    pwv_cv = pwv_sd ./ pwv_mn * 100; %(NPar NWin)

    x = (1:NWin) - 0.5;
    ybd = [5,14];
    jtr = [0.15,0.12];
    figure;
    set(gcf, 'WindowState', 'maximized');
    hold on
    for i = 1:NWin
        boxplot(pwv_mn(:,i), 'Position', x(i), 'Colors', 'k', 'Whisker', inf, 'Width', 0.5)
        set(findobj(gca,'Tag','Upper Whisker'),'LineStyle','-')
        set(findobj(gca,'Tag','Lower Whisker'),'LineStyle','-')
        set(findobj(gca,'Type','Line'),'LineWidth', 2)
    end
    x_bs = zeros(NPar, NWin);
    for i = 1:NWin
        x_bs(:,i) = BeeSwarm(max(min(pwv_mn(:,i), ybd(2)), ybd(1)), x(i), jtr(1), jtr(2));
        for j = 1:NPar
            scatter(x_bs(j,i), max(min(pwv_mn(j,i), ybd(2)), ybd(1)), 120, clr(j,:), 'filled')
        end
    end
    xticks(x)
    xticklabels(arrayfun(@num2str, win, 'UniformOutput', false))
    xlim([0, NWin])
    xlabel('Sliding Sub-region (%)')
    ylabel('Mean PWV (m/s)')
    ylim(ybd)
    fontsize(28, 'points')
    ax = gca;
    ax.LineWidth = 3.0;
    pbaspect([1.3,1,1]);
    box on

    ybd = [0,20];
    jtr = [0.3,0.12];
    figure;
    set(gcf, 'WindowState', 'maximized');
    hold on
    for i = 1:NWin
        boxplot(pwv_cv(:,i), 'Position', x(i), 'Colors', 'k', 'Whisker', inf, 'Width', 0.5)
        set(findobj(gca,'Tag','Upper Whisker'),'LineStyle','-')
        set(findobj(gca,'Tag','Lower Whisker'),'LineStyle','-')
        set(findobj(gca,'Type','Line'),'LineWidth', 2)
    end
    x_bs = zeros(NPar, NWin);
    for i = 1:NWin
        x_bs(:,i) = BeeSwarm(max(min(pwv_cv(:,i), ybd(2)), ybd(1)), x(i), jtr(1), jtr(2));
        for j = 1:NPar
            scatter(x_bs(j,i), max(min(pwv_cv(j,i), ybd(2)), ybd(1)), 120, clr(j,:), 'filled')
        end
    end
    xticks(x)
    xticklabels(arrayfun(@num2str, win, 'UniformOutput', false))
    xlim([0, NWin])
    xlabel('Sliding Sub-region (%)')
    ylabel('PWV Coefficient of Variation (%)')
    ylim(ybd)
    fontsize(28, 'points')
    ax = gca;
    ax.LineWidth = 3.0;
    pbaspect([1.3,1,1]);
    box on

end
