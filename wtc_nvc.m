
% Config and paths 

clc;clear; close all
clc;clear; close all

cd('/Users/binitakc/Library/CloudStorage/OneDrive-UTArlington/2026/01_Projects/CAR_30-150min/preproc_csv/run_1216')
save_dir = '/Users/binitakc/Library/CloudStorage/OneDrive-UTArlington/2026/01_Projects/CAR_30-150min/wtc_outputs/mine';


%% load signals and plot MAP / rSO2 

a = importdata('r338_wtcdata.csv');

filenamee = 'r338';     
sampf = 1/5;

end_hr   = 24;                   
start_hr = 0; 

startscale = 20;      % min
endscale   = 150;     % min

fsz = 20;

if ~exist(save_dir, 'dir'), mkdir(save_dir); end
tag = sprintf('%s_%d-%dh', filenamee, start_hr, end_hr);     

dataa = a.data;
a_l = size(dataa, 1);
tsec = (1:a_l)' / sampf;

t_file = dataa(:,1);
map = dataa(:,2);
rso2 = dataa(:,3);
t_hr = tsec./3600;

figure
subplot(211)
plot(t_hr,map)
ylabel("mmHg")
title("MAP")

subplot(212)
plot(t_hr,rso2)
ylabel("%")
xlabel("Time (hour)")
title("rso2")

%% PSD check (Welch) & band limits 

win = 8192;
f1 = 1/(startscale*60);
f2 = 1/(endscale*60);

[Pxx,f] = pwelch(map, hamming(win), win/2, win, sampf);
[Pyy,~] = pwelch(rso2, hamming(win), win/2, win, sampf);

f_mhz = f *1000;
figure; loglog(f_mhz, Pxx, f_mhz, Pyy); hold on
xline([f2*1000 f1*1000], 'k--', 'LineWidth', 2);
grid on
xlabel('Frequency (mHz)'); ylabel('PSD'); legend('map','rso2')
title("PSD with log frequency axis")
set(gca,'fontsize',fsz,'fontweight','b')

figure; 
loglog(f_mhz, Pxx, f_mhz, Pyy); hold on
xline([f2*1000 f1*1000], 'k--', 'LineWidth', 2);
fpos = f_mhz(f_mhz > 0); 
p = floor(log2(min(fpos))) : ceil(log2(max(fpos)));
set(gca, 'XTick', 2.^p, 'XTickLabel', compose('%g', 2.^p));
xlim(2.^[p(1) p(end)]);
grid on
xlabel('Frequency (mHz)'); ylabel('PSD'); legend('map','rso2')
title("PSD with linear frequency axis")
set(gca,'fontsize',fsz,'fontweight','b')
% % exportgraphics(gcf, 'simul_pwelch_log2.png', 'Resolution', 300);


%% Run wavelet coherence (WTC)

cd('/Users/binitakc/Library/CloudStorage/OneDrive-UTArlington/2026/01_Projects/WTC_NVC');
close all

d1 = [tsec,map];
d2 = [tsec,rso2];

figure
[Rsq, period_CAR, scale_min, coi_CAR, wtcsig_CAR, aWxy_CAR, t_CAR] = wtc_fs_hour(map,rso2,sampf,startscale,endscale,'MakeFigure',1);
set(gca,'fontsize',20,'fontweight','b')

%% Plot WTC map — coherence, phase arrows & COI

close all;
makePlot = 1;
if makePlot
    ArrowDensity = [30 30];
    ArrowSize = 1;
    ArrowHeadSize = 1;
    ad = mean(ArrowDensity);                       % 30
    ArrowSize     = ArrowSize     * 30*0.03 / ad;  % -> 0.03 for density 30
    ArrowHeadSize = ArrowHeadSize * 120   / ad;    % -> 4    for density 30

    pcol = period_CAR(:);   ccol = coi_CAR(:);
    

    figure('Color','w','Position',[50 50 600 400]);

    yt = 2.^(fix(log2(min(pcol))):fix(log2(max(pcol))));

    H = imagesc(t_CAR,log2(pcol),Rsq);
    set(gca,'clim',[0 1])

    set(gca,'YLim',log2([min(pcol),max(pcol)]),...
        'YDir','reverse','layer','top',...
        'YTick',log2(yt(:)),...
        'YTickLabel',num2str(round(yt./sampf/60,1)'),'layer','top');
        ylabel('Period (min)');
        xlabel('Time (hour)')
    hold on

    colormap(jet);  cb = colorbar;  cb.Label.String = 'Coherence';

    aaa = aWxy_CAR;
    aaa(Rsq<.5) = NaN;

    phs_dt=round(length(t_CAR)/ArrowDensity(1)); 
    tidx=max(floor(phs_dt/2),1):phs_dt:length(t_CAR);
    phs_dp=round(length(pcol)/ArrowDensity(2)); 
    pidx=max(floor(phs_dp/2),1):phs_dp:length(pcol);
    phaseplot(t_CAR(tidx),log2(pcol(pidx)),aaa(pidx,tidx),ArrowSize,ArrowHeadSize);

    if ~all(isnan(wtcsig_CAR))
            [c,h] = contour(t_CAR,log2(pcol),wtcsig_CAR,[1 1],'k');
            set(h,'linewidth',2)
    end
    
        %suptitle([sTitle ' coherence']);
        dt = median(diff(t_CAR));
        tt=[t_CAR([1 1])-dt*.5;t_CAR;t_CAR([end end])+dt*.5];
        hcoi=fill(tt,log2([pcol([end 1]); ccol; pcol([1 end])]),'w');
        set(hcoi,'alphadatamapping','direct','facealpha',.5)
        hold off
        title(sprintf("%s WTC map",filenamee))
        set(gca,'FontSize',fsz,'FontWeight','bold')

end

%% Save WTC outputs (.mat)

period = period_CAR;       % samples
scale  = scale_min;        % min
coi    = coi_CAR;           % samples
wtcsig = wtcsig_CAR;
aWxy   = aWxy_CAR;
t_hr   = t_CAR;

save(fullfile(save_dir, [filenamee '_wtc.mat']), ...
     'Rsq','period','scale','coi','wtcsig','aWxy','t_hr','sampf', '-v7.3');

fprintf('Saved %s_wtc.mat\n', filenamee);

%% Significance mask, phase partition & tiSC 

sig95=wtcsig_CAR;
sig95(find(sig95< 1)) = 0;      
sig95(find(sig95>=1)) = 1;

aWxy1=aWxy_CAR;

coi1=coi_CAR(:);

period1=period_CAR(:);

inside = period1(:) <= coi1(:)'; 

% dividing into 4 quadrants
pha_inp = ones(size(aWxy1));               
pha_inp(find(abs(aWxy1)>pi/4)) = 0;

pha_anti = ones(size(aWxy1));             
pha_anti(find(abs(aWxy1)< pi*3/4)) = 0;

cone1 = ones(size(sig95));
for i = 1:length(coi1)
    cone1(find(period1>coi1(i)),i) = nan;
end

Ns = sum(inside, 2);                              
tiSC_all  = 100 * sum(sig95 & inside,              2) ./ Ns;
tiSC_inp  = 100 * sum(sig95 & inside & pha_inp,   2) ./ Ns;
tiSC_anti = 100 * sum(sig95 & inside & pha_anti, 2) ./ Ns;
period_min = period1 / sampf / 60;

%% Plot tiSC (significant coherence vs period)

c_all  = [0.9290 0.6940 0.1250];   % orange
c_inp  = [0.3010 0.7450 0.9330];   % light blue
c_anti = [0.4940 0.1840 0.5560];   % purple

figure('Color','w','Position',[100 100 320 900]);
hold on; box on; grid on; grid minor;

plot(tiSC_all,  period_min, 'LineWidth', 2.5, 'Color', c_all);
plot(tiSC_inp,  period_min, 'LineWidth', 2.5, 'Color', c_inp);
plot(tiSC_anti, period_min, 'LineWidth', 2.5, 'Color', c_anti);

Yt = 2.^(ceil(log2(min(period_min))):floor(log2(max(period_min))));

set(gca, 'YScale','log', 'YDir','reverse', ...
         'YTick', Yt, 'YTickLabel', string(Yt), ...
         'FontWeight','b', 'FontSize', 12, 'Layer','top');     
 ylim([min(period_min) max(period_min)]);
 xlim([0 max([tiSC_all; 1])*1.05]);

title('tiSC (%)', 'FontWeight','b');
ylabel('Period (min)'); 
xlabel('%')
legend({'All Phase','In-Phase','Anti-Phase'}, 'Location','north');
hold off;
yregion(startscale, endscale, 'FaceColor', [1 0 0], 'FaceAlpha', 0.08, 'HandleVisibility', 'off');
set(gca,'fontsize',fsz,'fontweight','bold')


%% Compute & plot trSC (significant coherence vs time) 

win_min    = [];       

band = (period_min >= startscale) & (period_min <= endscale);   
fprintf('Scale band %.2f–%.2f min: %d of %d scales\n', startscale, endscale, sum(band), numel(band));

sigB  = logical(sig95(band,:));          % S' x T significant pix
insB  = inside(band,:);                  % S' x T inside COI
inpB  = logical(pha_inp(band,:));
antB  = logical(pha_anti(band,:));

T = size(sigB, 2);
if isempty(win_min)
    edges = 1:T+1;                                   % every column is its own interval
else
    w = round(win_min*60*sampf);                     % samples per interval
    edges = 1:w:T+1;  if edges(end) ~= T+1, edges(end+1) = T+1; end
end
K = numel(edges) - 1;

trsc_all = nan(K,1); trsc_inp = nan(K,1); trsc_anti = nan(K,1); t_k = nan(K,1);
for k = 1:K
    cols  = edges(k):edges(k+1)-1;
    valid = insB(:,cols);                            % only count pixels inside the COI
    nk    = nnz(valid);                              % = N_k x S' when nothing is excluded
    % t_k(k) = mean(cols) / sampf / 3600; 
    t_k(k) = mean(t_file(cols));
    if nk == 0, continue; end
    trsc_all(k)  = 100 * nnz(sigB(:,cols) & valid)           / nk;
    trsc_inp(k)  = 100 * nnz(sigB(:,cols) & valid & inpB(:,cols)) / nk;
    trsc_anti(k) = 100 * nnz(sigB(:,cols) & valid & antB(:,cols)) / nk;
                 % interval centre, hours
end

figure('Color','w','Position',[100 100 1000 350]); hold on; grid on; box on
plot(t_k, trsc_all,  '-', 'LineWidth', 2, 'Color', [0.9290 0.6940 0.1250]);
plot(t_k, trsc_inp,  '-', 'LineWidth', 2, 'Color', [0.3010 0.7450 0.9330]);
plot(t_k, trsc_anti, '-', 'LineWidth', 2, 'Color', [0.4940 0.1840 0.5560]);
xlabel('Time (hr)'); ylabel('trSC (%)'); ylim([0 100]);
title(sprintf('%s trSC (%d–%d min)',filenamee, startscale, endscale));
legend({'All Phase','In-Phase','Anti-Phase'}, 'Location','best');
set(gca,'FontWeight','b','FontSize',fsz)

%% Save trSC & tiSC (.csv) 

if ~exist(save_dir,'dir'), mkdir(save_dir); end

trsc_tbl = table(t_k*60, trsc_all, trsc_inp, trsc_anti, ...
    'VariableNames', {'time_min','all_phase','in_phase','anti_phase'});
writetable(trsc_tbl, fullfile(save_dir, sprintf('trSC_%s.csv', filenamee)));

tisc_tbl = table(period_min, tiSC_all, tiSC_inp, tiSC_anti, ...
    'VariableNames', {'period_min','all_phase','in_phase','anti_phase'});
writetable(tisc_tbl, fullfile(save_dir, sprintf('tiSC_%s.csv', filenamee)));

fprintf('Saved trSC_%s.csv (%d rows) and tiSC_%s.csv (%d rows)\n', ...
        filenamee, height(trsc_tbl), filenamee, height(tisc_tbl));
