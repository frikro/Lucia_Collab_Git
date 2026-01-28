function [VBM,stats_total]= stats_tissue_weighted_LC
%% running the VBMs for the harmonized images
% is there a link between voxel-level SN integrity and cognition/pathology?
% We prepare the data and then run a model that loops through the different
% conditions and subsets (DELCODE, old, young, PD) and returns the
% significant results, which we will need to check manually
%% setting global variables
cd(fileparts(which('stats_tissue_weighted_LC.m')))
switch detectOS
    case 'ubuntu'
    case 'centos'
        vbmdir='/DataTempVolatile/Friedrich/results/Data/harmonized/VBM_tissue_weighted';
        plotdir=fullfile('/storage/DataTempVolatile/Friedrich/calculate_data_nix');

    case 'macos'
        plotdir=fullfile(matlabdrive,'/MB/harmonization_analyses/plot_new_SN_contrast');
        corrected=readtable('long_combined_Max_harmonized.csv');

    case 'nix'
        vbmdir='/DataTempVolatile/Friedrich/results/Data/harmonized/VBM_tissue_weighted';
        plotdir=fullfile('/Users/friedrich/PycharmProjects/Lucia_Collab_Git/plots');
end
% load corrected.mat
indep={'Volume_diag','LC_contrast_pons_MB_diag'};
corrected.diag(corrected.diag==1)=0;
corrected.diag(corrected.diag==1)=0;
corrected.impaired=NaN(height(corrected),1);
corrected.impaired(corrected.diag>2)=1;
corrected.impaired(corrected.diag<3)=0;
corrected.Hippocampus=corrected.Left_Hippocampus+corrected.Right_Hippocampus;
overallsn={'LC_max','LC_med','LC_vol'};
%% DELCODE

indepscans=cellfun(@(x)mydir('/DataTempVolatile/Friedrich/results/Data/harmonized/tissue_weighted_pons',x,1),{'smwc0','wap'},'UniformOutput',false);


if ~isempty(indepscans{1})
    [~,subs]=cellfun(@fileparts,indepscans{1},'UniformOutput',false);
    % subs=cellfun(@(x)x(5:end),subs,'UniformOutput',false);
    for a=1:length(subs)
        if contains(subs{a},'LC')
            subs{a}=subs{a}(16:20);
        else
            subs{a}=subs{a}(16:24);
        end
    end
    corrected=corrected(subs,:);
    for a=1:length(indepscans)
        order=NaN(height(corrected),1);
        for b=1:length(corrected.Row)
            idx=find(contains(indepscans{a},corrected.Row{b}));
            if ~isempty(idx)
                order(b)=find(contains(indepscans{a},corrected.Row{b}));
            end
        end
        indepscans{a}=indepscans{a}(order);
    end
end
csfvals=corrected.Properties.VariableNames(contains(corrected.Properties.VariableNames,'CSF_'));
dep=unique([{'diag','LC_vol','abeta','tau','age','dprime','NPT_global_score','edyears',...
    'sex','edbin','SN_med_ratio_pons_adjusted','mmstot','tmtba', 'cervfg','vfatot','wmslm1b','sdmtpct','clockdw','clockcpy',...
    'adccmdct','adccmdet','cercp','adasrlct','adcprtot','adcsl','gntcpct','gntcrt',...
    'pfekgrt','pfeikgrt','mmstot','faqtot','gdstot','cdrglobal','rbdtot','packyrsf',...
    'smoendat','pctcfrg','adcprtot_2','pacc5','AD11SUM','AD13SUM','adcprtot_2',...
    'npiqtot','fcstot','ptauMeanConcentration_pg_ml_','nflMeanConcentration_pg_ml_',....
    'leq','lsns','pase','npiqtot','EXEC','LAN','MEM','WM','VIS','impaired','Hippocampus','diag','LC_vol','age','dprime','NPT_global_score','edyears',...
    'sex','SN_med_ratio_pons_adjusted','mmstot','pacc5','npiqtot','EXEC','LAN','MEM','WM','VIS','Hippocampus','EstimatedTotalIntraCranialVol'},csfvals]);
covars={'age','sex','EstimatedTotalIntraCranialVol'};
if ~isempty(indepscans{1})
    DELCODE=automatize_SPM_model_estimation(vbmdir,indep,[dep,overallsn],covars,indepscans,corrected,'DELCODE');
end
combined=automatize_linear_models_anova(plotdir,overallsn,[dep,overallsn],covars,corrected,'DELCODE');

%combined=[DELCODE_lm,DELCODE_lm_stats];


combined_pvals=cell(length(combined),1);
for a=1:length(combined)
    tmp= combined{a,2};
    if isnumeric(tmp)
        combined_pvals{a}=tmp;
    else
        if contains(tmp,'r²')
            combined_pvals{a}=str2double(tmp(3:strfind(tmp,'r²')-1));
        else
            combined_pvals{a}=str2double(tmp(3:end));
        end
    end
end
combined=[combined,combined_pvals];

combined_med=combined(contains(combined(:,1),'LC_med'),:);
combined_vol=combined(contains(combined(:,1),'LC_vol'),:);
med_tmp=fdr_BH(cell2mat(combined_med(:,3)),0.05,false)';
for a=1:length(med_tmp)
    if isnumeric(combined_med{a,2})
        combined_med{a,2}=['p=',num2str(combined_med{a,2}),', q=',num2str(med_tmp(a))];
    else
        combined_med{a,2}=[combined_med{a,2},', q=',num2str(med_tmp(a))];
    end
end

vol_tmp=fdr_BH(cell2mat(combined_vol(:,3)),0.05,false)';
for a=1:length(med_tmp)
    if isnumeric(combined_vol{a,2})
        combined_vol{a,2}=['p= ',num2str(combined_vol{a,2}),', q=',num2str(vol_tmp(a))];
    else
        combined_vol{a,2}=[combined_vol{a,2},', q=',num2str(vol_tmp(a))];
    end
end
combined=[combined_vol;combined_med];
for a=1:length(DELCODE_lm)
    idx=contains(combined(:,1),DELCODE_lm{a});
    if sum(idx)==1
        DELCODE_lm_stats{a}=combined(idx,2);
    elseif sum(idx)>1
        error('found 2 options, recheck!')
    end
end
%% DELCODE only healthy contrast MD

indepscans=cellfun(@(x)mydir('/DataTempVolatile/Friedrich/results/Data/harmonized/tissue_weighted_pons',x,1),{'smwc0','wap'},'UniformOutput',false);


if ~isempty(indepscans{1})
    [~,subs]=cellfun(@fileparts,indepscans{1},'UniformOutput',false);
    % subs=cellfun(@(x)x(5:end),subs,'UniformOutput',false);
    for a=1:length(subs)
        if contains(subs{a},'LC')
            subs{a}=subs{a}(16:20);
        else
            subs{a}=subs{a}(16:24);
        end
    end
    corrected=corrected(subs,:);
    for a=1:length(indepscans)
        order=NaN(height(corrected),1);
        for b=1:length(corrected.Row)
            idx=find(contains(indepscans{a},corrected.Row{b}));
            if ~isempty(idx)
                order(b)=find(contains(indepscans{a},corrected.Row{b}));
            end
        end
        indepscans{a}=indepscans{a}(order);
    end
end

dep=unique({'diag','LC_vol','abeta','tau','age','dprime','NPT_global_score','edyears',...
    'sex','edbin','SN_med_ratio_pons_adjusted','mmstot','tmtba', 'cervfg','vfatot','wmslm1b','sdmtpct','clockdw','clockcpy',...
    'adccmdct','adccmdet','cercp','adasrlct','adcprtot','adcsl','gntcpct','gntcrt',...
    'pfekgrt','pfeikgrt','mmstot','faqtot','gdstot','cdrglobal','rbdtot','packyrsf',...
    'smoendat','pctcfrg','adcprtot_2','pacc5','AD11SUM','AD13SUM','adcprtot_2',...
    'npiqtot','fcstot','ptauMeanConcentration_pg_ml_','nflMeanConcentration_pg_ml_',....
    'leq','lsns','pase','npiqtot','EXEC','LAN','MEM','WM','VIS','impaired','Hippocampus'});
% dep=unique({'diag','LC_vol','age','dprime','NPT_global_score','edyears',...
% 'sex','SN_med_ratio_pons_adjusted','mmstot','pacc5','npiqtot','EXEC','LAN','MEM','WM','VIS','Hippocampus'});
% covars={'age','sex','EstimatedTotalIntraCranialVol'};
if ~isempty(indepscans{1})
    DELCODE_MD=automatize_SPM_model_estimation(vbmdir,indep,[dep,overallsn],covars,indepscans,corrected(corrected.site_id==10&corrected.diag==1,:),'DELCODE',1);
end

[DELCODE_lm_MD,DELCODE_lm_stats_MD]=automatize_linear_models_anova(plotdir,overallsn(2),[dep,overallsn],covars,corrected(corrected.siteid==10&corrected.diag==0,:),'DELCODE');

%% DELCODE - controlling also for diagnostic group
for a=1:length(overallsn)
    corrected.(overallsn{a})(mymad(corrected.(overallsn{a})))=NaN;
end
indepscans=cellfun(@(x)mydir('/DataTempVolatile/Friedrich/results/Data/harmonized/tissue_weighted_pons',x,1),{'smwc0','wap'},'UniformOutput',false);


if ~isempty(indepscans{1})
    [~,subs]=cellfun(@fileparts,indepscans{1},'UniformOutput',false);
    % subs=cellfun(@(x)x(5:end),subs,'UniformOutput',false);
    for a=1:length(subs)
        if contains(subs{a},'LC')
            subs{a}=subs{a}(16:20);
        else
            subs{a}=subs{a}(16:24);
        end
    end
    corrected=corrected(subs,:);
    corrected(isoutlier(corrected.LC_vol),:)=[];
    for a=1:length(indepscans)
        order=NaN(height(corrected),1);
        for b=1:length(corrected.Row)
            idx=find(contains(indepscans{a},corrected.Row{b}));
            if ~isempty(idx)
                order(b)=find(contains(indepscans{a},corrected.Row{b}));
            end
        end
        indepscans{a}=indepscans{a}(order);
    end
end

covars={'age','sex','EstimatedTotalIntraCranialVol'};
if ~isempty(indepscans{1})
    DELCODE_diag=automatize_SPM_model_estimation(vbmdir,indep,dep,[covars,'diag'],indepscans,corrected,'DELCODE_diag',1);
end
[DELCODE_lm_diag,DELCODE_lm_diag_stats]=automatize_linear_models_anova(plotdir,overallsn,[dep,overallsn],[covars,'diag'],corrected,'DELCODE_diag');
%% DELCODE - controlling also for hippocampal volume
for a=1:length(overallsn)
    corrected.(overallsn{a})(mymad(corrected.(overallsn{a})))=NaN;
end
indepscans=cellfun(@(x)mydir('/DataTempVolatile/Friedrich/results/Data/harmonized/tissue_weighted_pons',x,1),{'smwc0','wap'},'UniformOutput',false);


if ~isempty(indepscans{1})
    [~,subs]=cellfun(@fileparts,indepscans{1},'UniformOutput',false);
    % subs=cellfun(@(x)x(5:end),subs,'UniformOutput',false);
    for a=1:length(subs)
        if contains(subs{a},'LC')
            subs{a}=subs{a}(16:20);
        else
            subs{a}=subs{a}(16:24);
        end
    end
    corrected=corrected(subs,:);
    corrected(isoutlier(corrected.LC_vol),:)=[];
    for a=1:length(indepscans)
        order=NaN(height(corrected),1);
        for b=1:length(corrected.Row)
            idx=find(contains(indepscans{a},corrected.Row{b}));
            if ~isempty(idx)
                order(b)=find(contains(indepscans{a},corrected.Row{b}));
            end
        end
        indepscans{a}=indepscans{a}(order);
    end
end
if ~isempty(indepscans{1})
    DELCODE=automatize_SPM_model_estimation(vbmdir,indep,dep,[covars,'diag'],indepscans,corrected,'DELCODE_diag',1);
end
[DELCODE_lm_hcvol,DELCODE_lm_hcvol_stats]=automatize_linear_models_anova(plotdir,overallsn,[dep,overallsn],[covars,'Hippocampus'],corrected,'DELCODE_hippocampus');

%% putting the data into a nice format
if exist('DELCODE','var')~=0
    VBM=[DELCODE;pd_hc;PD_only;fallyprideres];
else
    VBM={};
end

% stats_total=cell2table([[DELCODE_lm;pd_hc_lm;PD_only_lm;young_old_lm],...
%     [DELCODE_lm_stats;pd_hc_lm_stats;PD_only_lm_stats;young_old_lm_stats]],'VariableNames',{'test','p_value'});
stats_total=cell2table([[DELCODE_lm;pd_hc_lm;PD_only_lm;DELCODE_lm_diag;DELCODE_lm_hcvol],...
    [DELCODE_lm_stats;pd_hc_lm_stats;PD_only_lm_stats;DELCODE_lm_diag_stats;DELCODE_lm_hcvol_stats]],'VariableNames',{'test','p_value'});

writetable(stats_total,'stats_tissue_weighted_final.xlsx')



if exist('DELCODE','var')~=0
    writecell(VBM,'VBM_globale.xlsx')
end
end