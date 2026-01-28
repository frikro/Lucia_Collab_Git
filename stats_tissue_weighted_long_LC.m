  function [vbm,lm]=stats_tissue_weighted_long_LC
%STATS_TISSUE_WEIGHTED_V3 Summary of this function goes here
%   Detailed explanation goes here
cd(fileparts(which('stats_tissue_weighted_LC.m')))

switch detectOS
    case 'ubuntu'
    case 'centos'
        vbmdir='/DataTempVolatile/Friedrich/results/Data/longitudinal_unharmonized/VBM';
        plotdir=fullfile('/DataTempVolatile/Friedrich/MATLAB-Drive/MB/Longitudinal/stats/plots');
        load('/DataTempVolatile/Friedrich/MATLAB-Drive/MB/Longitudinal/data/longitudinal_complete.mat')

    case 'macos'
        plotdir=fullfile(matlabdrive,'MB/Longitudinal/stats/plots');
        load longitudinal_complete.mat

    case 'nix'
        vbmdir='/storage/DataTempVolatile/Friedrich/results/Data/longitudinal_unharmonized/VBM';
        plotdir=fullfile('/storage/DataTempVolatile/Friedrich/MATLAB-Drive/MB/Longitudinal/stats/plots');
       load('/DataTempVolatile/Friedrich/MATLAB-Drive/MB/Longitudinal/data/longitudinal_complete.mat')

end
demog=demo;
% long=convert_long_to_list(long);% load corrected.mat

snfactorsvbm={'SN_Volume','SN_contrast'};%that's the 


overallsn={'LC_vol','LC_con','LC_max'};

factors=unique([overallsn,{...
    'ratio_Abeta42_40','totaltau','aprime','sex','mmstot', ...
    'diag','mmstot','pacc5','AD11SUM','AD13SUM',...
'fcstot','PASE_Score','nflMeanConcentration_pg_ml_',...
'abeta_bin','tau_bin','edyears','age'}]);

switch detectOS
    case 'centos'
        indepscans=cellfun(@(x)mydir('/DataTempVolatile/Friedrich/results/Data/longitudinal_unharmonized/smoothed',x,1),{'mwc','wap'},'UniformOutput',false);
    case 'nix'
        indepscans=cellfun(@(x)mydir('/storage/DataTempVolatile/Friedrich/results/Data/longitudinal_unharmonized/smoothed',x,1),{'mwc','wap'},'UniformOutput',false);

end

data=readtable('long_combined_Max_harmonized.csv');
data.subject=data.Subject;
data=data(~isnan(data.LC_max),:);
noveltyscans=mydir('/storage/DataTempVolatile/Friedrich/final/FADE_long',[],1);

%% amyloid_tau_baseline
data.amyl_bl=NaN(height(data),1);
data.amyl_bl(data.ratio_Abeta42_40>0.08)=1;
data.amyl_bl(data.ratio_Abeta42_40<0.08)=0;
data.tau_bl=NaN(height(data),1);

data.tau_bl(data.totaltau<510.7)=1;
data.tau_bl(data.totaltau>510.7)=0;
factors=[factors,'amyl_bl','tau_bl'];
%% find subjects here who have 3+ time points 

unisubs=unique(data.subject);
subn=arrayfun(@(x)sum(strcmp(data.subject,x)),unisubs);
remsubs=unisubs(subn>2);

%% Verio

rem=data.diag<3&data.scannerid==1;
veriodata=data(rem,:);
veriodata=clean_variable(veriodata,'LC_vol');
veriodata=clean_variable(veriodata,'LC_med');
veriodata=sortrows(veriodata,'time_days');

if exist('indepscans','var')>0
        % faderes=estimate_longitudinal_models_V2(vbmdir,{overallsn},{'novelty'},veriodata,{noveltyscans},'novelty');
    veriores=estimate_longitudinal_models_V2(vbmdir,factors,snfactorsvbm,veriodata,indepscans,'verio_complete');
end
verio_lm=automatize_linear_models_anova_long(plotdir,[factors,'time'],overallsn,veriodata,'verio_complete');
plot_all_subs(veriodata,plotdir,overallsn,'verio_complete')
if ~strcmp(detectOS,'macos')
noveltyres=estimate_longitudinal_models_V2(vbmdir,overallsn,{'novelty'},veriodata,{noveltyscans},'novelty');
end

%% diag
subidx=zeros(height(data),1);
for a=1:length(remsubs)
    subidx(data.sub==remsubs(a))=1;
end
rem=data.time_bin<4;
diagdata=data(rem,:);
diagdata=detect_outliers(diagdata);
diagdata.developed_MCI=[];
diagdata.developed_ADD=[];
if exist('indepscans','var')>0
    diag=estimate_longitudinal_models_V2(vbmdir,{'diag','time'},snfactorsvbm,diagdata,indepscans,'diag');
end
diag_lm=automatize_linear_models_anova_long(plotdir,{'diag','time'},overallsn,diagdata,'diag');

%% run a few subjects through the 7 years

verylongdata=data(contains(data.subject,subject(data.time_bin>6))&data.diag<3&data.time_bin<8,:);
unitimes=unique(verylongdata.time_bin);
verylongdata(verylongdata.time_bin>7,:)=[];
for a=1:length(overallsn)
    for b=1:length(unitimes)
        idx=verylongdata.time_bin==unitimes(b);
        tmpdata=verylongdata(idx,:);
        tmpdata.(overallsn{a})(mymad(tmpdata.(overallsn{a})))=NaN;
       verylongdata(idx,:)=tmpdata;
    end
end
if exist('indepscans','var')>0
verylong_t7=estimate_longitudinal_models_very_long(vbmdir,{'time'},snfactorsvbm,verylongdata,indepscans,'verylong_t7');
end
verylong_t7_lm=automatize_linear_models_anova_very_long(plotdir,{'time'},overallsn,verylongdata,'verylong_t7');

%% run a few subjects through all 8 years
verylongdata=data(contains(subject,subject(data.time_bin>6))&data.diag<3,:);
unitimes=unique(verylongdata.time_bin);
verylongdata(verylongdata.time_bin>8,:)=[];
for a=1:length(overallsn)
    for b=1:length(unitimes)
        idx=verylongdata.time_bin==unitimes(b);
        tmpdata=verylongdata(idx,:);
        tmpdata.(overallsn{a})(mymad(tmpdata.(overallsn{a})))=NaN;
       verylongdata(idx,:)=tmpdata;
    end
end
if exist('indepscans','var')>0
verylong_t8=estimate_longitudinal_models_very_long(vbmdir,{'time'},snfactorsvbm,verylongdata,indepscans,'verylong_t8');
end

verylong_t8_lm=automatize_linear_models_anova_very_long(plotdir,{'time'},overallsn,verylongdata,'verylong_t8');
%% putting it all together
if exist('veriores','var')~=0
vbm=unique([veriores;diag;noveltyres;verylong_t7;verylong_t8]);
else
    vbm={};
end
lm=[verio_lm;diag_lm;verylong_t7_lm;verylong_t8_lm];

writetable(lm,'all_data_new.xlsx','WriteVariableNames',true)
lm=lm(strcmp(lm.Name,'time'),:);
writetable(lm,'all_data_new_only_main_time_effect.xlsx','WriteVariableNames',true)

end

function all_significant=automatize_linear_models_anova_long(plotdir,factors,snind,covars,prefix)
%ESTIMATE_LONGITUDINAL_MODELS_V2 run the model estimations
%   Running the longitudinal model estimations and preprocessing data for
%   running the analyses of interest
%%%%%INPUT
%   - plotdir:      where do we save the VBM?
%   - factors:      the names of the stuff we want to correlate the SN measures to
%   - snind:        SN integrity measures
%   - snindnames    SN indicators names
%   - prefix        prefixes we set before the VBM directory and the plots
%                   to identify the unique analyses
%   - parallel      do we parallelize the analyses?
%%%%%OUTPUT
%   - significant_list:list of all significant correlations


%setting up the covariates for all analyses we will run, will repeat
%this for each independent factor because I don't want to rematch the
%files for every run
if iscell(covars)
    covariates=set_up_covariates_V2(covars,factors);%collecting all relevant data
else
    covariates=covars;

end
covariates.time=covariates.time_days;
varnames=covariates.Properties.VariableNames;
for a=1:width(covariates)
    varname=varnames{a};
    tmp=covariates.(varname);
    if strcmp(varname,'subject')
        continue
    end
    tmp=tmp(~isnan(tmp));
    if strcmp(varname,'sub')||sum(length(unique(tmp)))<6||strcmp(varname,'time_bin')||strcmp(varname,'time_days')
        continue
    end

    covariates.(varname)=myzscore(covariates.(varname));
end

for ind=1:length(snind)%% we here loop through the independet factors contrast and volume
    %grab the relevant indicator name
    tmpsn=snind{ind};

    for var=1:length(factors) %we loop through the dependent factors
        tmpfactor=factors{var}; %taking a temporary dependent variable so we don't get confused
        if strcmp(tmpsn,tmpfactor)
            continue
        end
        %collect the data and make sure we only take the values we are
        %interested in for that factor
        tmp_covs=covariates;
        rem=isnan(tmp_covs.(tmpfactor));
        tmp_covs(rem,:)=[];
        tmpout=fullfile(plotdir,[prefix,'_',tmpsn,'_',tmpfactor]);


        tmp_covs.time_square=tmp_covs.time.*tmp_covs.time;
        if length(unique(tmp_covs.time))==1|| height(tmp_covs)<5
            continue
        end
        %run the statistics and return the significant associations
        %place the linear model here and collect the stats

        for a=1:length(factors)
            varname=factors{a};
            if length(unique(tmp_covs.(varname)))<6&max(tmp_covs.(varname))<10
            else
                if strcmp(varname,'time_days')||contains(varname,'_bin')||contains(varname,'developed_')||strcmp(varname,'diag')
                    continue
                end
                tmp_covs.(varname)=myzscore(tmp_covs.(varname));
            end
            if a==length(factors)
                tmp_covs.time_square=zscore(tmp_covs.time_square);
            end
        end


        tmpsig=calculate_model(tmp_covs,tmpsn,tmpfactor);
        if ~isempty(tmpsig)
            if exist([tmpout,'.svg'],'file')==0
                %plot_data(tmp_covs,tmpsn,tmpfactor,tmpout)
            end
            if exist('significant','var')==0
                significant=tmpsig;
            else
                significant=[significant;...
                    tmpsig];
            end

        end
    end
    if ~exist('significant','var')
        significant={};
    end
    if ind==1
        all_significant=significant;
    else
        all_significant=[all_significant;significant];
    end

end
if exist("all_significant",'var')>0
    all_significant.group=repmat({prefix},height(all_significant),1);
else
    all_significant={};
end
end

function significant=calculate_model(tmp_covs,tmpsn,tmpfactor)
if length(unique(tmp_covs.(tmpfactor)))==1||sum(isnan(tmp_covs.(tmpfactor)))>height(tmp_covs)-5
    significant={};
    return
end
% try
    if strcmp(tmpfactor,'time')
        result=fitlme(tmp_covs,[tmpsn,'~time+(1+time|sub)']);
    elseif strcmp(tmpfactor,'age')||strcmp(tmpfactor,'edyears')||...
            strcmp(tmpfactor,'totaltau')||strcmp(tmpfactor,'ratio_Abeta_42_40')||...
            strcmp(tmpfactor,'nflMeanConcentration_pg_ml_')||strcmp(tmpfactor,'abeta_bin')||strcmp(tmpfactor,'amyl_bl')||strcmp(tmpfactor,'diag')||strcmp(tmpfactor,'developed_ADD')
        result=fitlme(tmp_covs,[tmpsn,'~',tmpfactor,'*time+(1+time|sub)']);
    else
        result=fitlme(tmp_covs,[tmpfactor,'~',tmpsn,'*time+(1+time|sub)']);
    end
        data=dataset2table(result.Coefficients);
        data=data(2:end,:);

% catch ME
%     warning(ME.identifier,'%s',ME.message)
%     significant={};
%     return
% end
%double y axis for continuous factors
data.Row=data.Name;
data.CI=cell(height(data),1);
for a=1:height(data),data.CI{a}=[data.Lower(a),data.Upper(a)];end
    significant=data(:,{'Name','Estimate','pValue','DF','CI'});
         data=data(data.pValue<0.05,:);

if 1%sum(data.pValue<0.05)>0 
    significant.depfactor=repmat({tmpfactor},height(significant),1);
    significant.indepfactor=repmat({tmpsn},height(significant),1);
    significant.n=repmat({[tmpfactor,': ',num2str(sum(~isnan(tmp_covs.(tmpfactor)))),' ',...
    tmpsn,': ',num2str(sum(~isnan(tmp_covs.(tmpsn))))]},height(significant),1);
    significant.Row=[];
else
    significant={};
    
end


end



function plot_data(tmp_covs,tmpsn,tmpfactor,tmpout)

if ~strcmp(tmpfactor,'time') %taking no factor means we only analyze time
    %scannerid is always an ANOVA;
    if sum(rem(tmp_covs.(tmpfactor),1)==0)>width(tmp_covs)/2
        type='ANOVA';

    else
        type='Linear';

    end

else
    type='time';
end

%plotting linear associations
switch type
    case 'Linear'
        f=figure;
        yyaxis left,hold on
        tmp_covs(isnan(tmp_covs.(tmpsn))|isnan(tmp_covs.(tmpfactor)),:)=[];
        scatter(tmp_covs.time_days./365,tmp_covs.(tmpfactor),200,'LineWidth',3)
        coefficients = polyfit(tmp_covs.time_days, tmp_covs.(tmpfactor), 1);
        xFit = linspace(min(tmp_covs.time_days), max(tmp_covs.time_days), 1000);
        yFit = polyval(coefficients , xFit);
        plot(xFit./365,yFit,'LineStyle','-','LineWidth',5)
        xlim([-1 max(tmp_covs.time_days.*1.1)./365])
        ylabel(tmpfactor)
        axdim=ylim;
        yyaxis right
        scatter(tmp_covs.time_days./365,tmp_covs.(tmpsn),200,'LineWidth',2)
        coefficients = polyfit(tmp_covs.time_days, tmp_covs.(tmpsn), 1);
        xFit = linspace(min(tmp_covs.time_days), max(tmp_covs.time_days), 1000);
        yFit = polyval(coefficients , xFit);
        plot(xFit./365,yFit,'LineStyle','-','LineWidth',5)
        xlim([-1 max(tmp_covs.time_days.*1.1)./365])
        ylim(axdim)
        ylabel(tmpsn)
        xlabel('time in years')

        set(gca,'FontSize',40,'LineWidth',5)
        set(f,'Color','white','Position',get(0,'ScreenSize'))
        % we need a fitted line and we need a boxplot for each time point
        export_fig(f,[tmpout,'.svg'])
        close(f)
    case 'ANOVA'
        clear g
        f=figure;
        g=gramm('y',tmp_covs.(tmpsn),'x',tmp_covs.time_days./365,...
            'color',tmp_covs.(tmpfactor));
        g.geom_point();
        g.set_names('x','time in years','y',tmpsn)
        g.stat_glm;
        g.draw
        lines=findobj( g.facet_axes_handles.Children,'Type','line');                g.facet_axes_handles.Children(1).LineWidth=5;

        for a=1:length(lines)
            lines(a).LineWidth=5;
            lines(a).MarkerSize=8;
        end

        g.facet_axes_handles.LineWidth=5;
        g.facet_axes_handles.FontSize=40;
        set(f,'Position',get(0,'ScreenSize'))
        export_fig(f,[tmpout,'.svg'])
        pause(0.5)

        close(f)

    case 'time'
        clear g
        f=figure;
        g=gramm('y',tmp_covs.(tmpsn),'x',tmp_covs.time_days./365);
        g.geom_point();
        g.set_names('x','time in years','y',tmpsn)
        g.stat_glm;
        g.draw
        lines=findobj( g.facet_axes_handles.Children,'Type','line');                g.facet_axes_handles.Children(1).LineWidth=5;

        for a=1:length(lines)
            lines(a).LineWidth=5;
            lines(a).MarkerSize=8;
        end

        g.facet_axes_handles.LineWidth=5;
        g.facet_axes_handles.FontSize=40;
        set(f,'Position',get(0,'ScreenSize'))
        export_fig(f,[tmpout,'.svg'])

        close(f)
end
end