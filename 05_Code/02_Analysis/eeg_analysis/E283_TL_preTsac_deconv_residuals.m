% Time-series analysis locked to tactile stimulation
%%
% eeglab
clear
E283_params                                  % basic experimental parameters               %
p.analysisname  = 'TL_dc_preT';
if ismac
    run('/Users/jossando/trabajo/matlab/unfold/init_unfold.m')
else
    run('/Users/jpo/trabajo/matlab/unfold/init_unfold.m')
end


remmodel = 'F_2dsplvec_IM_STsc_eff';
 model = 'S_T0_DToTargspl_Tx_orderPreT';
 model = 'S_T0_DToTargspl_Tx_preTgt_orderPreT';
%%
% subject configuration and data
%%{
if ismac
    load('/Users/jossando/trabajo/E283/07_Analysis/03_Eye/eyedata/alleyedataFULLevidence')
else
    load('/Users/jpo/trabajo/E283/07_Analysis/03_Eye/eyedata/alleyedataFULLevidence')
end
for tk = p.subj
    tk
    %  for tk = p.subj;
    % tk = str2num(getenv('SGE_TASK_ID'));
    if ismac
        cfg_eeg             = eeg_etParams_E283('sujid',sprintf('s%02dvs',tk),...
            'expfolder','/Users/jossando/trabajo/E283/'); % this is just to being able to do analysis at work and with my laptop
    else
        cfg_eeg             = eeg_etParams_E283('sujid',sprintf('s%02dvs',tk),...
            'expfolder','/Users/jpo/trabajo/E283/');
    end
    
    filename                = sprintf('s%02dvs',tk);
    cfg_eeg                 = eeg_etParams_E283(cfg_eeg,...
        'filename',filename,...
        'EDFname',filename,...
        'event',[filename '.vmrk'],...
        'clean_name','final2',...
        'analysisname',p.analysisname);    % single experiment/session parameters
    
    % get relevant epochevents
    load([cfg_eeg.eyeanalysisfolder cfg_eeg.filename 'eye.mat'])            % eyedata
    % check eyedad is the same as full data
    normev = std(data.evidence(1,data.subject==tk & data.type==1));
    if length(eyedata.events.start)~=sum(data.subject==tk)
        error('data individual subject file not equal to the one from all')
    end
    nmovs = 7;
    eyedata.events.nextToTarg = any([eyedata.events.nextToTargH;eyedata.events.nextToTargV;eyedata.events.nextToTargD]);
    [trl,events]           = define_event(cfg_eeg,eyedata,1,{'&origstart','>0';'orderPreT',['==0'];'onTarg','==1'},...
        [800 100],{-1,2,'origstart','>0';-2,1,'origstart','>0';-3,2,'origstart','>0';-4,1,'origstart','>0';-5,2,'origstart','>0';-6,1,'origstart','>0';-7,2,'origstart','>0';-8,1,'origstart','>0';-9,2,'origstart','>0'});
    % there is a problem with orderPreT, in most subjects in 1,2 trials
    % saccade before target has orderPreT 1 instead of 0
    events.DToTarg = events.DToTarg./45; 
    events.DToTarg2 = zeros(1,length(events.DToTarg)); 
    events.DToTarg3 = zeros(1,length(events.DToTarg)); 
    events.DToTarg4 = zeros(1,length(events.DToTarg)); 
    events.DToTarg(9:10:end) = events.DToTarg(8:10:end);
    events.DToTarg2(9:10:end) = events.DToTarg(6:10:end);
    events.DToTarg3(9:10:end) = events.DToTarg(4:10:end);
    events.DToTarg4(9:10:end) = events.DToTarg(2:10:end);
    events.onTarg(9:10:end)  = [events.onTarg(8:10:end)+...         % if any of the previous fixation was on target, the last fixation is on target by define_event
        events.onTarg(6:10:end)+events.onTarg(4:10:end)+events.onTarg(2:10:end)]>0;
    
    events = struct_elim(events,[2:2:length(events.type)],2);      % remove all fixation events
    
    epochevents             = [];
    epochevents.latency     = events.start;                       % fixation start, here the important thing is the ini pos
     epochevents.dur         = events.dur;
    epochevents.type        = cell(1,length(events.start));
     epochevents.trial      = events.trial;
    epochevents.orderPreT   =  events.orderPreT;
    epochevents.DToTarg     = events.DToTarg;
    epochevents.DToTarg2     = events.DToTarg2;
    epochevents.DToTarg3     = events.DToTarg3;
    epochevents.DToTarg4     = events.DToTarg4;
%     epochevents.refix       = events.refix;
   
   if strcmp(model,'S_T0_DToTargspl_Tx_orderPreT') 
        epochevents.type(events.type==2 & events.orderPreT==0) = repmat({'sacpreT0'},1,sum(events.type==2 & events.orderPreT==0));
        epochevents.type(events.type==2 & events.orderPreT==0 & events.onTarg==1) = repmat({'fixpreonTarg'},1,sum(events.type==2 & events.orderPreT==0 & events.onTarg==1));
        epochevents.type(events.type==2 & events.orderPreT>0)   = repmat({'sacpre'},1,sum(events.type==2 & events.orderPreT>0));
   elseif  strcmp(model,'S_T0_DToTargspl_Tx_preTgt_orderPreT') 
        epochevents.type(events.type==2 & events.orderPreT==0) = repmat({'sacpreT0'},1,sum(events.type==2 & events.orderPreT==0));
        epochevents.type(events.type==2 & events.orderPreT>0)   = repmat({'sacpre'},1,sum(events.type==2 & events.orderPreT>0));
    end
    
    
%     epochevents.orderposStim= events.orderposStim;
    epochevents.pxini       = (events.posinix-960)/45;
    epochevents.pyini       = (events.posiniy-540)/45;
    epochevents.pxend       = (events.posendx-960)/45;
    epochevents.pyend       = (events.posendy-540)/45;
    epochevents.pxdiff      = epochevents.pxend-epochevents.pxini;
    epochevents.pydiff      = epochevents.pyend-epochevents.pyini;
    epochevents.amp         = events.amp;
%     epochevents.side        = nan(1,length(events.start));
%     epochevents.cross       = nan(1,length(events.start));
%     epochevents.inst        = nan(1,length(events.start));
%     
%     if any(epochevents.orderPreT==nmovs)
%         epochevents = struct_elim(epochevents,find(epochevents.orderPreT==nmovs),2);
%     end
%         
    
%     [trl,events]            = define_event(cfg_eeg,eyedata,'ETtrigger',{'value','>0'},[1500 900]);
%     events                  = struct_elim(events,find(~ismember(events.value,[1:6,9,10,13,14,96])),2,0);
%     epochevents.latency     = [epochevents.latency,events.time];
%     ETttype                 = cell(1,length(events.value));
%     ETttype(events.value==96)   = repmat({'image'},1,sum(events.value==96));
%     ETttype(events.value<96)    = repmat({'stim'},1,sum(events.value<96));
%     epochevents.type            = [epochevents.type,ETttype];
%     ETside                  = nan(1,length(events.value));
%     ETside(ismember(events.value,[1 3 5 9 13])) = -1;    % left
%     ETside(ismember(events.value,[2 4 6 10 14])) = 1;
%     epochevents.side        = [epochevents.side,ETside];
%     ETcross                 = nan(1,length(events.value));
%     ETcross(ismember(events.value,[1 2 9 10])) = -1;    % uncross
%     ETcross(ismember(events.value,[3:6 13 14])) = 1;
%     epochevents.cross       = [epochevents.cross,ETcross];
%     ETinst                 = nan(1,length(events.value));
%     ETinst(ismember(events.value,[1 2 5 6])) = 1;  % instructive
%     ETinst(ismember(events.value,[9 10 13 14])) = -1;
%     epochevents.inst       = [epochevents.inst,ETinst];
%     epochevents.trial      = [epochevents.trial,events.trial];
%         
%      epochevents.dur       = [epochevents.dur,nan(1,length(events.value))];
%     epochevents.pxini       = [epochevents.pxini,nan(1,length(events.value))];
%     epochevents.pyini       = [epochevents.pyini,nan(1,length(events.value))];
%     epochevents.pxend       = [epochevents.pxend,nan(1,length(events.value))];
%     epochevents.pyend       = [epochevents.pyend,nan(1,length(events.value))];
%     epochevents.pxdiff      = [epochevents.pxdiff,nan(1,length(events.value))];
%     epochevents.pydiff      = [epochevents.pydiff,nan(1,length(events.value))];
%     epochevents.orderPreT       = [epochevents.orderPreT nan(1,length(events.value))];
%     epochevents.amp             = [epochevents.amp,nan(1,length(events.value))];
%     epochevents.DToTarg        = [epochevents.DToTarg,nan(1,length(events.value))];
%     epochevents.DToTarg2        = [epochevents.DToTarg2,nan(1,length(events.value))];
%     epochevents.DToTarg3        = [epochevents.DToTarg3,nan(1,length(events.value))];
%     epochevents.DToTarg4        = [epochevents.DToTarg4,nan(1,length(events.value))];
%      epochevents.refix        = [epochevents.refix,nan(1,length(events.value))];
    % getting the data in EEGlab format
    % without trials that have a prefixation on target
%
if strcmp(model,'S_T0_DToTargspl_Tx_orderPreT')
         epochevents = struct_elim(epochevents,find(ismember(epochevents.trial,epochevents.trial(strcmp(epochevents.type,'fixpreonTarg')))),2);
end
% if any(strfind(model,'F_')) && strcmp(model,'F_notarg_T0_T1_Tx_DToTargspl_spldiffxy_IM_STsc_eff')
%          epochevents = struct_elim(epochevents,find(ismember(epochevents.trial,epochevents.trial(strcmp(epochevents.type,'sacpreT0')))),2);
%      end
    [EEG,winrej]    = getDataDeconv(cfg_eeg,epochevents,500,1);
    mirindx         = mirrindex({EEG.chanlocs.labels},[cfg_eeg.analysisfolder '/01_Channels/mirror_chans']);
    load(fullfile(cfg_eeg.eeganalysisfolder,cfg_eeg.analysisname,remmodel,'glm',[cfg_eeg.sujid,'_',remmodel]),'unfold')
    ptorem    =  {'(Intercept)','pxdiffpydiff','2_(Intercept)','3_(Intercept)', 'cross','inst','side','cross:inst','cross:side','inst:side','cross:inst:side'};
    [EEG]    = uf_rem(ptorem,unfold,EEG);
   
    
    % deconvolution design
    cfgDesign           = [];
    if strcmp(model,'S_T0_DToTargspl_Tx_orderPreT') || strcmp(model,'S_T0_DToTargspl_Tx_preTgt_orderPreT')
        cfgDesign.eventtypes = {'sacpreT0','sacpre'};
        cfgDesign.formula   = {'y ~1+spl(DToTarg,8)+spl(DToTarg2,8)+spl(DToTarg3,8)','y ~1+cat(orderPreT)'};
    end
    
   
    cfgDesign.codingschema = 'effects';
    
    EEG                 = uf_designmat(EEG,cfgDesign);
    cfgTexp             = [];
    cfgTexp.timelimits  = [-.8,.8];tic
    EEG                 = uf_timeexpandDesignmat(EEG,cfgTexp);toc
    EEG                 = uf_continuousArtifactExclude(EEG,struct('winrej',winrej));
    EEG                 = uf_glmfit(EEG);
    
    unfold              = uf_condense(EEG);
    
    mkdir(fullfile(cfg_eeg.eeganalysisfolder,cfg_eeg.analysisname,model,'glm'))
    save(fullfile(cfg_eeg.eeganalysisfolder,cfg_eeg.analysisname,model,'glm',[cfg_eeg.sujid,'_',model]),'unfold')
    clear unfold
end
%}
%%
% %2nd level analysis

if ismac
    cfg_eeg             = eeg_etParams_E283('expfolder','/Users/jossando/trabajo/E283/','analysisname', p.analysisname); % this is just to being able to do analysis at work and with my laptop
else
    cfg_eeg             = eeg_etParams_E283('expfolder','/Users/jpo/trabajo/E283/','analysisname', p.analysisname);
end

stimB = [];

%  model               = 'S_preT_onT_T0_T1_T2_T3_pre_xdifspl_IM_STsc';
%bslcor      = [-.8 -.4];
  bslcor      = [];
stimSpl     = [];
stimBspl    = [];
ufpredict   = [];
ss=1
for tk = p.subj
    cfg_eeg             = eeg_etParams_E283(cfg_eeg,'sujid',sprintf('s%02dvs',tk));
    load(fullfile(cfg_eeg.eeganalysisfolder,cfg_eeg.analysisname,model,'glm',[cfg_eeg.sujid,'_',model]),'unfold')
   
    
    if  strcmp(model,'S_T0_DToTargspl_Tx_orderPreT') || strcmp(model,'S_T0_DToTargspl_Tx_preTgt_orderPreT')
        if  strcmp(model,'S_T0_DToTargspl_Tx_orderPreT')
            pDToTatg  = linspace(2,7,9); pDToTatg2  = linspace(3,11,9); pDToTatg3  = linspace(4,15,9);
        elseif strcmp(model,'S_T0_DToTargspl_Tx_preTgt_orderPreT')
             pDToTatg  = 1:15; pDToTatg2  = 1:15; pDToTatg3  = 1:15;
        end
        ufpredict               = uf_predictContinuous(unfold,'predictAt',{{'DToTarg',pDToTatg},{'DToTarg2',pDToTatg2},{'DToTarg3',pDToTatg3}});
        splineVals{1,ss} = unfold.unfold.splines{1}.paramValues(~isnan(unfold.unfold.splines{1}.paramValues));
        splineVals{2,ss} = unfold.unfold.splines{2}.paramValues(~isnan(unfold.unfold.splines{2}.paramValues));
        splineVals{3,ss} = unfold.unfold.splines{3}.paramValues(~isnan(unfold.unfold.splines{3}.paramValues));
        ss = ss+1;
    end
    
  
    % remove splines from coefficients estimates
    if any(strfind(model,'spl'))
        rmspl                   = strmatch('spline',{unfold.param.type});
        rmspl                   = [rmspl;strmatch('orderPreT_4',{unfold.param.name})]; % REMOVE this!!!
        unfold.beta(:,:,rmspl)  = [];
        unfold.param(rmspl)     = [];
        
        
        rmnospl                   = setdiff(1:length(ufpredict.param),strmatch('spline',{ufpredict.param.type}));
        ufpredict.beta(:,:,rmnospl) = [];
        ufpredict.param(rmnospl)    = [];
    end
    if ~isempty(bslcor)
        stimB       = cat(4,stimB,permute(unfold.beta-...
            repmat(mean(unfold.beta(:,find(unfold.times>bslcor(1) & unfold.times<bslcor(2)),:),2),1,size(unfold.beta,2),1),[1,3,2]));
        if ~isempty(ufpredict)
            stimBspl    = cat(4,stimBspl,permute(ufpredict.beta-...
                repmat(mean(ufpredict.beta(:,find(ufpredict.times>bslcor(1) & ufpredict.times<bslcor(2)),:),2),1,size(ufpredict.beta,2),1),[1,3,2]));
        end
    else
        stimB = cat(4,stimB,permute(unfold.beta(:,:,:),[1,3,2]));
        if ~isempty(ufpredict)
            stimBspl    = cat(4,stimBspl,permute(ufpredict.beta(:,:,:),[1,3,2]));
        end
    end
    
end

%
% run 2nd level stat and save
stattype = 'signpermT';
mc = 'cluster';
np= 1000
 E283_run2nd_save

%%
% plot betas
% bslcor = [];
if ~isempty(bslcor)
    pathfig = fullfile(cfg_eeg.eeganalysisfolder,p.analysisname ,model,'figures',[datestr(now,'ddmmyy') '_bslcorr']);
else
    pathfig = fullfile(cfg_eeg.eeganalysisfolder,p.analysisname ,model,'figures',[datestr(now,'ddmmyy')]);
end
plotBetasTopos(cfg_eeg,result,'mean',pathfig,[-.3  .6 .05],[],0)
%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% SELECTED CHANNELS WITH SUBJECT VARIANCE
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% p.analysisname  = 'deconvTF';
cfg_eeg             = eeg_etParams_E283('expfolder','/Users/jossando/trabajo/E283/','analysisname', p.analysisname); % this is just to being able to do analysis at work and with my laptop

chnstoPlot      = {{'O1','Oz','O2'},{'P1','Pz','P2','PO3','POz','PO4'}};
 Bnames          = {'sacpreT0_Intercept','sacpre_2_Intercept','sacpre_orderPreT_1','sacpre_orderPreT_2','sacpre_orderPreT_3'}
 Blabels         = {'int order  0','int order >0','order 1','order 2','order 3'}
% Bnames          = {'fixpre_orderPreT_0','fixpre_orderPreT_1','fixpre_orderPreT_2','fixpre_orderPreT_3','fixpre_orderPreT_4','fixpre_orderPreT_5','fixpre_orderPreT_6'}
%  Blabels         = {'order  0','order -1','order -2','order -3','order -4','order -5','order -6'}

%  Blabels         = {[0:1:6]};
axLim           = [-.8 .8 -8 8];
filled = ones(1,7);
 lineColors      = cbrewer('qual','Set1',length(Bnames)+1);
% lineColors      = cbrewer('div','RdYlGn',length(Bnames));
% lineColors = [1 0 0;0 0 1;0 1 0;0 1 1;1 0 1]
plotBetasChannels(cfg_eeg,'mean',result,chnstoPlot,Bnames,Blabels,filled,lineColors,pathfig,axLim,'fixpreTarget')

%%
% axLim           = [-.8 .8 -6 8];
%  Bnames = {result.coeffs(1:8),result.coeffs(1:8),result.coeffs(1:8),result.coeffs(1:8),result.coeffs(1:8),result.coeffs(1:8),result.coeffs(1:8)}
%  signs1 = [1  1 0 0 0 0 0 0;1 0 1 0 0 0 0 0;1 0 0 1 0 0 0 0;1 0 0 0 1 0 0 0;1 0 0 0 0 1 0 0;1 0 0 0 0 0 1 0;1 0 0 0 0 0 0 1]; 
%  lineColors      = cbrewer('div','RdYlGn',length(Bnames));
% Blabels         = {[0:1:6]};
%  whstat          = [0 2 3 4 5 6 7];
%  ploteffectChannels(cfg_eeg,result,whstat,chnstoPlot,signs1,Bnames,Blabels,ones(1,7),lineColors,pathfig,axLim,'fixpreTargetInt')
%  
%  %%
%  axLim           = [-.8 .8 -4 8];
%  Bnames = {result.coeffs(1:7),result.coeffs(1:7),result.coeffs(1:7),result.coeffs(1:7),result.coeffs(1:7),result.coeffs(1:7)}
%  signs1 = [1 0 0 0 0 0 0;0 1 1 0 0 0 0;0 1 0 1 0 0 0;0 1 0 0 1 0 0;0 1 0 0 0 1 0;0 1 0 0 0 0 1]; 
%  lineColors      = cbrewer('div','RdYlGn',length(Bnames));
% Blabels         = {[0:1:5]};
%  ploteffectChannels(cfg_eeg,result,whstat,chnstoPlot,signs1,Bnames,Blabels,ones(1,6),lineColors,pathfig,axLim,'sacpreTargetInt')

%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PLOT SPLINES
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if ~isempty(bslcor)
    pathfig = fullfile(cfg_eeg.eeganalysisfolder,p.analysisname ,model,'figures',[datestr(now,'ddmmyy') '_bslcorr'],'splines');
else
    pathfig = fullfile(cfg_eeg.eeganalysisfolder,p.analysisname ,model,'figures',[datestr(now,'ddmmyy')],'splines');
end

if any(strfind(p.analysisname,'mirr'))
    plotSplinesTopos(cfg_eeg,resultSplines,'mean',pathfig,[-.3  .6 .05],[],1,0)
else
    plotSplinesTopos(cfg_eeg,resultSplines,'mean',pathfig,[-.3  .6 .05],[],0,0)

end


%%

chnstoPlot      = {{'P1','Pz','P2','PO3','POz','PO4'},{'O1','Oz','O2'}};
axLim           = [-.3 .6 -2.5 2.5];

namestem    = {'sacpreT0_DToTarg_','sacpreT0_DToTarg2_','sacpreT0_DToTarg3_'};
for spls = 1:length(namestem)
    Bnames = {resultSplines.coeffs{strmatch(namestem{spls},resultSplines.coeffs)}};
    Blabels = extractAfter(Bnames,namestem{spls});
    filled = zeros(1,length(Blabels));
    lineColors      = cbrewer('div','RdYlGn',length(Bnames));
    plotBetasChannels(cfg_eeg,'mean',resultSplines,chnstoPlot,Bnames,Blabels,filled,lineColors,pathfig,axLim,'splineDToTarg')
     title(namestem{spls})
end
% 
% %resultSplines.B = resultSplines.B; 
% chnstoPlot      = {{'P1','Pz','P2','PO3','POz','PO4'},{'O1','Oz','O2'}};
% axLim           = [-.3 .6 -2.5 2.5];
% Bnames = {resultSplines.coeffs{strmatch('sacpre_DToTarg',resultSplines.coeffs)}};
% Blabels = {[1:10]};
% filled = zeros(1,10);
% lineColors      = cbrewer('div','RdYlGn',length(Bnames));
% plotBetasChannels(cfg_eeg,'mean',resultSplines,chnstoPlot,Bnames,Blabels,filled,lineColors,pathfig,axLim,'splineDToTarg')
% 
% Bnames = {resultSplines.coeffs{strmatch('sacpre_amp',resultSplines.coeffs)}};
% Blabels = {[1:10]};
% filled = zeros(1,10);
% lineColors      = cbrewer('div','RdYlGn',length(Bnames));
% plotBetasChannels(cfg_eeg,'mean',resultSplines,chnstoPlot,Bnames,Blabels,filled,lineColors,pathfig,axLim,'sacamp')
% 
% axLim           = [-.3 .6 -5 5];
%  Bnames = {resultSplines.coeffs{strmatch('sacpre_pydiff',resultSplines.coeffs)}};
%  Blabels = {[-10:1:10]};
%  filled = zeros(1,21);
%  lineColors      = cbrewer('div','RdYlGn',length(Bnames));
%  plotBetasChannels(cfg_eeg,'mean',resultSplines,chnstoPlot,Bnames,Blabels,filled,lineColors,pathfig,axLim,'pydif')
% 
% axLim           = [-.3 .6 -2 4];
% chnstoPlot      = {{'P1','Pz','P2','PO3','POz','PO4'},{'O1','PO7','PO3'},{'O2','PO8','PO4'}};
%  Bnames = {resultSplines.coeffs{strmatch('sacpre_pxdiff',resultSplines.coeffs)}};
%  Blabels = {[-10:1:10]};
%  filled = zeros(1,21);
%  lineColors      = cbrewer('div','RdYlGn',length(Bnames));
%  plotBetasChannels(cfg_eeg,'mean',resultSplines,chnstoPlot,Bnames,Blabels,filled,lineColors,pathfig,axLim,'pxdif')
% 
%  axLim           = [-.3 .6 -2 4];
% chnstoPlot      = {{'P1','Pz','P2','PO3','POz','PO4'},{'O1','PO7','PO3'},{'O2','PO8','PO4'}};
%  Bnames = {resultSplines.coeffs{strmatch('fixpre_DToTarg',resultSplines.coeffs)}};
%  Blabels = {[1:1:20]};
%  filled = zeros(1,20);
%  lineColors      = cbrewer('div','RdYlGn',length(Bnames));
%  plotBetasChannels(cfg_eeg,'mean',resultSplines,chnstoPlot,Bnames,Blabels,filled,lineColors,pathfig,axLim,'fixpre_DToTarg')

 %%
 % FIXATION
 spltoplot = {'sacpreT0_DToTarg_','sacpreT0_DToTarg2_','sacpreT0_DToTarg3_'};
 for sp = 1:length(spltoplot)
    chnstoPlot      = {{'P1','Pz','P2','PO3','POz','PO4'},{'O1','Oz','O2'}};
    axLim           = [-.8 .8 -5 5];
    Bnames = {resultSplines.coeffs{strmatch(spltoplot{sp},resultSplines.coeffs)}};
   Blabels = {cellfun(@str2num,extractAfter(Bnames,spltoplot{sp}))};
    filled = zeros(1,length(Blabels{1}));
%     Blabels = {[.5:.5:8]};
%     filled = zeros(1,16);
    % lineColors      = cbrewer('div','RdYlGn',length(Bnames));
    lineColors     = cmocean('thermal',length(Bnames)); 
    plotBetasChannels(cfg_eeg,'mean',resultSplines,chnstoPlot,Bnames,Blabels,filled,lineColors,pathfig,axLim,spltoplot{sp})
%     title(spltoplot{spls})
 end



 %%
for ch = 1:length(chnstoPlot)
    fh=figure;
    fh.Position = fh.Position/2
    tp = topo_markCh(cfg_eeg,chnstoPlot{ch});
    tightfig
    doimage(gcf,['/Users/jossando/trabajo/E283/02_Planning/report'],'tiff',['Channs_' strjoin('_',chnstoPlot{ch})],'opengl',[2 2],1)
end
    