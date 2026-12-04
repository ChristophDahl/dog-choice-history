function run_a2_base_figures(workspace,uncertaintyDir,out,out_tex)
% Render A2 figures from existing CSV exports. No model fitting or data changes.
% Export figures once to the primary output, then mirror them to manuscript/figures.
% Optional third argument overrides the primary output folder only.
root=fileparts(mfilename('fullpath'));
if nargin<1||isempty(workspace),workspace=fullfile(root,'outputs','recompute','all');end
if nargin<2||isempty(uncertaintyDir)
    p=dir(fullfile(workspace,'results','uncertainty_final_v1','*','04_intervals.csv'));
    assert(numel(p)==1,'Missing/ambiguous uncertainty result folder. Supply its full path as second argument.');
    uncertaintyDir=p(1).folder;
end
if nargin<3||isempty(out),out=fullfile(root,'figures','publication_a2');end
S=a2_figure_style; assert(any(strcmpi(listfonts,S.Font)),'Requested font unavailable: %s',S.Font);
% Existing verified import routine checks all three analyses and predictions.
addpath(fullfile(workspace,'shared'),fullfile(workspace,'combined_analysis','programs'));

if nargin<4||isempty(out_tex),out_tex=fullfile(root,'manuscript','figures');end

[D,~,~,~,~,~,~,~,MM,paths]=a2_final_inputs(workspace,'','','');
U=readcsv(fullfile(uncertaintyDir,'01_trials.csv'));
K={'Dog','SourceTrial'}; D=sortrows(D,K); U=sortrows(U,K);
assert(height(D)==height(U),'Uncertainty and model trial counts differ');
for c={'Dog','Condition','SourceTrial','Y','Target','Correct','Comparison','Fold','Trial','LagEligible','LagChoice','LagTarget','LagCorrect'}
    n=c{1}; a=D.(n); b=U.(n);
    if (isnumeric(a)||islogical(a))&&(isnumeric(b)||islogical(b))
        a=double(a);b=double(b);ok=all(abs(a-b)<1e-10|(isnan(a)&isnan(b)));
    else,ok=isequal(string(a),string(b));end
    assert(ok,'Uncertainty snapshot mismatch: %s',n);
end
I=readcsv(fullfile(uncertaintyDir,'04_intervals.csv'));
R=readcsv(fullfile(uncertaintyDir,'09_equal_ratio_paired_intervals.csv'));
E=readcsv(fullfile(uncertaintyDir,'07_cv_paired_intervals.csv'));
C=readcsv(fullfile(paths{2},'03_evidence_curves.csv'));
M=readcsv(fullfile(paths{2},'05_matched_estimates.csv'));
mods=["Vis","Aud","AudVis"]; labels={'Visual','Auditory','Audiovisual'};
N=zeros(1,3); cells=cell(3,2);
for k=1:3
    T=D(D.Condition==mods(k),:); dogs=unique(T.Dog); N(k)=numel(dogs); A=zeros(N(k),2);
    for j=1:N(k), t=T(T.Dog==dogs(j),:); A(j,:)=[mean(t.Correct),mean(t.Y)];end
    cells(k,:)={A(:,1),A(:,2)};
end
nc=sum(MM.Cohort=="Complete_three");
% Preflight all point estimates against reference exports before rendering.
B=zeros(3,2,2); L=nan(size(B)); V=L;
for k=1:3
    a=C(C.Model=="Q3_both" & abs(C.Log2RatioMagnitude-1)<1e-10 & C.Modality==mods(k),:);
    b=M(M.Model=="Complete_three" & M.Modality==mods(k),:);
    assert(height(a)==1&&height(b)==1,'Missing modality estimate');
    for j=1:2
        if j==1,an="ReferenceBias_";col='Bias';else,an="ReferenceSensitivity_";col='SensitivitySignal';end
        for z=1:2
            if z==1,aa=a; key="Q3_all";else,aa=b;key="Complete_three";end
            [B(k,z,j),L(k,z,j),V(k,z,j)]=ival(I,key,an+mods(k),aa.(col));
        end
    end
end
if ~exist(out,'dir'),mkdir(out);end
% Figure 1: individual dogs, deterministic jitter, unweighted mean bars.
[f,ax]=newfig(S);
for j=1:2
    hold(ax(j),'on'); refline(ax(j),'y',.5,[.55 3.45],S);
    for k=1:3
        y=cells{k,j}; n=numel(y); x=k+.16*sin((1:n)'*2.39996323);
        scatter(ax(j),x,y,S.Scatter,S.Modality(k,:),'filled','MarkerEdgeColor','none');
        plot(ax(j),k+[-.23 .23],mean(y)*[1 1],'k-','LineWidth',1.1);
    end
    xlim(ax(j),[.55 3.45]);ylim(ax(j),[0 1.04]);yticks(ax(j),0:.25:1);
    xticks(ax(j),1:3);xticklabels(ax(j),arrayfun(@(k)sprintf('%s (%d)',labels{k},N(k)),1:3,'UniformOutput',false));
    if j==1,ylab(ax(j),'Larger-side choice proportion',S);else,ylab(ax(j),'Leftward choice proportion',S);end
end
savefigs(f,out,'fig01',S);
% Figure 2: direct paired accuracy differences and paired prediction scores.
[f,ax]=newfig(S); ax(1).Position=[.19 .19 .29 .70];ax(2).Position=[.65 .19 .31 .70];
keys=[mods,"All"]; labs=[labels,{'All dogs'}];
for k=1:4
    t=R(R.Modality==keys(k),:);assert(height(t)==1);col=S.Point;
    horizontal(ax(1),k,100*t.Difference,100*t.P025,100*t.P975,col,S);
end
hformat(ax(1),labs,'Accuracy difference (percentage points)',S);
ks=["LogRatio","AbsDifference","Combined"];labs={'Log ratio','Absolute difference','Combined'};
for k=1:3
    t=E(E.Modality=="All"&E.Reference=="Target"&E.Alternative==ks(k),:);assert(height(t)==1);
    horizontal(ax(2),k,1000*t.LogLossImprovement,1000*t.P025,1000*t.P975,S.Point,S);
end
hformat(ax(2),labs,'Log-loss reduction (x 10^{-3})',S);
savefigs(f,out,'fig02',S);
% Figure 3: reference intercept/signal, full and complete cohort.
[f,ax]=newfig(S);
for j=1:2
    lg=grouped(ax(j),B(:,:,j),L(:,:,j),V(:,:,j),labels,S,{'All available',sprintf('Complete cohort (n=%d)',nc)},j==1);
    if j==1,lg3=lg;end
    if j==1,ylab(ax(j),'Spatial bias (log odds)',S);else,ylab(ax(j),'Sensitivity at 2:1 (log odds)',S);end
end
% One shared legend in a dedicated band above both panels.
legendband(ax,lg3,.54);
savefigs(f,out,'fig03',S);
% Export plotted model estimates and interval availability for caption updates.
fid=fopen(fullfile(out,'figure_notes.txt'),'w');assert(fid>=0);cl=onCleanup(@()fclose(fid));
fprintf(fid,'Source workspace: %s\nUncertainty: %s\nDogs: %d; trials: %d\n',workspace,uncertaintyDir,numel(unique(D.Dog)),height(D));
fprintf(fid,'Fig 1: dog-cell proportions and unweighted means.\nFig 2: pointwise 95%% paired bootstrap intervals; prediction scores not CV refits.\nFig 3: conditional model estimates at zero random effects, 2:1 ratio; complete cohort n=%d.\n',nc);
fprintf(fid,'Model intervals present: Fig 3 %d/%d. Missing intervals are not drawn.\n',sum(isfinite(L(:))&isfinite(V(:))),numel(L));
fprintf(fid,'Prediction-axis values in figure 2B are multiplied by 1000.\nNo multiplicity adjustment. Sequence assumes trial order is chronological.\n');
if any(~isfinite(L(:))),warning('Some model-parameter intervals are not reported yet; point estimates only for those entries.');end
% Close the notes file before copying. Mirror only this run's exports,
% after all three figures have been rendered successfully.
clear cl
mirrorfigs(out,out_tex,S);
fprintf('A2 publication figures saved to %s\\n',out);
fprintf('A2 manuscript figures available in %s\\n',out_tex);
end
function T=readcsv(p)
T=readtable(p,'TextType','string','ReadVariableNames',true,'Delimiter',',');
end
function [v,l,u]=ival(I,a,b,ref)
t=I(I.Analysis==a&I.Estimand==b,:);assert(height(t)==1,'Missing or duplicate interval row: %s / %s',a,b);
v=ref; assert(isfinite(v)&&abs(t.PointEstimate-v)<1e-3,'Stale or inconsistent point estimate: %s / %s',a,b);
l=nan;u=nan;if t.PercentilesReported==1&&isfinite(t.P025)&&isfinite(t.P975)&&t.P025<=t.P975,l=t.P025;u=t.P975;end
end
function [f,a]=newfig(S)
f=figure('Color','w','Units','centimeters','Position',[2 2 S.Width S.Height],'Visible',S.Visible,'Renderer','painters','InvertHardcopy','off');
for j=1:2
 a(j)=axes('Parent',f,'Units','normalized','Position',[.12+.47*(j-1) .19 .37 .70],'FontName',S.Font,'FontSize',S.Tick,'LineWidth',S.AxisLine,'Box','off','TickDir','out','TickLength',[.014 .014],'Layer','top','XColor','k','YColor','k','TickLabelInterpreter','none');
 hold(a(j),'on');
end
end
function ylab(a,s,S),ylabel(a,s,'FontName',S.Font,'FontSize',S.Label,'Interpreter','none');end
function refline(a,which,v,range,S)
if strcmp(which,'x'),plot(a,v*[1 1],range,'--','Color',S.Reference,'LineWidth',.65,'HandleVisibility','off');else,plot(a,range,v*[1 1],'--','Color',S.Reference,'LineWidth',.65,'HandleVisibility','off');end
end
function horizontal(a,y,v,l,u,col,S)
if isfinite(l)&&isfinite(u),plot(a,[l u],[y y],'-','Color',col,'LineWidth',S.Line);plot(a,[l l],y+[-.07 .07],'-','Color',col,'LineWidth',S.Line);plot(a,[u u],y+[-.07 .07],'-','Color',col,'LineWidth',S.Line);end
plot(a,v,y,'o','MarkerFaceColor',col,'MarkerEdgeColor',col,'MarkerSize',S.Marker);
end
function hformat(a,labs,label,S)
n=numel(labs);set(a,'YDir','reverse','YTick',1:n,'YTickLabel',labs,'YLim',[.5 n+.5]);
xl=xlim(a);xlim(a,[min(0,xl(1)) max(0,xl(2))]);refline(a,'x',0,[.5 n+.5],S);
xlabel(a,label,'FontName',S.Font,'FontSize',S.Label,'Interpreter','tex');
end
function lg=grouped(a,v,l,u,labels,S,leg,showleg)
markers={'o','s'};h=gobjects(2,1);
for j=1:2
 x=(1:3)+(.26*(j-1)-.13); col=S.Cohort(j,:);
 for k=1:3
    if isfinite(l(k,j))&&isfinite(u(k,j))
        plot(a,x(k)*[1 1],[l(k,j) u(k,j)],'-','Color',col,'LineWidth',S.Line,'HandleVisibility','off');
        for q=[l(k,j),u(k,j)],plot(a,x(k)+[-.045 .045],[q q],'-','Color',col,'LineWidth',S.Line,'HandleVisibility','off');end
    end
 end
 h(j)=plot(a,x,v(:,j),markers{j},'MarkerFaceColor',col,'MarkerEdgeColor',col,'LineStyle','none','MarkerSize',S.Marker);
end
xlim(a,[.55 3.45]);xticks(a,1:3);xticklabels(a,labels);yl=ylim(a);ylim(a,[min(0,yl(1)) max(0,yl(2))]);refline(a,'y',0,[.55 3.45],S);
lg=[];
if showleg
    lg=legend(a,h,leg,'Location','northwest', ...
        'Orientation','horizontal','Box','off','FontName',S.Font, ...
        'FontSize',S.Legend,'Interpreter','none','AutoUpdate','off');
end
end

function legendband(ax,lg,centerX)
% Place a horizontal legend in figure coordinates, outside both data axes.
% Explicit positions avoid the unequal axis heights caused by northoutside.
lg.Units='normalized';
drawnow;
p=lg.Position;
% Fit the natural legend extent inside the figure, with edge margins.
p(1)=max(.015,min(centerX-p(3)/2,.985-p(3)));
p(2)=.97-p(4);
lg.Position=p;
% Reserve headroom for both uppercase panel labels (see savefigs).
% Keep the original horizontal positions and bottom margins.
panelTop=min(.80,p(2)-.095);
for k=1:numel(ax)
    q=ax(k).Position;
    q(4)=panelTop-q(2);
    ax(k).Position=q;
end
drawnow;
% Retain the chosen legend position after the axes have been resized.
lg.Position=p;
end

function savefigs(f,out,name,S)
a=findobj(f,'Type','axes');a=flipud(a(:));
% Label after position adjustments; figure-level annotations avoid data overlap.
for j=1:numel(a)
 p=a(j).Position; annotation(f,'textbox',[p(1)-.055 p(2)+p(4)+.015 .045 .065],'String',char('A'+j-1),'FontName',S.Font,'FontSize',S.Panel,'FontWeight','bold','LineStyle','none','Margin',0,'FitBoxToText','off');
end
drawnow; set(f,'PaperUnits','centimeters','PaperSize',[S.Width S.Height],'PaperPosition',[0 0 S.Width S.Height],'PaperPositionMode','manual');
base=fullfile(out,name);
lineArtDpi=0;if S.WriteLineArtTIFF,lineArtDpi=S.LineArtDPI;end
a2_export_tight(f,base,S.PNGdpi,S.TIFFdpi,lineArtDpi);
end

function mirrorfigs(out,out_tex,S)
% Copy finished exports instead of rendering a second time.
if ~exist(out_tex,'dir')
    [ok,msg]=mkdir(out_tex);
    assert(ok,'Cannot create manuscript figure folder: %s',msg);
end
% Avoid copying files onto themselves, including when a custom output
% argument already points to the manuscript figure directory.
[ok1,a]=fileattrib(out);
[ok2,b]=fileattrib(out_tex);
assert(ok1&&ok2,'Cannot resolve figure output directories.');
if ispc
    sameFolder=strcmpi(a.Name,b.Name);
else
    sameFolder=strcmp(a.Name,b.Name);
end
if sameFolder,return;end

names={'fig01','fig02','fig03'};
suffixes={'.fig','.eps','.pdf','.tif','.png'};
if S.WriteLineArtTIFF
    suffixes{end+1}='_1200dpi.tif';
end
files={'figure_notes.txt'};
for i=1:numel(names)
    for j=1:numel(suffixes)
        files{end+1}=[names{i} suffixes{j}]; %#ok<AGROW>
    end
end
% Check every expected source file before overwriting manuscript copies.
for i=1:numel(files)
    assert(exist(fullfile(out,files{i}),'file')==2, ...
        'Missing generated figure export: %s',files{i});
end
for i=1:numel(files)
    src=fullfile(out,files{i});
    dst=fullfile(out_tex,files{i});
    [ok,msg]=copyfile(src,dst,'f');
    assert(ok,'Cannot copy %s to manuscript figures: %s',files{i},msg);
end
end
