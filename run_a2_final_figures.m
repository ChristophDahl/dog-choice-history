function run_a2_final_figures(out,mirror,workspace,uncertaintyDir,inp)
% Publication figures 01--06 and supplementary S01. MATLAB R2020a, base MATLAB only.
% No refitting. Tables are rebuilt from archived results by build_final_inventory.py.
% Put this file and publication_final_inputs together at the project root.
root=fileparts(mfilename('fullpath'));
if nargin<1 || isempty(out), out=fullfile(root,'figures','publication_final_a2'); end
if nargin<2 || isempty(mirror), mirror=fullfile(root,'manuscript','figures'); end
if nargin<5||isempty(inp),inp=fullfile(root,'reference','publication_final_inputs');end
assert(exist(inp,'dir')==7,'Missing publication_final_inputs directory.');
if ~exist(out,'dir'), mkdir(out); end
if ~exist(mirror,'dir'), mkdir(mirror); end
if nargin<3,workspace=[];end
if nargin<4,uncertaintyDir=[];end
run_a2_base_figures(workspace,uncertaintyDir,out,mirror);
S.Font='Arial'; S.Tick=9; S.Label=10; S.Panel=11; S.Line=.85; S.Marker=4.5;
S.Black=[.12 .12 .12]; S.Gray=[.53 .53 .53]; S.Ref=[.68 .68 .68];
% FIG 4: observed response runs and prediction gains over immediate history.
D=loadtable(inp,'run_bins.csv'); C=loadtable(inp,'history_contrasts.csv');
assert(height(D)==8 && sum(D.N)==1752 && height(C)==4,'Unexpected run/prediction data.');
[f,a]=makefig(S,[.10 .19 .36 .65; .69 .19 .28 .65],7.8);
h=gobjects(2,1);
for j=1:2
    T=sortrows(D(D.TargetOpposesPreviousChoice==j-1,:),'RunBin4Plus');
    col=S.Black; sym='o'; ls='-';
    if j==2,col=S.Gray; sym='s'; ls='--';end
    h(j)=plot(a(1),T.RunBin4Plus,T.RepeatFraction,ls,'Color',col,'Marker',sym,'MarkerSize',S.Marker,'MarkerFaceColor',col,'LineWidth',S.Line);
end
xlim(a(1),[.7 4.3]);ylim(a(1),[.25 .95]);xticks(a(1),1:4);xticklabels(a(1),{'1','2','3','4+'});yticks(a(1),.3:.2:.9);
plot(a(1),[.7 4.3],[.5 .5],'--','Color',S.Ref,'HandleVisibility','off');
xlabel(a(1),'Length of preceding choice run'); ylabel(a(1),'Response repetition (proportion)');
lg=legend(a(1),h,{'Target agrees','Target opposes'},'Orientation','horizontal','Box','off','FontSize',8,'Interpreter','none','AutoUpdate','off');
lg.Units='normalized';drawnow;p=lg.Position;
p(1)=max(.015,min(.985-p(3),.28-p(3)/2));p(2)=.975-p(4);lg.Position=p;
set(a(1),'Position',[.10 .19 .36 .65]);
forest(a(2),1000*C.Estimate,1000*C.Lower,1000*C.Upper,{'Target runs','Both run types','Choice runs','Choice runs (bait adj.)'},S);
xlabel(a(2),'Log-loss reduction (\times10^{-3})');
for j=1:numel(a), a(j).XLabel.FontSize=S.Label; a(j).YLabel.FontSize=S.Label; end
exportfig(f,a,out,mirror,'fig04',S,7.8);
% FIG 5: paired changes in no-bait models; bait order parameters separately.
D=loadtable(inp,'paired_bias_reductions.csv'); B=loadtable(inp,'stage2_parameter_intervals.csv');
D=D(D.Reference=="E_Target" & D.Alternative=="H_Runs",:);
assert(height(D)==3,'Expected 3 paired bias reductions.');
[f,a]=makefig(S,[.25 .18 .24 .67; .73 .18 .23 .67],7.8);
forest(a(1),D.Estimate,D.Lower,D.Upper,{'AV spatial intercept','Between-dog SD','Dog-modality SD'},S); xlabel(a(1),'Paired reduction (log odds)');
keys=["FirstBaitSide_Vis";"FirstBaitSide_Aud";"FirstBaitSide_AudVis"];
vals=zeros(3,3);
for j=1:3
    T=B(B.Model=="Bait_Runs" & B.Parameter==keys(j),:);assert(height(T)==1 && T.N==200);vals(j,:)=[T.Estimate T.Lower T.Upper];
end
forest(a(2),vals(:,1),vals(:,2),vals(:,3),{'Visual','Auditory','Audiovisual'},S);xlabel(a(2),'First-baited side coefficient');
exportfig(f,a,out,mirror,'fig05',S,7.8);
% FIG 6: hierarchical recovery and empirical/simulated profile comparison.
D=loadtable(inp,'hierarchical_recovery_summary.csv'); G=loadtable(inp,'hierarchical_recovery_replicates.csv'); P=loadtable(inp,'hierarchical_profile_comparison.csv'); E=loadtable(inp,'hierarchical_empirical_scores.csv');
D=D(D.Method=="Free",:); E=E(E.Method=="Free",:);assert(height(D)==4 && height(G)==400 && height(E)==1);
cases=["Static";"StaticMid";"StaticHigh";"Runs"]; labels={'Static (1\times)','Static (1.5\times)','Static (2\times)','History'};
[f,a]=makefig(S,[.22 .20 .31 .64; .65 .20 .32 .64],8.5);
for j=1:4
    T=G(G.Scenario==cases(j),:);assert(height(T)==100 && all(T.FreeAccepted==1));
    % Deterministic symmetric jitter (not new random sampling).
    jit=.18*sin((1:100)'*2.3999632297);
    plot(a(1),1000*T.FreeGain,j+jit,'.','Color',[.72 .72 .72],'MarkerSize',5);
    Q=D(D.Scenario==cases(j),:);assert(height(Q)==1);
    hline(a(1),j,1000*Q.MeanGain,1000*Q.P025Gain,1000*Q.P975Gain,S.Black,S);
end
set(a(1),'YDir','reverse','YLim',[.5 4.5],'YTick',1:4,'YTickLabel',labels,'TickLabelInterpreter','tex');
plot(a(1),[0 0],[.5 4.5],'--','Color',S.Ref);e=1000*E.RunGain;plot(a(1),[e e],[.5 4.5],'-','Color',S.Black,'LineWidth',1.05);
xlabel(a(1),'Log-loss reduction (\times10^{-3})');
% Display means and central simulation ranges for three interpretable profiles.
metrics=["MeanAbsLI";"MeanRepeat";"MeanRun4Plus"]; mlabels={'|LI|','Repeat','Run \geq 4'};
colors=[.70 .70 .70; .48 .48 .48; .15 .15 .15]; sel=["Static";"StaticHigh";"Runs"]; symbols={'o','s','d'};hh=gobjects(4,1);
for k=1:3
    for j=1:3
        T=P(P.Modality=="All" & P.Metric==metrics(k) & P.Scenario==sel(j),:);assert(height(T)==1);
        x=k+(j-2)*.17;
        plot(a(2),[x x],[T.SimP025 T.SimP975],'-','Color',colors(j,:),'LineWidth',S.Line,'HandleVisibility','off');
        hh(j)=plot(a(2),x,T.SimMean,symbols{j},'Color',colors(j,:),'MarkerFaceColor',colors(j,:),'MarkerSize',S.Marker,'LineStyle','none');
        if j==1, emp=T.Empirical;end
    end
    hh(4)=plot(a(2),k+.32,emp,'x','Color',S.Black,'MarkerSize',6,'LineWidth',1.1,'LineStyle','none');
end
xlim(a(2),[.6 3.55]);xticks(a(2),1:3);xticklabels(a(2),mlabels);set(a(2),'TickLabelInterpreter','tex');ylim(a(2),[.05 .8]);ylabel(a(2),'Cell-averaged proportion / index');
lg=legend(a(2),hh,{'Static','Static (2\times)','History','Empirical'},'Orientation','horizontal','Box','off','FontSize',8,'Interpreter','tex','AutoUpdate','off');
set(a(2),'Position',[.65 .20 .32 .64]);
for j=1:numel(a), a(j).XLabel.FontSize=S.Label; a(j).YLabel.FontSize=S.Label; end
legendband(a,lg,.50);
exportfig(f,a,out,mirror,'fig06',S,8.5);
% Supplementary recovery control: paired fixed-vs-free gain scatter.
T=G(G.Scenario=="StaticHigh",:);assert(height(T)==100 && all(T.FixedAccepted==1));
[f,a]=makefig(S,[.22 .20 .64 .65],10); f.Position(3)=10;
plot(a,1000*T.FixedGain,1000*T.FreeGain,'o','Color',S.Gray,'MarkerSize',3.5,'LineWidth',.65);
q=1000*[T.FixedGain;T.FreeGain]; lim=[min(q)-2 max(q)+2]; xlim(a,lim);ylim(a,lim);axis(a,'square');
plot(a,lim,lim,'-','Color',S.Ref);plot(a,[0 0],lim,'--','Color',S.Ref);plot(a,lim,[0 0],'--','Color',S.Ref);
xlabel(a,'Fixed variance gain (\times10^{-3})');ylabel(a,'Free variance gain (\times10^{-3})');
exportfig(f,a,out,mirror,'figS01',S,10,10,false);
fprintf('Final figure exports: %s\nManuscript copies: %s\n',out,mirror);
end
function T=loadtable(inp,file)
T=readtable(fullfile(inp,file),'TextType','string','ReadVariableNames',true);
end
function [f,a]=makefig(S,p,heightcm)
f=figure('Color','w','Units','centimeters','Position',[2 2 17.4 heightcm],'Visible','on','Renderer','painters');
a=gobjects(size(p,1),1);
for j=1:size(p,1)
    a(j)=axes('Parent',f,'Position',p(j,:),'FontName',S.Font,'FontSize',S.Tick,'LineWidth',.65,'TickDir','out','Box','off','TickLength',[.018 .018],'Layer','top','NextPlot','add','XColor',S.Black,'YColor',S.Black);
end
end
function forest(a,v,l,u,labels,S)
for j=1:numel(v),hline(a,j,v(j),l(j),u(j),S.Black,S);end
set(a,'YDir','reverse','YTick',1:numel(v),'YTickLabel',labels,'YLim',[.5 numel(v)+.5],'TickLabelInterpreter','none');
lo=min([0;l(:)]);hi=max([0;u(:)]);pad=max((hi-lo)*.09,eps);xlim(a,[lo-pad hi+pad]);
plot(a,[0 0],[.5 numel(v)+.5],'--','Color',S.Ref,'HandleVisibility','off');
end
function hline(a,y,v,l,u,col,S)
plot(a,[l u],[y y],'-','Color',col,'LineWidth',S.Line,'HandleVisibility','off');
plot(a,[l l],y+[-.065 .065],'-','Color',col,'LineWidth',S.Line,'HandleVisibility','off');plot(a,[u u],y+[-.065 .065],'-','Color',col,'LineWidth',S.Line,'HandleVisibility','off');
plot(a,v,y,'o','Color',col,'MarkerFaceColor',col,'MarkerSize',S.Marker);
end
function legendband(ax,lg,centerX)
% Shared legend below both panels, clear of tick and axis labels.
lg.Units='normalized';
for k=1:numel(ax), ax(k).Units='normalized'; end
drawnow;
p=lg.Position;
p(1)=max(.015,min(centerX-p(3)/2,.985-p(3)));
p(2)=.025;
lg.Position=p;
drawnow;
% Account for the deepest x-axis decoration on either panel.
inset=0;
for k=1:numel(ax)
    ti=ax(k).TightInset;
    inset=max(inset,ti(2));
end
bottom=max(.22,p(2)+p(4)+inset+.025);
for k=1:numel(ax)
    q=ax(k).Position;
    top=q(2)+q(4);
    q(2)=bottom;
    q(4)=top-bottom;
    assert(q(4)>0,'Insufficient vertical space for bottom legend.');
    ax(k).Position=q;
end
drawnow;
lg.Position=p;
end

function exportfig(f,a,out,mirror,name,S,heightcm,widthcm,panels)
if nargin<9,widthcm=17.4;end
if nargin<10,panels=true;end
for j=1:numel(a)
    a(j).XLabel.FontSize=S.Label;a(j).YLabel.FontSize=S.Label;
    if panels
        p=a(j).Position;annotation(f,'textbox',[p(1)-.055 p(2)+p(4)+.025 .04 .05],'String',char('a'+j-1),'FontName',S.Font,'FontSize',S.Panel,'FontWeight','bold','LineStyle','none','Margin',0);
    end
end
drawnow;set(f,'PaperUnits','centimeters','PaperSize',[widthcm heightcm],'PaperPosition',[0 0 widthcm heightcm],'PaperPositionMode','manual');
base=fullfile(out,name);a2_export_tight(f,base,300,600);
[ok1,p1]=fileattrib(out);[ok2,p2]=fileattrib(mirror);assert(ok1 && ok2);
if ~strcmpi(p1.Name,p2.Name)
    for ext={'.fig','.eps','.pdf','.tif','.png'},copyfile([base ext{1}],fullfile(mirror,[name ext{1}]),'f');end
end
end
