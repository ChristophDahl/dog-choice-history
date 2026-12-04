function S=a2_figure_style
% Restrained monochrome publication style (MATLAB R2020a).
S.Font='Arial'; S.Tick=9; S.Label=10; S.Panel=11; S.Legend=8;
S.Width=17.4; S.Height=7.4; % cm
S.AxisLine=.65; S.Line=.95; S.Marker=4.5; S.Scatter=13;
S.Modality=repmat([.32 .32 .32],3,1);
S.Cohort=[.08 .08 .08; .48 .48 .48];
S.Reference=[.65 .65 .65]; S.Point=[.08 .08 .08];
S.PNGdpi=300; S.TIFFdpi=600; S.LineArtDPI=1200;
S.Visible='on'; S.WriteLineArtTIFF=false;
end
