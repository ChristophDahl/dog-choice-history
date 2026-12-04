function a2_export_tight(f,base,pngDpi,tiffDpi,lineArtDpi)
% Export the complete figure, including figure-level panel labels and legends.
% MATLAB R2020a+; preserve vector content for PDF/EPS. No axes relayout.
if nargin<5,lineArtDpi=0;end
drawnow;
set(f,'Color','w','InvertHardcopy','off');
savefig(f,[base '.fig']);
exportgraphics(f,[base '.pdf'],'ContentType','vector','BackgroundColor','white');
exportgraphics(f,[base '.png'],'Resolution',pngDpi,'BackgroundColor','white');
exportgraphics(f,[base '.tif'],'Resolution',tiffDpi,'BackgroundColor','white');
% R2020a EPS export uses print's default tight bounding box (not -loose).
print(f,[base '.eps'],'-depsc2','-painters');
if lineArtDpi>0
    exportgraphics(f,[base '_1200dpi.tif'],'Resolution',lineArtDpi,'BackgroundColor','white');
end
end
