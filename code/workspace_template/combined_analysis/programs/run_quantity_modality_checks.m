function run_quantity_modality_checks
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));addpath(fullfile(root,'shared'));
levels=["Vis";"Aud";"AudVis"];D=table(repelem(["A";"B"],12),repmat(repelem(levels,4),2,1),repmat([-1;-0.5;0.5;1],6,1),double(mod((1:24)',3)==0),'VariableNames',{'Dog','Condition','Evidence','Y'});
for m=0:7
 [X,n,C]=bdq_design(D,m,levels);assert(size(X,2)==numel(n)&&rank(X)==size(X,2));
 % At ratio 2:1 all encodings must agree; target sign flips sensitivity only.
 A=D(1:2,:);A.Evidence=[1;-1];Z=bdq_design(A,m,levels);assert(abs(Z(1,2)-1)<1e-12&&abs(Z(2,2)+1)<1e-12);
end
[X,~,C]=bdq_design(D,3,levels);H=bd_emp_prepare(D,X,C,3,13);z=[.2;.7;-.2;.3;.1;-.3;repmat(log((.7-.025)/(6-.7)),2,1)];tr=true(height(D),1);tr([1 7 13 20])=false;
[f,g,p]=bdq_predict(z,H,tr,5);[f0,g0]=bd4_emp_eval(z,H,tr,5,false);assert(abs(f-f0)<1e-10&&max(abs(g-g0))<1e-10);
H.y(~tr)=1-H.y(~tr);for j=1:numel(H.groups),for k=1:numel(H.groups{j}),a=H.groups{j}(k).idx;H.groups{j}(k).y=H.y(a);end,end
[f2,g2,p2]=bdq_predict(z,H,tr,5);assert(abs(f-f2)<1e-10&&max(abs(g-g2))<1e-10&&max(abs(p-p2))<1e-10,'Held-out outcome leakage');
assert(all(p>0&p<1));fprintf('All quantity modality synthetic checks passed.\n');
end
