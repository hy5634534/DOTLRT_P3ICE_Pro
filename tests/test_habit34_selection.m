function report=test_habit34_selection(file,backup)
% Exact nine-habit regression plus controlled extra-candidate/tie cases.
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(fullfile(pdir,'functions'));
L=load(fullfile(pdir,'data','habit_lut_L4.mat'));q=load(file,'fixture');F=q.fixture;
oldfile=fullfile(backup,'DOTLRT_P3ICE_Pro','functions','p3_seg4_select_layer_cached.m');
assert(isfile(oldfile));oldtext=fileread(oldfile);
work=tempname(fullfile(pdir,'scratch'));mkdir(work);
fid=fopen(fullfile(work,'old_habit34_selector.m'),'w');fprintf(fid,'%s',strrep(oldtext,'=p3_seg4_select_layer_cached(', '=old_habit34_selector('));fclose(fid);
addpath(work);guard=onCleanup(@()rmpath(work)); %#ok<NASGU>
n=0;
for ci=[9 23]
    G=F.groups{ci};
    for i=1:size(G.P3.p3inA,1)
        pin=reshape(G.P3.p3inA(i,:,:),60,5);
        for lv=2:60
            v=pin(lv,:);if ~(v(1)>=0&&v(2)>0&&v(3)>0),continue;end
            a=cell(1,10);b=a;
            [a{:}]=old_habit34_selector(v(4),v(5),v(1),v(2),v(3),L.habit_lut,L.meta,.5,.5,1e-6,8e-6);
            [b{:}]=p3_seg4_select_layer_cached(v(4),v(5),v(1),v(2),v(3),L.habit_lut,L.meta,.5,.5,1e-6,8e-6);
            assert(isequaln(a,b),'P3:H34SelectorLegacy','Nine-habit selection changed');n=n+1;
        end
    end
end
d=logspace(-6,log10(.08),200)';dv=(6*.0242*d.^1.9/(917*pi)).^(1/3);
H=zeros(200,2,34);H(:,1,:)=repmat(d,1,1,34);H(:,2,:)=repmat(dv,1,1,34);H(:,2,1:9)=1.7*H(:,2,1:9);
m=struct('nbin',repmat(200,1,34));args={.5,400,0,1000,1e6};a=cell(1,10);b=a;
[a{:}]=p3_seg4_select_layer_cached(args{:},H,m,.5,.5,1e-6,8e-6);
[b{:}]=p3_seg4_select_layer(args{:},H,m,.5,.5,1e-6,8e-6);
assert(a{1}==10&&a{3}>=.5&&a{4}==0&&abs(a{2}-1)<.01);
assert(a{1}==b{1}&&max(abs(cell2mat(a(2:end))-cell2mat(b(2:end))))<1e-10);
m9=m;m9.nbin=m.nbin(1:9);c=cell(1,10);
[c{:}]=p3_seg4_select_layer_cached(args{:},H(:,:,1:9),m9,.5,.5,1e-6,8e-6);
assert(a{5}<=c{5}&&c{4}==1,'P3:H34Minimum','Expanded same-grid minimum worsened');
short=H;short(:,1,:)=short(:,1,:)*1e-5;
ch=p3_seg4_select_layer_cached(args{:},short,m,.5,.5,1e-6,8e-6);assert(isempty(ch),'P3:H34Coverage','Below-threshold coverage must be rejected');
pin=zeros(60,5);pin(2:6,:)=repmat([0 1000 1e6 .5 400],5,1);
B=p3_seg4_select_col_cached(1,1,pin,H,m,.5,.5,1e-6,8e-6);B.fov=ones(height(B),1);B.line=B.fov;
P=struct('fv',1,'li',1,'np',1,'p3inA',reshape(pin,1,60,5));
[B,stats]=p3_refine_selection_cached(P,B,H,m,.5,.5,1e-6,false,2e-6);
assert(stats.checked==5&&stats.unstable==0);P=p3_finalize_selection(P,B);assert(all(P.seg4ids(2:6)==10));
B.flag_fallback(:)=1;P=p3_finalize_selection(P,B);assert(all(P.seg4ids==0));
report=struct('passed',true,'legacy_layers_exact',n,'synthetic_winner',a{1},'mass_scale',a{2}, ...
    'coverage',a{3},'minimum_34',a{5},'minimum_9',c{5},'refinement_checked',stats.checked,'bins',200);
out=fullfile(pdir,'tests','habit34_selection_v1.json');assert(~isfile(out));fid=fopen(out,'w');fprintf(fid,'%s',jsonencode(report));fclose(fid);
fprintf('H34_SELECTION_ASSERT_PASS legacy_layers=%d winner=10 bins=200 coverage_rejection=1 refinement=5 fallback=0\n',n);
end
