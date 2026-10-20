function report=build_habit34_lut(rawroot)
% Preserve the nine-habit bank verbatim; append official TOR ice particles.
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(fullfile(pdir,'functions'));
source=fullfile(pdir,'data','arts34_sources_v1');
addpath(fullfile(source,'interface','DataInterfaces','Matlab'));
target=fullfile(pdir,'data','habit_lut_arts34_v1.mat');
assert(~isfile(target)&&~isfile([target '.json']),'P3:H34LUTExists','Preserve existing LUT');
ssdb_habits(rawroot);
old=load(fullfile(pdir,'data','habit_lut_allfreq_v1.mat'));
legacy=[1 29 33 8 28 22 18 20 21];
arts_ids=[legacy setdiff([1:24 26:34 36],legacy)];assert(numel(arts_ids)==34&&arts_ids(34)==36);
freqs5=old.freqs5;Tgrid=old.Tgrid;nf=numel(freqs5);
parts=cell(1,34);corrections=parts;habits=old.habits;
habits(10:34)={''};
nbin=zeros(1,34);nbin(1:9)=old.meta.nbin;
records=cell(1,25);
assert(isempty(gcp('nocreate')),'P3:H34Pool','Use an isolated MATLAB process');
cluster=parcluster('local');jobs=tempname(fullfile(pdir,'scratch'));mkdir(jobs);cluster.JobStorageLocation=jobs;
pool=parpool(cluster,8);poolguard=onCleanup(@()delete(pool)); %#ok<NASGU>
parfor h=10:34
    maxNumCompThreads(1);ssdb_habits(rawroot);
    folder=ssdb_habits(arts_ids(h));[~,name]=fileparts(folder);habits{h}=name;
    [folders,orientations]=ssdb_particle_folders(folder);
    k=find(strcmp(orientations,'totally_random'));assert(isscalar(k));
    [files,dm,dv]=ssdb_data_files(folders{k});[dm,order]=sort(dm);dv=dv(order);files=files(order);
    nb=numel(dm);L=zeros(nb,2+9*nf);G=zeros(nb,3*nf);L(:,1:2)=[dm dv];
    hashes=cell(nb,2);coverage=zeros(nb,4);clamps=[0 0];
    for b=1:nb
        hashes(b,:)={files{b}(numel(rawroot)+2:end),p3_file_md5(files{b})};
        [~,allfreq,alltemp]=ssdb_read_ncfile(files{b},[],[],true);
        below=allfreq(allfreq<=min(freqs5));above=allfreq(allfreq>=max(freqs5));
        assert(~isempty(below)&&~isempty(above),'P3:H34Coverage','Missing bracketing frequencies');
        [ssd,fv,tv,nodata]=ssdb_read_ncfile(files{b},[max(below) min(above)]);
        shape=ssd(1,1).ShapeData;
        L(b,1:2)=[shape.diameter_max shape.diameter_vol_eq]; % Filenames round small sizes to integer micrometres.
        assert(all(ismember(Tgrid,tv))&&all(freqs5>=min(fv)&freqs5<=max(fv)), ...
            'P3:H34Coverage','No extrapolation allowed for ARTS ID%d bin%d',arts_ids(h),b);
        coverage(b,:)=[min(allfreq) max(allfreq) min(alltemp) max(alltemp)];
        for t=1:3
            it=find(tv==Tgrid(t));assert(isscalar(it)&&~any(nodata(:,it)));
            degrees=[];
            for f=1:numel(fv),degrees=union(degrees,ssd(f,it).SingleScatteringData.za_scat(:));end
            angles=degrees*pi/180; % Official ssdb2assp convention: union of native angle grids.
            assert(angles(1)==0&&abs(angles(end)-pi)<1e-12&&all(diff(angles)>0));
            z=zeros(numel(fv),numel(angles));ext=zeros(numel(fv),1);absorb=ext;
            for f=1:numel(fv)
                s=ssd(f,it).SingleScatteringData;
                assert(isscalar(s.extMat_data)&&isscalar(s.absVec_data));
                assert(s.za_scat(1)==0&&s.za_scat(end)==180);
                z(f,:)=interp1(s.za_scat(:),s.phaMat_data(:,1,1,1,1),degrees,'linear');
                ext(f)=s.extMat_data;absorb(f)=s.absVec_data;
            end
            ev=interp1(fv,ext,freqs5,'linear');av=interp1(fv,absorb,freqs5,'linear');
            zv=interp1(fv,z,freqs5,'linear');
            gv=trapz(angles,zv.*(cos(angles).*sin(angles))',2)./trapz(angles,zv.*sin(angles)',2);
            assert(all(isfinite(gv))&&all(abs(gv)<=1)&&all(isfinite(ev))&&all(isfinite(av)));
            clamps=clamps+[nnz(av<0|av>ev) nnz(ev<0)];av=max(0,min(av,ev));ev=max(0,ev);
            for f=1:nf
                L(b,2+(f-1)*9+(t-1)*3+(1:3))=[ev(f) av(f) gv(f)];
                G(b,(f-1)*3+t)=forward_g(zv(f,:)',angles);
            end
        end
        if mod(b,10)==0,fprintf('H34_BIN_PROGRESS internal_id=%d bins=%d/%d\n',h,b,nb);end
    end
    % Same duplicate-Dmax averaging convention as the inherited bank builder.
    [dm,order]=sort(L(:,1));L=L(order,:);G=G(order,:);
    [unique_dm,~,group]=unique(dm);merged=zeros(numel(unique_dm),size(L,2));mergedG=zeros(numel(unique_dm),size(G,2));
    for b=1:numel(unique_dm),merged(b,:)=mean(L(group==b,:),1);mergedG(b,:)=mean(G(group==b,:),1);end
    assert(all(diff(merged(:,1))>0)&&all(merged(:,2)>0));
    parts{h}=merged;corrections{h}=mergedG;nbin(h)=size(merged,1);
    records{h-9}=struct('internal_id',h,'arts_id',arts_ids(h),'name',name, ...
        'source_bins',nb,'effective_bins',nbin(h),'files',{hashes},'coverage',coverage,'clamps_abs_ext',clamps);
    fprintf('H34_LUT_PROGRESS internal_id=%d arts_id=%d source_bins=%d effective_bins=%d\n',h,arts_ids(h),nb,nbin(h));
end
maxbin=max([40 nbin]);habit_lut=zeros(maxbin,size(old.habit_lut,2),34);gcorr_lut=zeros(maxbin,size(old.gcorr_lut,2),34);
habit_lut(1:40,:,1:9)=old.habit_lut;gcorr_lut(1:40,:,1:9)=old.gcorr_lut;
for h=10:34,habit_lut(1:nbin(h),:,h)=parts{h};gcorr_lut(1:nbin(h),:,h)=corrections{h};end
meta=old.meta;meta.habits=habits;meta.nbin=nbin;meta.arts_ids=arts_ids;meta.internal_ids=1:34;
meta.catalog='ARTS34_v1';meta.source_version='1.1.0';meta.source_record='https://zenodo.org/records/4646605';
meta.legacy_bank_md5=p3_file_md5(fullfile(pdir,'data','habit_lut_allfreq_v1.mat'));
meta.dmax_range=zeros(34,2);
for h=1:34,meta.dmax_range(h,:)=[habit_lut(1,1,h) habit_lut(nbin(h),1,h)];end
meta.policy='Legacy nine slots unchanged; appended official TOR ice data; linear frequency interpolation; no extrapolation; duplicate Dmax means; gcorr disabled';
assert(nbin(arts_ids==24)==200,'P3:H34SphereBins','Retain all 200 IceSphere bins');
assert(isequaln(habit_lut(1:40,:,1:9),old.habit_lut)&&isequaln(gcorr_lut(1:40,:,1:9),old.gcorr_lut));
save(target,'habit_lut','gcorr_lut','meta','freqs5','Tgrid','habits','-v7.3');
downloads=jsondecode(fileread(fullfile(source,'download_manifest.json')));
report=struct('passed',true,'catalog',meta.catalog,'arts_ids',arts_ids,'internal_ids',1:34, ...
    'names',{habits},'nbin',nbin,'maxbin',maxbin,'frequencies_Hz',freqs5,'temperatures_K',Tgrid, ...
    'legacy_bank_md5',meta.legacy_bank_md5,'legacy_slots_exact',true,'source_version','1.1.0', ...
    'sources',downloads,'new_habits',{records},'lut_md5',p3_file_md5(target),'gcorr_enabled',false,'build_workers',8);
fid=fopen([target '.json'],'w');assert(fid>=0);fprintf(fid,'%s',jsonencode(report));fclose(fid);
fprintf('H34_LUT_ASSERT_PASS habits=34 sphere_bins=200 legacy_slots_exact=1 maxbin=%d\n',maxbin);
end

function gc=forward_g(z,angles)
cut=2*pi/180;i=find(angles>=cut,1);th=angles(1:3);zz=z(1:3);
gc=NaN;if any(zz<=0),return;end
p=polyfit(th.^2,log(zz),1);b=-p(1);A=exp(p(2));if ~(b>0)||~isfinite(b)||~isfinite(A),return;end
x=b*cut^2;I0=A*(1-exp(-x))/(2*b);I1=A*((1-exp(-x))/(2*b)-(1-exp(-x)*(1+x))/(4*b^2));
gc=(I1+trapz(angles(i:end),z(i:end).*cos(angles(i:end)).*sin(angles(i:end))))/ ...
    (I0+trapz(angles(i:end),z(i:end).*sin(angles(i:end))));
end
