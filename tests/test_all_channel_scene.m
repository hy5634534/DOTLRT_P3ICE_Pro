function report=test_all_channel_scene(reference_online)
% Actual scene preprocessing and channel assembly, bounded to 3/1 pixels.
if nargin<1,reference_online=true;end
pdir=fileparts(fileparts(mfilename('fullpath')));
addpath(pdir,fullfile(pdir,'tests'),fullfile(pdir,'functions'),fullfile(pdir,'functions','vendor'),fullfile(pdir,'mex'));
[~,tag]=fileparts(tempname);
cfg=struct('flag_downsample',1,'fov_subset',[1 260 268],'line_subset',34, ...
    'MWRI_frequency_channel',1:26,'CHUNK',2,'flag_parallel',0,'num_workers',1, ...
    'flag_imaging',0,'flag_beam_convolve',0,'mode','continue', ...
    'high_reference_online',reference_online,'run_label',['all_channel_scene_' tag]);
if ~reference_online,cfg.fov_subset=167;end
result=p3_test_scene('all',cfg);R=load(result.file);
assert(R.meta_out.nfail==0&&R.meta_out.nretry==0);
counts=arrayfun(@(ch)nnz(R.valid_mask(:,:,ch)),1:26);
if reference_online
    assert(all(counts>=2),'P3:AllChannelMissing','Need at least two valid scene pixels in every channel');
    check_reference_columns(pdir,R,cfg);
else
    assert(all(counts==1),'P3:AllChannelMissing','Clear-column default route must produce all 26 channels');
end
again=p3_test_scene('all',cfg);A=load(again.file);
assert(A.meta_out.nrt==0&&isequaln(R.TbMap,A.TbMap)&&isequaln(R.TbMap_raw,A.TbMap_raw));
assert(A.meta_out.nreused==26*numel(cfg.fov_subset));
if reference_online,checked_delta=0;else,checked_delta=[];end
report=struct('passed',true,'reference_online',logical(reference_online), ...
    'channels',1:26,'valid_counts',counts,'nrt_first',R.meta_out.nrt,'nrt_replay',0, ...
    'max_delta_to_direct_reference_K',checked_delta,'zero_RT_replay',true,'beam_tested',false, ...
    'reference_columns_checked',logical(reference_online),'file',result.file, ...
    'backend_choices',R.meta_out.backend_choices,'run_identity',R.meta_out.run_identity);
if reference_online,stage='reference';else,stage='default';end
file=fullfile(pdir,'results',['all_channel_scene_' stage '_v1.mat']);assert(~isfile(file));save(file,'report');
fid=fopen([file '.json'],'w');fprintf(fid,'%s',jsonencode(report));fclose(fid);
fprintf('ALL_CHANNEL_SCENE_PASS stage=%s counts=%s direct_reference_checked=%d replay_RT=0\n',stage,mat2str(counts),reference_online);
end

function check_reference_columns(pdir,R,cfg)
F=all_frequency_fixture();C=p3_all_channel_routes(1:26);
Q=load(fullfile(pdir,'results',R.meta_out.freeze_file),'freeze');freeze=Q.freeze;
assets=R.meta_out.asset_hashes;
wrf=assets{find(contains(assets(:,1),'wrfout_d01_3km_P3_'),1),1};
hdf=assets{find(endsWith(assets(:,1),'.HDF'),1),1};
pixels=unique([cfg.fov_subset(:) repmat(34,numel(cfg.fov_subset),1);265 38],'rows');
ix=sub2ind(size(R.Lat_MWRI_imag),pixels(:,1),pixels(:,2));
G=p3_wrf_to_pixels(wrf,R.Lat_MWRI_imag(ix),R.Long_MWRI_imag(ix),fullfile(pdir,'data','wrf_txt'));
ap=G.ap;
ai=DOTLRT_atmosphere_inputs('validation','validation',ap{2},ap{4},ap{5},ap{6},ap{7}, ...
    ap{9},ap{10},ap{22},ap{8},ap{11},ap{1},ap{14},'snow_sea',0);
SS=scatteredInterpolant(F.observation.obs.Lon(:),F.observation.obs.Lat(:),double(F.ap{19}(:)),'linear','nearest');
sss=SS(R.Long_MWRI_imag(ix),R.Lat_MWRI_imag(ix));
zen1=double(h5read(hdf,'/S1/Geolocation/Sensor_Zenith'))*.01;
for ch=1:26
    P=load(freeze.channels(ch).prepcache,'P3');P=P.P3;
    for fv=cfg.fov_subset
        li=34;if ~R.valid_mask(fv,li,ch),continue;end
        pp=find(P.fv==fv&P.li==li,1);
        if ch<=10
            j=find(pixels(:,1)==fv&pixels(:,2)==li,1);
            atm=squeeze(ai(j,1,:,:));zen=zen1(fv,1150+li);
            tsk=ap{14}(j);uv=[ap{12}(j) ap{13}(j)];salt=sss(j);
        else
            j=find(F.columns(:,1)==fv&F.columns(:,2)==li,1);atm=F.atmosphere{j};
            zen=F.observation.obs.Zen(fv,li);tsk=F.ap{14}(fv,li);uv=[F.ap{12}(fv,li) F.ap{13}(fv,li)];salt=F.ap{19}(fv,li);
        end
        tb=zeros(1,numel(C(ch).freqs));
        for k=1:numel(C(ch).freqs)
            fr=C(ch).freqs(k);sf=zeros(9,3);
            for a=1:9
                ang=(a-1)*10;[~,r]=calcemis(fr,ang,0,1,[tsk F.f5],uv,salt);sf(a,:)=[ang r(1) r(2)];
            end
            out=cell(1,8);
            if strcmp(C(ch).path,'HG')
                out=p3_low_hg_rt(407,zen,[fr 0 0 200 .05],8,9,sf,60,atm);
            else
                if ismember(ch,[9 10 23]),lut=F.L4.habit_lut;gc=F.L4.gcorr_lut;
                else,[lut,gc]=p3_lut_at_frequency(F.bank,fr);end
                [out{:}]=mex_matlab_mrt_P3ICE_MPH_DD4_ONLINE_V1(407,zen,1,[fr 0 0 200 .05],8,9,sf,60, ...
                    atm,0,1,squeeze(P.p3inA(pp,:,:)),1,lut,gc,[1 0 0 1],F.sel,P.seg4ids(:,pp));
            end
            tb(k)=out{1}(C(ch).pol_index);
        end
        assert(isequaln(mean(tb),R.TbMap_raw(fv,li,ch)), ...
            'P3:AllChannelReference','CH%d pixel %d differs from direct HG/MPH reference',ch,fv);
    end
end
end
