function report=test_seg2_optics_replay(packets,output)
% Independent MATLAB integration; never invoke an optical MEX or RT.
pdir=fileparts(fileparts(mfilename('fullpath')));
q=load(fullfile(pdir,'tests','tp2f43f613_f495_49ac_a3f4_570274c20fc9','diagnostic.mat'),'F');
T=readtable(fullfile(output,'layers.csv'));
assert(height(T)==1680 && ~isfile(fullfile(output,'matlab_validation.json')));
maxrel=0;maxg=0;maxr=0;dd=8e-6;
for grp=1:2
    P=load(fullfile(packets,sprintf('group%d.mat',grp)));
    I=find(T.group==grp);
    for ii=1:numel(I)
        row=I(ii);j=find(P.fov==T.fov(row) & P.line==T.line(row));
        assert(isscalar(j));lev=T.level(row);pin=reshape(P.pin(j,lev,:),1,5);
        mu=pin(1);lam=pin(2);n0=pin(3);fr=pin(4);rr=pin(5);
        dth=(pi*900/(6*.0121))^(1/(1.9-3));
        if fr<=0,dgr=1e6;
        elseif fr>=1,dgr=(.0121/(rr*pi/6))^(1/(3-1.9));
        else
            cgp=rr*pi/6;
            for it=1:200
                a=(.0121/cgp)^(1/(3-1.9));
                b=(.0121/((1-fr)*cgp))^(1/(3-1.9));
                dep=6*.0121/(pi*(1.9-2))*(b^(1.9-2)-a^(1.9-2))/(b-a);
                new=pi/6*(rr*fr+dep*(1-fr));
                if abs((new-cgp)/new)<.01,cgp=new;break;end
                cgp=new;
            end
            dgr=(.0121/cgp)^(1/(3-1.9));
        end
        dm=(mu+1)/lam;lo=max(2e-6,dm/50);hi=min(.08,dm*50);
        if hi<=lo,hi=2*lo;end
        d=((max(1,ceil(lo/dd)):ceil(hi/dd))'-.5)*dd;
        d=d(d>dth & d<=dgr);
        nw=n0*d.^mu.*exp(-lam*d)*dd;
        d=d(nw>0);nw=nw(nw>0);assert(~isempty(d));
        C=q.F.groups{T.channel(row)}.C;h=T.habit_id(row);
        L=C.frequency_lut{T.sideband(row)}(:,:,h);L=L(L(:,1)>0,:);
        freqs=[89 165.5 176.31 179.91 181.31];[~,slot]=min(abs(C.frs(T.sideband(row))-freqs));
        assert(all(d>=L(1,1) & d<=L(end,1)));
        % Size first, temperature second (opposite evaluation order to Python).
        values=interp1(log10(L(:,1)),L(:,2+(slot-1)*9+(1:9)),log10(d),'linear');
        tc=min(max(P.atm(j,lev,3),190),270);
        if tc<=230,k=1;a=(tc-190)/40;else,k=2;a=(tc-230)/40;end
        opt=values(:,(k-1)*3+(1:3))*(1-a)+values(:,k*3+(1:3))*a;
        v=interp1(log10(L(:,1)),L(:,2),log10(d),'linear');
        r=sum(.0121*d.^1.9.*nw)/sum(917*pi/6*v.^3.*nw);
        ab=sum(opt(:,2).*nw)*r;sc=max(opt(:,1)-opt(:,2),0);
        gs=sum(opt(:,3).*sc.*nw);ss=sum(sc.*nw);gg=0;if ss>0,gg=gs/ss;end
        sca=ss*r;tr=(ss-gs)*r;
        actual=[ab sca tr];expected=[T.absorption_after_r_m1(row) T.scattering_after_r_m1(row) T.transport_scattering_after_r_m1(row)];
        maxrel=max(maxrel,max(abs(actual./expected-1)));
        maxg=max(maxg,abs(gg-T.g(row)));maxr=max(maxr,abs(r-T.r(row)));
    end
end
assert(maxrel<=1e-12 && maxg<=1e-12 && maxr<=1e-12,'P3:OpticalReplay','Independent optical audit mismatch');
report=struct('rows',height(T),'max_optical_relative_error',maxrel, ...
    'max_g_abs_error',maxg,'max_r_abs_error',maxr,'rt_calls',0,'native_optics_calls',0);
fid=fopen(fullfile(output,'matlab_validation.json'),'w');assert(fid>=0);
fprintf(fid,'%s',jsonencode(report));fclose(fid);
fprintf('SEG2_OPTICS_REPLAY_PASS rows=%d max_relative=%.12g max_g=%.12g max_r=%.12g RT=0\n',height(T),maxrel,maxg,maxr);
end
