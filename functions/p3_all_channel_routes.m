function CH=p3_all_channel_routes(channels)
% Full L1 channel definitions. Polarizations follow the scene HDF Description,
% including V for CH19 and CH24:26 (the legacy helper incorrectly used H).
validateattributes(channels,{'numeric'},{'vector','nonempty','real','finite','integer','>=',1,'<=',26});
assert(numel(unique(channels))==numel(channels),'P3:DuplicateChannel','Duplicate channel request');
centers=[10.65 10.65 18.7 18.7 23.8 23.8 36.5 36.5 89 89 50.3 50.3 52.61 52.61 53.24 53.24 53.75 53.75];
CH=repmat(struct('grp',0,'obsidx',0,'freqs',[],'note','','skip_sb',[], ...
    'ch',0,'path','','pol_index',0,'polarization','','optical_frequency_policy',''),1,numel(channels));
for k=1:numel(channels)
    ch=channels(k);CH(k).ch=ch;CH(k).grp=1+(ch>10);CH(k).obsidx=ch-10*(ch>10);
    if ch<=18
        CH(k).freqs=centers(ch);CH(k).pol_index=2-mod(ch+1,2);
    else
        CH(k).pol_index=2;
        if ch<=22
            offsets=[3.2 2.1 1.4 1.2];CH(k).freqs=118.7503+[-1 1]*offsets(ch-18);
        elseif ch==23
            CH(k).freqs=[164.75 166.25];
        else
            offsets=[2 3.4 7];CH(k).freqs=183.31+[-1 1]*offsets(ch-23);
        end
    end
    if CH(k).pol_index==2,CH(k).polarization='V';else,CH(k).polarization='H';end
    if all(CH(k).freqs<89)
        CH(k).path='HG';CH(k).optical_frequency_policy='original spherical MEX, phase_matrix=0';
    else
        CH(k).path='MPH';
        if ismember(ch,[9 10 23])
            CH(k).optical_frequency_policy='frozen L4 nodes; preserve approved 89/CH23 optics';
        else
            CH(k).optical_frequency_policy='SSD optics interpolated at actual sideband frequency';
        end
    end
    CH(k).note=sprintf('%s; %s; %s',CH(k).path,CH(k).polarization,CH(k).optical_frequency_policy);
end
end
