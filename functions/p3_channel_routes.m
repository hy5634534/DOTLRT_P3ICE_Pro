function CH=p3_channel_routes(channels)
% Validated V-polarization routes. CH26 is sideband-only, never a full channel.
validateattributes(channels,{'numeric'},{'vector','nonempty','real','finite','integer','>=',1,'<=',26});
assert(numel(unique(channels))==numel(channels),'P3:DuplicateChannel','Duplicate channel request.');
assert(all(ismember(channels,[9 23 26])),'P3:UnsupportedChannel', ...
    'Supported routes: CH9 (89V), CH23 (165.5+/-0.75V), CH26 (176.31 sideband only). Requested: %s',mat2str(channels));
CH=repmat(struct('grp',0,'obsidx',0,'freqs',[],'note','','skip_sb',[],'ch',0),1,numel(channels));
for ci=1:numel(channels)
    ch=channels(ci); CH(ci).ch=ch;
    switch ch
        case 9
            CH(ci).grp=1;CH(ci).obsidx=9;CH(ci).freqs=89;
        case 23
            CH(ci).grp=2;CH(ci).obsidx=13;CH(ci).freqs=[164.75 166.25];
            CH(ci).note='两边带中心近似，habit LUT 最近节点 165.5 GHz';
        case 26
            CH(ci).grp=2;CH(ci).obsidx=16;CH(ci).freqs=[176.31 190.31];
            CH(ci).skip_sb=2;
            CH(ci).note='仅176.31边带；190.31超出habit LUT覆盖，CH26不合成';
    end
end
end
