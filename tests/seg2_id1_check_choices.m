function seg2_id1_check_choices(groups,pdir)
% Stop before RT if preparation differs from saved whole-scene G16 IDs.
file=fullfile(fileparts(pdir),'data','snow_sea','20240113_1844_1150to1250', ...
    'DOTLRT_TB_20240113_1844_1150to1250_MPH_G16_CloudGamma.mat');
Q=load(file,'freeze');reference=Q.freeze.choice_groups;
assert(~isempty(groups));
for i=1:numel(groups)
    a=groups(i);j=find([reference.group]==a.group & strcmp({reference.path},a.path));assert(isscalar(j));
    b=reference(j);[found,ix]=ismember([a.fov(:) a.line(:)],[b.fov(:) b.line(:)],'rows');assert(all(found));
    bv=b.valid(ix);assert(isequal(a.valid(:),bv(:)),'P3:Seg2PrepValid','Preparation validity changed');
    if size(b.seg4ids,2)==1,ids=b.seg4ids;else,ids=b.seg4ids(:,ix);end
    assert(isequal(double(a.seg4ids),double(ids)),'P3:Seg2Seg4Changed','Saved full-scene seg4 IDs changed');
end
fprintf('SEG2_ID1_CHOICES_PASS groups=%d saved_seg4_ids_identical=1\n',numel(groups));
end
