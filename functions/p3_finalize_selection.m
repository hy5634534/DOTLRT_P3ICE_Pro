function P3=p3_finalize_selection(P3,SEL)
% One authoritative post-refinement table drives both RT IDs and freezing.
P3.seg4ids=zeros(60,P3.np);
pixels=[P3.fv(:) P3.li(:)];
assert(size(unique(pixels,'rows'),1)==P3.np,'P3:SelectionPixel','Duplicate pixel positions');
if ~isempty(SEL)
    [found,j]=ismember([SEL.fov SEL.line],pixels,'rows');
    assert(all(found),'P3:SelectionPixel','Selection has an unknown pixel');
    use=SEL.flag_fallback==0 & isfinite(SEL.choice_habit);
    idx=sub2ind([60 P3.np],SEL.level(use)+1,j(use));
    assert(numel(unique(idx))==numel(idx),'P3:SelectionPixel','Duplicate layer selections');
    P3.seg4ids(idx)=SEL.choice_habit(use);
end
P3.SEL=SEL;
end
