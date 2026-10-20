function compact=p3_compact_freeze(freeze,choices)
% Keep the actual final habit IDs and provenance, discard repeated diagnostics.
compact=freeze;compact.version=4;compact.diagnostic_level='compact';
compact.selection_row_count=height(freeze.sel);compact=rmfield(compact,'sel');
for k=1:numel(choices)
    ids=choices(k).seg4ids;
    assert(all(isfinite(ids(:))&ids(:)>=0&ids(:)<=255&ids(:)==fix(ids(:))), ...
        'P3:FreezeChoices','Invalid final habit IDs');
    choices(k).seg4ids=uint8(ids);
    choices(k).fov=uint32(choices(k).fov);choices(k).line=uint32(choices(k).line);
    choices(k).valid=logical(choices(k).valid);
end
compact.choice_groups=choices;
if isfield(compact.channels,'prepcache'),compact.channels=rmfield(compact.channels,'prepcache');end
if isfield(compact.inputs,'scene_input_cache'),compact.inputs=rmfield(compact.inputs,'scene_input_cache');end
end
