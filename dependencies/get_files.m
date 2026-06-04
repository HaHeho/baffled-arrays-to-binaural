function new_files = get_files(base_dir, name, excluded_names)
    if nargin < 3
        excluded_names = {};
    else
        % transform '*' syntax into proper regex
        for e = 1 : length(excluded_names)
            excluded_names{e} = regexptranslate('wildcard', excluded_names{e});
        end
        excluded_names = join(excluded_names, '|')
    end

    new_files = dir(fullfile(base_dir, name));
    if ~isempty(excluded_names)
        new_files = new_files(cellfun(@(x) isempty(x), ...
            regexp({new_files.name}, excluded_names, 'once', 'ignorecase')));
    end
    new_files = flip(natsortfiles(new_files));
end
