function varargout = merge_dummy(dummy)
    fields = fieldnames(dummy);
    nFields = numel(fields);
    nOut = min(nargout, nFields);

    for j = 1:nOut
        fprintf(append(['j = ',num2str(j),' \n']))
        field_j = fields{j};

        % Initialize a temporary cell to hold data
        tmp = cell(1, length(dummy));
        for k = 1:length(dummy)
            tmp{k} = dummy(k).(field_j);
        end

        % Determine how to concatenate
        dim = ndims(tmp{1});
        if dim == 2
            varargout{j} = vertcat(tmp{:});
        else
            varargout{j} = cat(dim, tmp{:});
        end
    end
end