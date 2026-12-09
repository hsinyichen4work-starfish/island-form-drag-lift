function [dummy] = read_roms_variables(files,variables_need,dummy)

ni_var = ncinfo(convertCharsToStrings(files(1).name));
for j = 1 : length(ni_var.Variables)
    name{j} = getfield(ni_var.Variables(j),"Name");
end

clear variables_all fn ni
for j = 1:length(variables_need)
    if ~isempty(find(name == variables_need(j)))
        variables_all(j) = find(name == variables_need(j));
    end
end
variables_all(variables_all ==0) = [];

parfor j = 1 : length(files)
    fn(j) = convertCharsToStrings(files(j).name);
    ni(j) = ncinfo(fn(j));
    for i = variables_all
        fprintf(append(['file ',num2str(j),', i',num2str(i),' read ',ni(j).Variables(i).Name,' \n']))
        vn = ni(j).Variables(i).Name;
        dummy(j).(vn) = ncread(fn(j), vn);
    end
end