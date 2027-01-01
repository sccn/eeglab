% this function is called when the file is being saved

function obj = changefile(obj, newfile)

    % A dataset owns its backing file. Only move temporary mmo files.
    [oldFound, oldInfo] = fileattrib(obj.dataFile);
    [newFound, newInfo] = fileattrib(newfile);
    if ~(oldFound && newFound && strcmp(oldInfo.Name, newInfo.Name))
        [~, name] = fileparts(obj.dataFile);
        if obj.writable && strncmp(name, 'memapdata_', 10)
            movefile(obj.dataFile, newfile);
        else
            copyfile(obj.dataFile, newfile);
        end
    end
    obj.dataFile = newfile;
    obj.writable = false;
