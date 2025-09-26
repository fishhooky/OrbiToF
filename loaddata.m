function [ToF1,files,v6]=loaddata()
%icon = imread('icon.png'); % Can include logo if generated
f = msgbox('Please select ToF and Orbi data to be analyzed','Welcome to Orbi-ToF GAG finder');%,'custom',icon);
posn = get(f, 'Position');
set(f, 'Position', posn+[0 0 20 5])

waitfor(f);
files=[];
for a1 = 1:6
    text1 = 'Select positive WT ToF data';
    if a1==2
        text1 = 'Select negative WT ToF data';
    elseif a1 == 3
        text1 = 'Select positive KO ToF data';
    elseif a1 == 4
        text1 = 'Select negative KO ToF data';
    elseif a1 == 5
        text1 = 'Select positive Orbi reference data';
    elseif a1 == 6
        text1 = 'Select negative Orbi reference data';
    end
    a2 = 1;
    Loops = 'Yes';
    MS = 'on';
    
    while strcmp(Loops,'Yes') == 1 %Allow selection of multiple files
        if a1 == 1 && a2 == 1 || ischar(files{a1-1,1}.names) == 0 && iscell(files{a1-1,1}.names) == 0
            
            [files{a1,a2}.names,files{a1,a2}.path] = uigetfile({'*.*','*.*';'*.*','All Files (*.*)'},text1,'MultiSelect',MS);
            if ischar(files{a1,a2}.path) == 1
                PathName = files{a1,a2}.path;
            end
            a2 = a2 + 1;
            Loops = questdlg('Load another equivalent dataset?');
            if strcmp(Loops,'Cancel')==1
                return
            end
            
        else %Use previous inputs as guide
            if a1 == 5
                
                MS = 'on';
            end
            [files{a1,a2}.names,files{a1,a2}.path] = uigetfile({'*.*','*.*';'*.*','All Files (*.*)'},text1,PathName,'MultiSelect',MS);
            if ischar(files{a1,a2}.path) == 1
                PathName = files{a1,a2}.path;
            end
            a2 = a2 + 1;
            Loops = questdlg('Load another equivalent dataset?');
            if strcmp(Loops,'Cancel')==1
                return
            end
            
        end
    end
end



%% Load ToF data
ToF1=[];
v6 = 1; % Total number of different ToF datasets
a3 = 1; % Value for file type
if iscell(files{1,1}.names) == 1 || ischar(files{1,1}.names) == 1
    if ischar(files{1,1}.names) == 1
        t1 = strcat(files{a3,1}.path,files{a3,1}.names);
        ToF1.WT.P{1,1} = readtable(t1);
    else
        for a4 = 1:size(files,2) % Value for dataset number
            if size(files{a3,a4},1)>0
                if a4 > v6
                    v6 = a4;
                end
                for a5 = 1:size(files{a3,a4}.names,2)
                    t1 = strcat(files{a3,a4}.path,files{a3,a4}.names{a5});
                    ToF1.WT.P{a4,a5} = readtable(t1);
                end
            end
        end
    end
end
a3 = 2; % Value for file type
if iscell(files{2,1}.names) == 1 || ischar(files{2,1}.names) == 1
    if ischar(files{2,1}.names) == 1
        t1 = strcat(files{a3,1}.path,files{a3,1}.names);
        ToF1.WT.N{1,1} = readtable(t1);
    else
        for a4 = 1:size(files,2) % Value for dataset number
            if size(files{a3,a4},1)>0
                if a4 > v6
                    v6 = a4;
                end
                for a5 = 1:size(files{a3,a4}.names,2)
                    t1 = strcat(files{a3,a4}.path,files{a3,a4}.names{a5});
                    ToF1.WT.N{a4,a5} = readtable(t1);
                end
            end
        end
    end
end
a3 = 3; % Value for file type
if iscell(files{3,1}.names) == 1 || ischar(files{3,1}.names) == 1
    if ischar(files{3,1}.names) == 1
        t1 = strcat(files{a3,1}.path,files{a3,1}.names);
        ToF1.KO.P{1,1} = readtable(t1);
    else
        for a4 = 1:size(files,2) % Value for dataset number
            if size(files{a3,a4},1)>0
                if a4 > v6
                    v6 = a4;
                end
                for a5 = 1:size(files{a3,a4}.names,2)
                    t1 = strcat(files{a3,a4}.path,files{a3,a4}.names{a5});
                    ToF1.KO.P{a4,a5} = readtable(t1);
                end
            end
        end
    end
end
a3 = 4; % Value for file type
if iscell(files{4,1}.names) == 1 || ischar(files{4,1}.names) == 1
    if ischar(files{4,1}.names) == 1
        t1 = strcat(files{a3,1}.path,files{a3,1}.names);
        ToF1.KO.N{1,1} = readtable(t1);
    else
        for a4 = 1:size(files,2) % Value for dataset number
            if size(files{a3,a4},1)>0
                if a4 > v6
                    v6 = a4;
                end
                for a5 = 1:size(files{a3,a4}.names,2)
                    t1 = strcat(files{a3,a4}.path,files{a3,a4}.names{a5});
                    ToF1.KO.N{a4,a5} = readtable(t1);
                end
            end
        end
    end
end
end