function [output,labels,ToF]=processdata(files,ToF1,v6,MinWidth,OrbiLim,OrbiExcl,norm)
%% Process positive and then negative datasets
t3 = 'P';
ToF=[];
for a4 = 1:2
    if a4 == 2
        t3 = 'N';
    end
    %% Find which ToF dataset has smallest number of x values
    if isfield(ToF1.WT,t3) == 1
        v1 = size(ToF1.KO.(t3){1,1},1);
        t1 = 'KO';
        t2(1)=1;
        t2(2)=1;

        for a1=1:size(ToF1.KO.(t3),2)
            for a2=1:size(ToF1.KO.(t3),1)
                if size(ToF1.KO.(t3){a2,a1},1)<v1
                    v1 = size(ToF1.KO.(t3){a2,a1},1);
                    t2(1)=a2;
                    t2(2)=a1;
                end
            end
        end
        for a1=1:size(ToF1.WT.(t3),2)
            for a2=1:size(ToF1.WT.(t3),1)
                if size(ToF1.WT.(t3){a2,a1},1)<v1
                    v1 = size(ToF1.WT.(t3){a2,a1},1);
                    t2(1)=a2;
                    t2(2)=a1;
                    t1 = 'WT';
                end
            end
        end

        ToF.(t3).WT=ToF1.(t1).(t3){t2(1),t2(2)}.m_z(:);
        ToF.(t3).KO=ToF1.(t1).(t3){t2(1),t2(2)}.m_z(:);

        %% Importing data
        t1 = 'WT';

        for a5 = 1:2
            if a5 == 2
                t1 = 'KO';
            end
            for a1=1:size(ToF1.(t1).(t3),1)
                v2 = [];
                v2(v1,size(ToF1.(t1).(t3),2))=0;
                for a2=1:size(ToF1.(t1).(t3),2)
                    a2

                    ToFRead = ToF.(t3).(t1)(:,1);
                    ToF1mz = ToF1.(t1).(t3){a1,a2}.m_z(:);
                    sizeToF1mz = size(ToF1mz,1);
                    ToF1int = ToF1.(t1).(t3){a1,a2}.Intensity(:);
                    v5 = sum(ToF1int(:));
                    if size(ToF1.(t1).(t3){a1,a2},1)>0
                        for a3 = 1:v1

                            v3 = ToFRead(a3,1);

                            v4=sum(ToF1mz<v3);

                            if v4 == 0
                                v4 = 1;
                            elseif v4 == sizeToF1mz
                                v4 = v4 - 1;
                            end
                            if norm == 1
                                v2(a3,a2)=(ToF1int(v4)+(ToF1int(v4+1)-ToF1int(v4))*(v3-ToF1mz(v4))/(ToF1mz(v4+1)-ToF1mz(v4)))/v5;
                            else
                                v2(a3,a2)=(ToF1int(v4)+(ToF1int(v4+1)-ToF1int(v4))*(v3-ToF1mz(v4))/(ToF1mz(v4+1)-ToF1mz(v4)));
                            end
                        end
                    end
                end
                ToF.(t3).(t1)(:,(a1-1)*2+2)=mean(v2,2);
                ToF.(t3).(t1)(:,(a1-1)*2+3)=std(v2,[],2);
            end
        end
    end
end
clear ToF1

%% Find ranges where WT is greater than KO
% Check where WT ToF data is greater than KO
output=[];
pLOG=[];
nLOG=[];
t1 = 'P';
a2 = 0;
for a3 = 1:2
    if a3 == 2
        t1 = 'N';
    end
    if isfield(ToF,t1)==1
        for a4 = 1:v6 % Loop to ensure multiple ToF datasets are screened
            a1 = 1;

            while a1 < size(ToF.(t1).WT,1)
                v1 = 1; % toggle to ensure peak not already found
                m1 = ToF.(t1).WT(a1,1);
                max1=0;
                if ToF.(t1).WT(a1,2+(a4-1)*2) > ToF.(t1).KO(a1,2+(a4-1)*2)
                    m1 = ToF.(t1).WT(a1,1);
                    max1 = ToF.(t1).WT(a1,2+(a4-1)*2);
                    max2 = m1;
                    while ToF.(t1).WT(a1,2+(a4-1)*2) > ToF.(t1).KO(a1,2+(a4-1)*2) && a1 < size(ToF.(t1).WT,1)
                        a1 = a1 + 1;
                        if ToF.(t1).WT(a1,2+(a4-1)*2)>max1
                            max1 = ToF.(t1).WT(a1,2+(a4-1)*2);
                            max2 = ToF.(t1).WT(a1,1);
                        end
                    end
                end
                m2 = ToF.(t1).WT(a1,1);

                if a4>1 % Check to ensure peak not already found
                    if a3 == 1
                        m1CHECK = pLOG(find(abs(pLOG(:,1)-m1)==min(abs(pLOG(:,1)-m1))),1);
                        m2CHECK = pLOG(find(abs(pLOG(:,1)-m1)==min(abs(pLOG(:,1)-m1))),2);
                    else
                        m1CHECK = nLOG(find(abs(nLOG(:,1)-m1)==min(abs(nLOG(:,1)-m1))),1);
                        m2CHECK = nLOG(find(abs(nLOG(:,1)-m1)==min(abs(nLOG(:,1)-m1))),2);
                    end
                    % Criteria to check if peak already found
                    if m1CHECK<m2 && m2CHECK > m1
                        v1 = 0;
                    end
                end

                if v1 == 1 && m2 - m1 > MinWidth % Limit for how wide peak needs to be to be detected
                    a2 = a2 + 1;
                    % Calculating different values to be included in output
                    output(a2,1) = a3-1;
                    output(a2,2) = m1;
                    if a3 == 1
                        pLOG(end+1,1)=m1;
                        pLOG(end,2)=m2;
                    else
                        nLOG(end+1,1)=m1;
                        nLOG(end,2)=m2;
                    end
                    output(a2,3) = m2 - m1;
                    output(a2,4) = m2;
                    output(a2,5) = max2;
                    for a5 = 1:v6
                        s1 = sum(ToF.(t1).WT(find(ToF.(t1).WT(:,1)==m1):find(ToF.(t1).WT(:,1)==m2),2+(v6-1)));
                        s2 = sum(ToF.(t1).KO(find(ToF.(t1).WT(:,1)==m1):find(ToF.(t1).WT(:,1)==m2),2+(v6-1)));
                        output(a2,6+4*(v6-1)) = s1;
                        output(a2,7+4*(v6-1)) = s2;
                        output(a2,8+4*(v6-1)) = (s1-s2)/s1*100;
                        % Calculate p value
                        s3 = rssq(ToF.(t1).WT(find(ToF.(t1).WT(:,1)==m1):find(ToF.(t1).WT(:,1)==m2),3+(v6-1)));
                        s4 = rssq(ToF.(t1).KO(find(ToF.(t1).WT(:,1)==m1):find(ToF.(t1).WT(:,1)==m2),3+(v6-1)));
                        n1 = size(files{1+2*(a3-1),1}.names,2);
                        n2 = size(files{2+2*(a3-1),1}.names,2);
                        n0 = n1;
                        if n0 < n2
                            n0 = n2;
                        end
                        output(a2,9+4*(v6-1)) = 2*(1-tcdf((s1-s2)/(s3^3/n1+s4^2/n2)^0.5,n0-1));
                    end
                end
                a1 = a1+1;
            end
        end

        % Check Orbi data

        for a1 = 1:size(files,2)
            if strcmp(t1,'N')==1
                a4 = 6;
            else
                a4 = 5;
            end
            if size(files{a4,a1},1)>0  % Does not check if file empty
                if ischar(files{a4,a1}.names)==1
                    a6 = 1;
                else
                    a6 = size(files{a4,a1}.names,2);
                end
                for a5 = 1:a6
                    if ischar(files{a4,a1}.names)==1
                        t2 = strcat(files{a4,a1}.path,files{a4,a1}.names);
                        a7 = size(files,2);
                    else
                        t2 = strcat(files{a4,a1}.path,files{a4,a1}.names{a5});
                        a7 = size(files{a4,a1}.names,2);
                    end
                    v3 = readtable(t2);
                    for a2 = 1:size(output,1)
                        if a4 == 6 && output(a2,1) ==1 || a4 == 5 && output(a2,1)==0
                            v1=sum(v3.m_z<output(a2,2));
                            v2=sum(v3.m_z<output(a2,4));
                            if v1>0 && v2 > 0
                                v4 = max(v3.Intensity(v1:v2));
                                if v4>OrbiLim % Limit for detecting Orbi-peak
                                    output(a2,6+4*v6+a1+a5-1)=1;
                                    output(a2,6+4*v6+a1+a5-1+a7)=mean(v3.m_z(v1-1+find(v3.Intensity(v1:v2)==v4)));
                                    output(a2,6+4*v6+a1+a5-1+a7*2)=abs(output(a2,5)-output(a2,6+4*v6+a1+a5-1+a7))/output(a2,5)*1000000;
                                else
                                    output(a2,6+4*v6+a1+a5-1)=0;
                                end
                            end
                        end
                    end
                end
            end
        end
    end
end
%% Remove peaks with no GAG reference peak
if OrbiExcl == 1
    a2 = 0;
    for a1 = 1:size(output,1)
        if sum(output(a1,6+4*v6:end)) > 0
            a2 = a2 + 1;
            output(a2,:)=output(a1,:);
        end
    end

    output(a2+1:end,:)=[];
end
%% Create labels
labels = [];
labels{1}='0=P, 1=N';
labels{2}='lower m/z';
labels{3}='m/z range';
labels{4}='upper m/z';
labels{5}='max m/z';
for a4 = 1:v6
    labels{6+4*(a4-1)}=strcat('WT NII (',num2str(a4),')');
    labels{7+4*(a4-1)}=strcat('KO NII (',num2str(a4),')');
    labels{8+4*(a4-1)}=strcat('Change in NII ',num2str(a4),'(%)');
    labels{9+4*(a4-1)}='p value';
end
if size(files,1)>4
    a4 = 5;
    a1= 1;
    if size(files{a4,a1},1)>0
        if ischar(files{a4,a1}.names)==1
            a6 = 1;
        else
            a6 = size(files{a4,a1}.names,2);
        end

        for a1 = 1:size(files,2)
            for a5=1:a6
                t3 = '';
                for a7 = 0:2
                    if a7 == 1
                        t3 = ' (m/z)';
                    elseif a7 == 2
                        t3 = ' dev (ppm)';
                    end
                    if isfield(ToF,'P')==1
                        if ischar(files{a4,a1}.names)==1
                            labels{6+4*v6+a1+a5-1+a7*a6}=strcat(files{5,a1}.names(1:size(files{5,a1}.names,2)-4),t3);
                        else iscell(files{a4,a1}.names)==1
                            labels{6+4*v6+a1+a5-1+a7*a6}=strcat(files{5,a1}.names{a5}(1:size(files{5,a1}.names{a5},2)-4),t3);
                        end
                    else
                        a4=6;
                        if ischar(files{a4,a1}.names)==1
                            labels{6+4*v6+a1+a5-1+a7*a6}=strcat(files{a4,a1}.names(1:size(files{a4,a1}.names,2)-4),t3);
                        else iscell(files{a4,a1}.names)==1
                            labels{6+4*v6+a1+a5-1+a7*a6}=strcat(files{a4,a1}.names{a5}(1:size(files{a4,a1}.names{a5},2)-4),t3);
                        end
                    end
                end
            end
        end

    end
end
end