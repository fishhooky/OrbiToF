function [a,b,c,d,e]=graphdata(output,ToF,files,v4,names)

%% Graph data
% Click the run section button whilst this section is highlighted (yellow)
% to just produce new graphs

if iscell(v4) == 1
    v4 = str2double(v4{1});
end

v5=0;
for a2 = v4%:20%size(output,1)
    %if sum(output(a2,2))>0 % Conditions for if graph is created
        % Change m0 to change m/z position of exported graph
        m0 = output(a2,2)+output(a2,3)/2;
        % Change range to alter the m/z range the graph is over
        range = output(a2,4)-output(a2,2);
        if range < 0.12
            range = 0.12;
        end
        % Change polarity between 'P' or 'N'
        if output(a2,1)==1
            polarity = 'N';
        else
            polarity = 'P';
        end
        
        m1 = m0-range/2;
        m2 = m1 + range;
        
        
        h = figure;
        colormap jet
        clr = colormap;
        clr=0.8*clr;

        v1=sum(ToF.(polarity).WT(:,1)<m1);
        v2=sum(ToF.(polarity).WT(:,1)<m2);
        for a1 = 1:(size(ToF.(polarity).WT,2)-1)/2
            v5 = v5 + 1;
            a{v5}=[ToF.(polarity).WT(v1+1:v2,1),ToF.(polarity).WT(v1+1:v2,a1+1)];
            b{v5} = '-';
            c{v5} = clr(a1*10,:);
            d{v5} = names{1};
            v5 = v5 + 1;
            a{v5}=[ToF.(polarity).WT(v1+1:v2,1),ToF.(polarity).WT(v1+1:v2,a1+1)+ToF.(polarity).WT(v1+1:v2,a1+2)];
            b{v5} = '--';
            c{v5} = clr(a1*10,:);
            d{v5} = names{1};            
            v5 = v5 + 1;
            a{v5}=[ToF.(polarity).WT(v1+1:v2,1),ToF.(polarity).WT(v1+1:v2,a1+1)-ToF.(polarity).WT(v1+1:v2,a1+2)];
            b{v5} = '--';
            c{v5} = clr(a1*10,:);
            d{v5} = names{1};            
        end
        for a1 = 1:(size(ToF.(polarity).KO,2)-1)/2
            v5 = v5 + 1;
            a{v5}=[ToF.(polarity).KO(v1+1:v2,1),ToF.(polarity).KO(v1+1:v2,a1+1)];
            b{v5} = '-';
            c{v5} = clr(74-a1*10,:);
            d{v5} = names{2};
            v5 = v5 + 1;
            a{v5}=[ToF.(polarity).KO(v1+1:v2,1),ToF.(polarity).KO(v1+1:v2,a1+1)+ToF.(polarity).KO(v1+1:v2,a1+2)];
            b{v5} = '--';
            c{v5} = clr(74-a1*10,:);
            d{v5} = names{2};            
            v5 = v5 + 1;
            a{v5}=[ToF.(polarity).KO(v1+1:v2,1),ToF.(polarity).KO(v1+1:v2,a1+1)-ToF.(polarity).KO(v1+1:v2,a1+2)];
            b{v5} = '--';
            c{v5} = clr(74-a1*10,:);
            d{v5} = names{2};
        end
        e = v5;
        if strcmp(polarity,'N')==1
            a3 = 6;
        else
            a3 = 5;
        end
        
        if size(files,1)>4
            for a1 = 1:size(files,2)
                if strcmp(polarity,'N')==1
                    a3 = 6;
                else
                    a3 = 5;
                end
                if size(files{a3,a1},1)>0
                    if ischar(files{a3,a1}.names)==1
                        a4 = 1;
                    else
                        a4 = size(files{a3,a1}.names,2);
                    end
                    for a5 = 1:a4
                        if ischar(files{a3,a1}.names)==1
                            t1 = strcat(files{a3,a1}.path,files{a3,a1}.names);
                        else
                            t1 = strcat(files{a3,a1}.path,files{a3,a1}.names{a5});
                        end
                        warning('off','MATLAB:table:ModifiedAndSavedVarnames')
                        v3 = readtable(t1);
                        v1=sum(v3.m_z<m1);
                        v2=sum(v3.m_z<m2);
                        if ischar(files{a3,a1}.names)==1
                            v5 = v5 + 1;
                            a{v5}=[v3.m_z(v1+1:v2),v3.Intensity(v1+1:v2)];
                            b{v5} = '-';
                            c{v5} = clr(10+a1*8,:);
                            d{v5} = files{a3,a1}.names(1:size(files{a3,a1}.names,2)-4);
                            %plot(v3.m_z(v1+1:v2),v3.Intensity(v1+1:v2),'Color',clr(10+a1*8,:),'DisplayName',files{a3,a1}.names(1:size(files{a3,a1}.names,2)-4),'Marker','none');
                        else
                            v5 = v5 + 1;
                            a{v5}=[v3.m_z(v1+1:v2),v3.Intensity(v1+1:v2)];
                            b{v5} = '-';
                            c{v5} = clr(10+a5*8,:);
                            d{v5} = files{a3,a1}.names{a5}(1:size(files{a3,a1}.names{a5},2)-4);
                            %plot(v3.m_z(v1+1:v2),v3.Intensity(v1+1:v2),'Color',clr(10+a5*8,:),'DisplayName',files{a3,a1}.names{a5}(1:size(files{a3,a1}.names{a5},2)-4),'Marker','none');
                        end
                    end
                end
            end
        end
        close(h)
    %end
end