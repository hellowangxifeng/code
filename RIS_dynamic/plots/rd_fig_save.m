function files = rd_fig_save(fig,name,o)
%RD_FIG_SAVE Export a figure in the requested formats, then close it.
files = strings(0,1);
drawnow;
for j = 1:numel(o.formats)
    format = lower(o.formats{j});
    path = fullfile(o.outputFolder,[name '.' format]);
    switch format
        case 'png'
            exportWithRetry(fig,path,{'Resolution',o.resolution});
        case 'pdf'
            exportWithRetry(fig,path,{'ContentType','vector'});
        case 'fig'
            set(fig,'CreateFcn','set(gcbo,''Visible'',''on'')');
            savefig(fig,path,'compact');
        otherwise
            error('rd:Format','Unsupported figure format "%s".',format);
    end
    files(end+1,1) = string(path); %#ok<AGROW>
end
if strcmp(o.visible,'off'), close(fig); end
end

function exportWithRetry(fig,path,args)
for attempt = 1:5
    try
        exportgraphics(fig,path,args{:});
        return
    catch err
        if attempt==5, rethrow(err); end
        pause(0.2*attempt);
    end
end
end
