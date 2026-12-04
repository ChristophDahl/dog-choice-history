function bd_save(f,folder,name)
base=fullfile(folder,name);savefig(f,[base '.fig']);print(f,[base '.png'],'-dpng','-r200');print(f,[base '.tiff'],'-dtiff','-r300');print(f,[base '.eps'],'-depsc','-painters');close(f);
end
