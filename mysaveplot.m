
function mysaveplot(fig,filename,figsize)
    
    set(fig,'PaperPosition',[0 0 figsize]); 
    set(fig,'PaperSize',figsize,'PaperPosition',[0 0 figsize]);
    fig.Renderer = 'painters';
    saveas(fig,[filename,'.fig'],'fig');
    saveas(fig,[filename,'.emf'],'emf');
    saveas(fig,[filename,'.pdf'],'pdf');
    
end
