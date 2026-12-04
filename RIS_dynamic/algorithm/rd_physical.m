function p = rd_physical(c)
%RD_PHYSICAL Fields of c that change computed optical checkpoints.
drop = {'output','run','plot','cache','root','paths','profile','metrics','rank','main','service'};
p = rmfield(c,intersect(fieldnames(c),drop));
p.sea = rmfield(p.sea,intersect(fieldnames(p.sea),{'windsMps'}));
p.scene = rmfield(p.scene,intersect(fieldnames(p.scene),{'distancesM'}));
p.study = rmfield(p.study,intersect(fieldnames(p.study),{'turbulence','atmosphere','powerDBm'}));
end
