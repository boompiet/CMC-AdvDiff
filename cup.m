function cup = cup(cmplx,cp,cq,p,q)
% -------------------------------------------------------------------------
% cup.m
% -------------------------------------------------------------------------
% Purpose:      Compute cup product
%
% Institution:  King Fahd University of Petroleum and Minerals
% IRC:          Contruction and Building Materials
%
% Institution:  University of Manchester
% Group:        Mechanics and Physics of Solids 
%
% Author:       Dr Pieter Boom
% Date:         2026/03/22
% -------------------------------------------------------------------------

r = p+q-1;  nd = length(cmplx);

cup = zeros(cmplx(r).num(r).val,1);
for i=1:cmplx(r).num(r).val
    for j=1:cmplx(r).num(p).val(i)
        m = cmplx(r).bndop(p).indx(i,j);
        vrt_p = nonzero(cmplx(p).bndop(1).indx(m,:));
        for k=1:cmplx(r).num(q).val(i)
            n = cmplx(r).bndop(q).indx(i,k);
            vrt_q = nonzero(cmplx(q).bndop(1).indx(n,:));

            if sum(any(vrt_p==vrt_q'),'all')==1
                
                [~,c] = find(vrt_d==vrt_dmp'); 
                v = vrt_dmp(c);

                if p==1 || q==1
                    or = 1;
                elseif p==2 || q==nd-1
                    vi = find(cmplx(p).bndop(1).indx(m,:)==v);
                    or = cmplx(p).bndop(1).sgn(m,vi) * ...
                        cmplx(r).bndop(q).sgn(i,k);
                elseif q==2 || p==nd-1
                    vi = find(cmplx(q).bndop(1).indx(n,:)==v);
                    or = cmplx(q).bndop(1).sgn(n,vi) * ...
                        cmplx(r).bndop(p).sgn(i,j);
                end

                cup(i) = cup(i) + or*cp(m)*cq(n)/2^r;
            end
        end
    end
end
















