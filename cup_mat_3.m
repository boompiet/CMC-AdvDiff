function cup = cup_mat_3(cmplx,p,q)
% -------------------------------------------------------------------------
% cup.m
% -------------------------------------------------------------------------
% Purpose:      Compute cup product matrix
%
% Institution:  King Fahd University of Petroleum and Minerals
% IRC:          Contruction and Building Materials
%
% Institution:  University of Manchester
% Group:        Mechanics and Physics of Solids 
%ome
% Author:       Dr Pieter Boom
% Date:         2026/03/22
% -------------------------------------------------------------------------

nd = length(cmplx); r = p+q-1;  

n = sum(cmplx(q).num(p).val); m = cmplx(q).num(q).val;
iA = zeros(n,1); jA = zeros(n,1); sA = zeros(n,1); cnt = 0;
if p == 1 || q == 1
    for i=1:cmplx(q).num(q).val
        t = cmplx(q).num(p).val(i);
        iA(cnt+1:cnt+t) = i;
        jA(cnt+1:cnt+t) = cmplx(q).bndop(p).indx(i,1:t);
        sA(cnt+1:cnt+t) = 1./(2^(r-1));
        cnt = cnt+t;
    end
else
    for i=1:cmplx(r).num(r).val
        for j=1:cmplx(r).num(p).val(i)
            m = cmplx(r).bndop(p).indx(i,j);
            vrt_p = nonzeros(cmplx(p).bndop(1).indx(m,:));
            for k=1:cmplx(r).num(q).val(i)
                n = cmplx(r).bndop(q).indx(i,k);
                vrt_q = nonzeros(cmplx(q).bndop(1).indx(n,:));

                if sum(any(vrt_p==vrt_q'),'all')==1

                    [~,c] = find(vrt_p==vrt_q');
                    v = vrt_q(c);

                    if p==2
                        v = find(cmplx(p).bndop(1).indx(m,:)==v);
                        or = cmplx(p).bndop(1).sgn(m,v) * ...
                            cmplx(r).bndop(q).sgn(i,k);
                    elseif q==2
                        v = find(cmplx(q).bndop(1).indx(n,:)==v);
                        or = cmplx(q).bndop(1).sgn(n,v) * ...
                            cmplx(r).bndop(p).sgn(i,j);
                    end

                    cnt = cnt+1; iA(cnt) = n; jA(cnt) = m;
                    sA(cnt) = or * cmplx(r).bfvol(i)./(2^(r-1)*...
                        cmplx(q).bfvol(n)*cmplx(p).bfvol(m));
                end
            end
        end
    end
end


cup = sparse(iA,jA,sA,cmplx(q).num(q).val,cmplx(p).num(p).val,cnt);













