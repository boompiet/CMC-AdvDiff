function star = build_star2026(cmplx,d)
% -------------------------------------------------------------------------
% build_star2026.m
% -------------------------------------------------------------------------
% Purpose:      Build sparse Hodge star
%
% Institution:  King Fahd University of Petroleum and Minerals
% IRC:          Contruction and Building Materials
%
% Institution:  University of Manchester
% Group:        Mechanics and Physics of Solids
%
% Author:       Dr Pieter Boom
% Date:         2022/03/22
% -------------------------------------------------------------------------

nd = length(cmplx); dmp = nd+1-d;

n = sum(cmplx(dmp).num(d).val); m = cmplx(dmp).num(dmp).val;
iA = zeros(n,1); jA = zeros(n,1); sA = zeros(n,1); cnt = 0;
if dmp == 1 || d == 1
    for i=1:cmplx(dmp).num(dmp).val
        p = cmplx(dmp).num(d).val(i);
        iA(cnt+1:cnt+p) = i;
        jA(cnt+1:cnt+p) = cmplx(dmp).bndop(d).indx(i,1:p);
        sA(cnt+1:cnt+p) = 1./(2^(nd-1)*cmplx(dmp).fvol(i));
        cnt = cnt+p;
    end
else
    for i=1:cmplx(nd).num(nd).val
        for j=1:cmplx(nd).num(d).val(i)
            m = cmplx(nd).bndop(d).indx(i,j);
            vrt_d = nonzeros(cmplx(d).bndop(1).indx(m,:));
            for k=1:cmplx(nd).num(dmp).val(i)
                n = cmplx(nd).bndop(dmp).indx(i,k);
                vrt_dmp = nonzeros(cmplx(dmp).bndop(1).indx(n,:));

                if sum(any(vrt_d==vrt_dmp'),'all')==1

                    [~,c] = find(vrt_d==vrt_dmp');
                    v=vrt_dmp(c);

                    if d==2
                        v = find(cmplx(d).bndop(1).indx(m,:)==v);
                        or = cmplx(d).bndop(1).sgn(m,v) * ...
                            cmplx(nd).bndop(dmp).sgn(i,k);
                    elseif dmp==2
                        v = find(cmplx(dmp).bndop(1).indx(n,:)==v);
                        or = cmplx(dmp).bndop(1).sgn(n,v) * ...
                            cmplx(nd).bndop(d).sgn(i,j);
                    end

                    cnt = cnt+1; iA(cnt) = n; jA(cnt) = m;
                    sA(cnt) = or/(2^(nd-1)*cmplx(dmp).fvol(n));

                end
            end
        end
    end
end


star = sparse(iA,jA,sA,cmplx(dmp).num(dmp).val,cmplx(d).num(d).val,cnt);
