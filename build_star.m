function star = build_star(cmplx,d)
% -------------------------------------------------------------------------
% build_BO.m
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

nd = length(cmplx);
pmd = nd+1-d;

n = sum(cmplx(pmd).num(d).val); m = cmplx(pmd).num(pmd).val;
iA = zeros(n,1); jA = zeros(n,1); sA = zeros(n,1); cnt = 0;
if pmd == 1
    for i=1:cmplx(pmd).num(pmd).val
        p = cmplx(pmd).num(d).val(i);
        iA(cnt+1:cnt+p) = i;
        jA(cnt+1:cnt+p) = cmplx(pmd).bndop(d).indx(i,1:p);
        sA(cnt+1:cnt+p) = cmplx(pmd).omega(i)./(2^(nd-1)*cmplx(pmd).fvol(i));
        cnt = cnt+p;
    end
elseif d == 1
    for i=1:cmplx(pmd).num(pmd).val
        p = cmplx(pmd).num(d).val(i);
        iA(cnt+1:cnt+p) = i;
        jA(cnt+1:cnt+p) = cmplx(pmd).bndop(d).indx(i,1:p);
        sA(cnt+1:cnt+p) = 1./(2^(nd-1)*cmplx(pmd).fvol(i));
        cnt = cnt+p;
    end
elseif pmd > d
    for i=1:cmplx(pmd).num(pmd).val
        for j = 1:cmplx(pmd).num(nd).val(i)
            in = cmplx(pmd).bndop(nd).indx(i,j);
            pdn = cmplx(nd).num(d).val(in);
            idn = cmplx(nd).bndop(d).indx(in,1:pdn);
            sn = cmplx(pmd).bndop(nd).sgn(i,j);
            
            for k = 1:cmplx(pmd).num(1).val(i)
                i1 = cmplx(pmd).bndop(1).indx(i,k);
                pd1 = cmplx(1).num(d).val(i1);
                id1 = cmplx(1).bndop(d).indx(i1,1:pd1);
                
                p = cmplx(pmd).num(d).val(i);
                iref = cmplx(pmd).bndop(d).indx(i,1:p);
                ifl = setdiff(intersect(id1,idn),iref);
            
                s1 = cmplx(d).bndop(1).sgn(ifl,...
                    cmplx(d).bndop(1).indx(ifl,:)==i1);
                
                cnt = cnt+1; iA(cnt) = i; jA(cnt) = ifl;
                sA(cnt) = (s1*sn)./(2^(nd-2)*cmplx(pmd).fvol(i)*...
                    cmplx(pmd).num(nd).val(i));
                %disp(cmplx(pmd).num(nd).val(i))
%                 sA(cnt) = 1./(2^(nd-2)*cmplx(pmd).fvol(i)*...
%                     cmplx(pmd).num(nd).val(i));
            end
        end
    end
else
    for i=1:cmplx(pmd).num(pmd).val
        for j = 1:cmplx(pmd).num(nd).val(i)
            in = cmplx(pmd).bndop(nd).indx(i,j);
            pdn = cmplx(nd).num(d).val(in);
            idn = cmplx(nd).bndop(d).indx(in,1:pdn);
            
            for k = 1:cmplx(pmd).num(1).val(i)
                i1 = cmplx(pmd).bndop(1).indx(i,k);
                pd1 = cmplx(1).num(d).val(i1);
                id1 = cmplx(1).bndop(d).indx(i1,1:pd1);
                
                p = cmplx(pmd).num(d).val(i);
                iref = cmplx(pmd).bndop(d).indx(i,1:p);
                ifl = setdiff(intersect(id1,idn),iref);
            
                sn = cmplx(d).bndop(nd).sgn(ifl,...
                    cmplx(d).bndop(nd).indx(ifl,:)==in);
                s1 = cmplx(pmd).bndop(1).sgn(i,k);
                            
                cnt = cnt+1; iA(cnt) = i; jA(cnt) = ifl;
                sA(cnt) = min(cmplx(1).omega(cmplx(pmd).bndop(1).indx(i,:)))...
                    .*(s1*sn)./(2^(nd-1)*cmplx(pmd).fvol(i));
                %sA(cnt) = 1./(2^(nd-1)*cmplx(pmd).fvol(i));
            end
        end
    end
end

star = sparse(iA,jA,sA,m,cmplx(d).num(d).val,cnt);















