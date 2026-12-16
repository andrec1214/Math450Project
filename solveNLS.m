function [Asave, E, Xsave, Xall] = solveNLS(A0, dT, Xend, dXsave, p, q)
% RK4 in X. dX is half the RK4 stability limit 2*sqrt(2)*dT^2/(4|p|),
% rounded so each dXsave is a whole number of steps
    nPer  = ceil(dXsave / (0.5 * 2*sqrt(2)*dT^2/(4*abs(p))));
    dX    = dXsave / nPer;
    nSave = round(Xend / dXsave);
    A = complex(A0(:));
    Asave = zeros(numel(A), nSave+1);  Asave(:,1) = A;
    E = zeros(1, nSave*nPer + 1);      E(1) = sum(abs(A).^2) * dT;
    for s = 1:nSave
        for r = 1:nPer
            k1 = rhs(A,           dT, p, q);
            k2 = rhs(A + dX/2*k1, dT, p, q);
            k3 = rhs(A + dX/2*k2, dT, p, q);
            k4 = rhs(A + dX*k3,   dT, p, q);
            A  = A + dX/6 * (k1 + 2*k2 + 2*k3 + k4);
            E((s-1)*nPer + r + 1) = sum(abs(A).^2) * dT;
        end
        Asave(:, s+1) = A;
    end
    Xsave = (0:nSave) * dXsave;
    Xall  = (0:nSave*nPer) * dX;
end

function dAdX = rhs(A, dT, p, q)
% dA/dX = i*(p*A_TT + q*|A|^2*A), with A_TT from a periodic central difference
    A_TT = (circshift(A, -1) - 2*A + circshift(A, 1)) / dT^2;
    dAdX = 1i * (p*A_TT + q*abs(A).^2 .* A);
end
