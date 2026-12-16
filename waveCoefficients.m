function [cg, p, q] = waveCoefficients()
% Deep-water coefficients specified in NLS.pdf.
g      = 9.81;
omega0 = 2*pi;
k0     = omega0^2 / g;
cg     = omega0 / (2*k0);
gamma1 = -omega0 / (8*k0^2);
gamma2 = -omega0*k0^2 / 2;
p = gamma1 / cg^3;
q = gamma2 / cg;
end
