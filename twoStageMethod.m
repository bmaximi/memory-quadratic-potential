function out = twoStageMethod(vacf,tt,n,eps)

% Input:    vacf,tt - velocity correlation function with time grid
%           n, eps - number of data points and tolerance for MPM
% Output:   out - struct containing the exponents, coefficients as well as
%                 the Markov parameters A,G,Sigma

dt = tt(2);

% compute integrated memory kernel using volterra inversion from
% Straube, Kowalik, Netz and Höfling (doi.org/10.1038/s42005-020-0389-0)

G = volterraInversion(vacf, dt, 1);

% compute effective kernel and estimate Omega from linear regime
gammaeff = zeros(length(vacf)-1,1);
for i=2:length(gammaeff)
    gammaeff(i) = (G(i+1) - G(i-1))/(2*dt);
end
gammaeff(1) = 2*(vacf(1) - vacf(2)) / dt^2;

coeffs = polyfit(tt(10:end)',G(10:end),1);
Omega = coeffs(1);

% Matrix Pencil Method
gamma = gammaeff - Omega;
H = hankel(gamma(1:n/2),gamma(n/2:n-1));
[U,S,~] = svd(H);
p = sum(diag(S)>eps);
Up1 = U(1:end-1,1:p); Up2 = U(2:end,1:p); Cp = Up1 \ Up2;
poles = eig(Cp); 
poles = poles(abs(poles)<1);
out.lambdaj = calcExponents(poles,dt);

V = exp(out.lambdaj .* tt(1:n-1)).';
out.gammaj = V\gamma(1:n-1);

% Construct Ornstein-Uhlenbeck system
m = length(out.lambdaj);
A0 = constrSysmat(out.lambdaj, reshape(out.gammaj,1,1,[]));
B = sqrt(gamma(1))*eye(m,1); C = B;

out.A = zeros(m+2);
out.A(1,end) = -Omega; out.A(end,1) = 1; out.A(1,2:end-1) = B'; out.A(2:end-1,1) = -C;
out.A(2:end-1,2:end-1) = A0;

[Sigma0, G0, out.flag] = solve_Lure(out.A(1:end-1,1:end-1),1);
out.Sigma = eye(m+2);
out.Sigma(2:end-1,2:end-1) = Sigma0;
out.Sigma(end,end) = inv(Omega);
out.G = [G0; 0];

if out.flag == 0
    fprintf('Reconstruction successful\n')
end
    

