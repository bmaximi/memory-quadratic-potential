function A = constrSysmat(lambdaj,gammaj)

    d = size(gammaj,1);
    m = length(lambdaj);
    r = 1;
    J = []; USigma = []; VSigma = [];

    % real exponents
    while abs(imag(lambdaj(r))) < 1e-8
        [U,S,V] = svd(gammaj(:,:,r)); S = diag(S);
        for i=1:d
            if S(i) < 1e-12
                break
            end
            J(end+1,end+1) = real(lambdaj(r));
            USigma(:,end+1) = sqrt(S(i))*real(U(:,i));
            VSigma(end+1,:) = sqrt(S(i))*real(V(:,i))';
        end
        r = r+1;
        if r > m
            break
        end
    end

    % complex exponents
    while r<m
        [U,S,V] = svd(gammaj(:,:,r)); S = diag(S);
        for i=1:d
            if S(i) < 1e-12
                break
            end
            J(end+1:end+2,end+1:end+2) = [real(lambdaj(r)), imag(lambdaj(r)); -imag(lambdaj(r)), real(lambdaj(r))];
            USigma(:,end+1) = sqrt(2*S(i))*real(U(:,i));
            USigma(:,end+1) = sqrt(2*S(i))*imag(U(:,i));
            VSigma(end+1,:) = sqrt(2*S(i))*real(V(:,i)');
            VSigma(end+1,:) = -sqrt(2*S(i))*imag(V(:,i)');
        end
        r = r+2;
    end

    X = basisTrafo(USigma',VSigma);
    A = X*J*inv(X);

end