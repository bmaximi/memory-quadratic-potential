function smat = trafoSysmat(A,d)

    % bring bottom right block into Jordan canonical form
    [U,D] = eig(A(d+1:end,d+1:end),'vector');
    [~,ind] = sort(abs(real(D)),'descend');
    U = U(:,ind); D = diag(D(ind));
    
    % set up trafo matrix
    T = 0.5*[1 -1i; 1 1i];
    X = zeros(size(D,1)); k=1;
    while k <= size(D,1)
        if abs(imag(D(k,k))) < 1e-10
            X(k,k) = 1;
            k = k+1;
        else
            X(k:k+1,k:k+1) = T;
            k = k+2;
        end
    end
    
    % apply transformation
    smat = [zeros(d), A(1:d,d+1:end)*U*X; ...
    (U*X)\A(d+1:end,1:d), (U*X)\A(d+1:end,d+1:end)*U*X];
    
    Omega0 = smat(1:d,end-d+1:end)*smat(end-d+1:end,1:d);
    smat(end-d+1:end,end-d+1:end) = 0;
    smat(1:d,end-d+1:end) = 0.5*(Omega0 + Omega0');
    smat(end-d+1:end,1:d) = eye(d);