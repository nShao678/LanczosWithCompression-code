function [u,lam,res,matvec,hist] = LC(A,v,dMax,numeval,para)
%LC  Lanczos with compression for the smallest eigenvalues of a symmetric matrix.
%
%   [u,lam,res,matvec,hist] = LC(A,v,dMax,numeval)
%   [u,lam,res,matvec,hist] = LC(A,v,dMax,numeval,para)
%
%   Computes approximate eigenvectors for the NUMEVAL smallest (algebraically)
%   eigenvalues of a symmetric matrix A (Algorithm 2 in [1]). Requires the
%   Rational Krylov Toolbox (rat_krylov) on the MATLAB path.
%
%   INPUTS
%     A        Symmetric n-by-n matrix, given either as
%                - a function handle that returns A*X, e.g.  A = @(x) M*x;
%                  it must accept a block X (n-by-k) and return A*X (n-by-k);
%                - or a numeric (dense or sparse) matrix, which is wrapped
%                  internally as @(x) A*x.
%     v        n-by-1 starting vector (normalized internally), e.g. randn(n,1).
%     dMax     Maximum dimension of the Krylov basis kept in memory
%              (memory cost ~ n*dMax). Must satisfy dMax > numeval + 3.
%     numeval  Number of desired (smallest) eigenvalues.
%     para     (optional) struct of options; missing fields take defaults:
%       .matvecMax  Max number of matrix-vector products            [2000]
%       .tolr       Stop when norm(R,'fro')/||A|| < tolr, where R is the
%                   estimated residual of the Ritz pairs            [1e-7]
%       .lamCon     Stop when the sum of the numeval Ritz values < lamCon.
%                   Only used when .hist = 1                        [-inf]
%       .orth       1: full reorthogonalization (recommended),
%                   0: tridiagonal T with reorthogonalized vectors  [1]
%       .tolra      Accuracy of the Zolotarev rational approximation
%                   used for compression                            [1e-12]
%       .hist       1: record Ritz values after every matvec (expensive).
%                   NOTE: when .hist = 1, .tolr is disabled, so set
%                   .lamCon or .matvecMax to stop the iteration     [0]
%       .err        1: also record residual norms (implies .hist=1,
%                   expensive)                                      [0]
%       .checkRitz  1: record ||V'*A*V - T|| at every step (expensive) [0]
%
%   OUTPUTS
%     u        n-by-numeval matrix of approximate eigenvectors (orthonormal
%              columns), ordered as lam.
%     lam      numeval-by-1 approximate eigenvalues (ascending Ritz values
%              from a final Rayleigh-Ritz step on span(u)).
%     res      numeval-by-1 residual norms res(i) = ||A*u(:,i) - lam(i)*u(:,i)||.
%              The final Rayleigh-Ritz step costs numeval extra matvecs
%              (not counted in matvec).
%     matvec   Number of matrix-vector products performed.
%     hist     Struct with fields
%       .blksize  size of the compressed basis at each restart (always)
%       .rho      numeval-by-matvec Ritz value history     (if .hist = 1)
%       .errapp   2-by-matvec [true; estimated] residuals  (if .err  = 1)
%       .errRitz  ||V'*A*V - T|| history                   (if .checkRitz = 1)
%
%   EXAMPLE
%     n = 1000;  M = gallery('tridiag',n);           % sparse SPD matrix
%     A = @(x) M*x;                                   % or simply A = M
%     para.tolr = 1e-8;
%     [u,lam,res] = LC(A, randn(n,1), 30, 5, para);
%
%   [1] A. A. Casulli, D. Kressner, N. Shao. Lanczos with compression for
%       symmetric eigenvalue problems. arXiv:2602.20948.


if nargin==4
    para = [];
end
if isnumeric(A)
    M = A;
    A = @(x) M*x;
end
if ~isfield(para,'matvecMax')
    para.matvecMax = 2000; % restarting cycle
end
if ~isfield(para,'lamCon')
    para.lamCon = -inf; % SC: sum(\mu_{i})<lamCon
end
if ~isfield(para,'tolr')
    para.tolr = 1e-7;   % SC: norm(R,fro)/nA<tolr
end
if ~isfield(para,'orth')
    para.orth = 1;      % reorth will fill-in (recommand)
end
if ~isfield(para,'hist')
    para.hist = 0;      % convergence history (expensive)
end
if ~isfield(para,'err')
    para.err = 0;       % history of residual (expensive)
end
if ~isfield(para,'tolra')
    para.tolra = 1e-12; % rational approximation
end
if ~isfield(para,'checkRitz')
    para.checkRitz = 0; % check error in Ritz (expensive)
end





if para.err == 1
    para.hist = 1;
    errapp = zeros(2,para.matvecMax+dMax);
end
if para.hist == 1
    para.tolr = -inf;
else
    para.lamCon = -inf;
end





lanstep = 2; % minimal Lanczos step before restarting


n = size(v,1);
V = zeros(n, dMax);
T = zeros(dMax, dMax);

v = orth(v);
V(:, 1) = v;
nA = 0;
j0 = 1;

rho = inf*ones(numeval,para.matvecMax+dMax);

matvec = 0;
blksize = zeros(1,para.matvecMax+dMax);

if para.err==1 || para.tolr ~= -inf
    alphaSet = zeros(1,para.matvecMax+dMax);
    betaSet = zeros(1,para.matvecMax+dMax);
    Ts = [];
end
errF = 0;
errRitz = zeros(1,para.matvecMax);
for iter = 1:para.matvecMax
    for j = j0:dMax-1
        w = A(v);
        % sacrifices tridiagonal structure of $T$ to improve stability
        if para.orth==1
            z = V(:,1:j)'*w;
            w = w-V(:,1:j)*z;
            dz = V(:,1:j)'*w;
            w = w-V(:,1:j)*dz;
            z = z+dz;
            while norm(dz)>sqrt(j)*norm(w)*1e-15
                dz = V(:,1:j)'*w;
                w = w-V(:,1:j)*dz;
                z = z+dz;
            end
            T(1:j,j) = z;
            T(j,1:j-1) = z(1:j-1)';
            alpha = T(j,j);
            [v,beta] = qr(w,0);
            V(:,j+1) = v;
        else
            alpha = v' * w;
            T(j,j) = alpha;
            w = w-V(:,1:j)*(V(:,1:j)'*w);
            w = w-V(:,1:j)*(V(:,1:j)'*w);
            [v,beta] = qr(w,0);
            V(:,j+1) = v;
            T(j,j+1) = beta;
            T(j+1,j) = beta;
        end
        if para.checkRitz == 1
            AV = A(V(:,1:j));
            errF = V(:,1:j)'*AV-T(1:j,1:j);
            errRitz(j+matvec-j0+1) = norm(errF);
        end
        if para.err==1 || para.tolr ~= -inf
            alphaSet(matvec+j-j0+1) = alpha;
            betaSet(matvec+j-j0+1) = beta;
        end
    end

    [Q,Theta] = eig(T(1:dMax-1,1:dMax-1),'vector');
    [theta,idx] = mink(Theta,dMax-1-lanstep);
    matvec0 = matvec;
    matvec = matvec+dMax-j0;
    if para.err == 1 || para.tolr ~= -inf
        nA = max([abs(Theta);nA]);
        Ts = diag(alphaSet(1:matvec))+diag(betaSet(1:matvec-1),1)+diag(betaSet(1:matvec-1),-1);
    end
    if para.hist == 1
        % To plot the convergence history
        for ii = j0:dMax-1
            if ii>=numeval
                [Qt,Dt] = eig(T(1:ii,1:ii),'vector');
                [rho(:,matvec-dMax+ii+1),idxt] = mink(Dt,numeval);
                VV = orth(V(:,1:ii)*Qt(:,idxt));
                rho(:,matvec-dMax+ii+1) = sort(eig(VV'*A(VV),'vector'));
                if para.err == 1
                    jj = matvec0+ii-j0+1;
                    [qs,~] = eigs(Ts(1:jj,1:jj),numeval,theta(1));
                    errF = beta*qs(jj,:);
                    vs = V(:,1:ii)*Qt(:,idxt(1:numeval));
                    zs = A(vs);
                    errapp(1,matvec-dMax+ii+1) = norm(zs-vs*(vs'*zs));
                    errapp(2,matvec-dMax+ii+1) = norm(errF);
                end
            end
        end
    elseif para.err == 1 || para.tolr ~= -inf
        [qs,~] = eigs(Ts(1:matvec,1:matvec),numeval,theta(1));
        errF = beta*qs(matvec,:);
    end

    if sum(rho(:,matvec))<para.lamCon || matvec>=para.matvecMax || norm(errF)/nA<para.tolr
        u = V(:,1:dMax-1)*Q(:,idx(1:numeval));
        % Rayleigh-Ritz on span(u): eigenvalues and true residuals
        Au = A(u);
        [W,lam] = eig((u'*Au+Au'*u)/2,'vector');
        u = u*W;  Au = Au*W;
        res = vecnorm(Au - u.*lam')';
        if para.hist == 1
            hist.rho = rho(:,1:matvec);
            if para.err==1
                hist.errapp = errapp(:,1:matvec);
            end
        end
        if para.checkRitz == 1
            hist.errRitz = errRitz(1:matvec);
        end
        hist.blksize = blksize(1:iter-1);
        break
    end

    b0 = zeros(dMax-1,1);
    b0(dMax-1,:) = beta';
    Q = Q(:,idx);


    % find the position of rational function
    mSet = inf*ones(1,dMax-2-lanstep);
    for ii = numeval:length(mSet)
        a = (theta(ii+1)-theta(numeval))/2;
        bb = (theta(ii+1)+theta(numeval))/2;
        b = max(Theta)-bb;
        mSet(ii)=ii+ceil(2*log(4/para.tolra)* log(4*b/a)/ (pi^2));
    end
    [m,ii] = min(mSet);
    m = min(m,dMax-lanstep)-ii;
    blksize(iter) = m+ii;


    %     generate basis for rational Krylov subspace
    a = (theta(ii+1)-theta(numeval))/2;
    bb = (theta(ii+1)+theta(numeval))/2;
    b = max(Theta)-bb;


    poles = zolopoles(a, b, m-1);
    poles = [poles+bb, inf];

    U = rat_krylov(T(1:dMax-1,1:dMax-1),b0,poles,'real');
    [Q,~] = qr([Q(:,1:ii),U],'econ');
    j0 = size(Q,2)+1;
    b0 = Q'*b0;
    T = [Q'*T(1:dMax-1,1:dMax-1)*Q,b0;b0',0];
    T = (T+T')/2;
    T = blkdiag(T,zeros(dMax-j0,dMax-j0));
    V(:,1:j0-1) = V(:,1:dMax-1)*Q;
    V(:,j0) = v;

end



end

