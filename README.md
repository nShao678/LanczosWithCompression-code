# LanczosWithCompression-code

This repo contains the implementation of Lanczos with compression proposed in [1] and scripts to reproduce the numerical experiments.

The main function of Lanczos with compression (Algorithm 2 in [1]) is LC.m.

Rational Krylov Toolbox (RKToolbox) is required, and can be downloaded at [http://guettel.com/rktoolbox/](http://guettel.com/rktoolbox/).

 

## Usage

```matlab
n = 1000;  M = gallery('tridiag', n);   % symmetric test matrix
A = @(x) M*x;      % A may be a function handle returning A*x (must accept blocks)
                   % or a numeric matrix (A = M also works)
v = randn(n,1);    % starting vector
dMax = 30;         % max Krylov basis size kept in memory
numeval = 5;       % number of smallest eigenvalues wanted

para.tolr = 1e-8;  % optional settings; see `help LC` for all options
[u, lam, res, matvec, hist] = LC(A, v, dMax, numeval, para);
% u: eigenvectors, lam: eigenvalues, res(i) = norm(A*u(:,i) - lam(i)*u(:,i))

```

See `help LC` for the full list of options and outputs.

## Reproducing the experiments

To reproduce numerical results, run main.m.


[1]: Angelo A Casulli, Daniel Kressner, Nian Shao. ``Lanczos with compression for symmetric eigenvalue problems'' arXiv:2602.20948
