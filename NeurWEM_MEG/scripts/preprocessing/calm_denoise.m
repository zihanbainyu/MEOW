function [clean, info] = calm_denoise(data, ref, fsample, varargin)
% CALM_DENOISE  Continuously Adjusted Least-squares Method reference denoising.
%
%   Framework-agnostic core implementation of CALM, the noise-reduction method
%   of the Yokogawa/KIT MEG system (Adachi, Shimogawara, Higuchi, Haruta &
%   Ochiai, "Reduction of non-periodic environmental magnetic noise in MEG
%   measurement by continuously adjusted least squares method", IEEE Trans.
%   Appl. Supercond. 11(1):669-672, 2001).
%
%   For the i-th MEG sensor x_i and the reference vector n = (n_1..n_k), CALM
%   forms, at every time sample t, the weights w_i(t) that minimise the
%   residual power inside a moving window [t-T1, t+T2] (paper Eq. 2):
%
%       L(t) = sum_{tau in [t-T1, t+T2]} ( x_i(tau) - w_i(t) . n(tau) )^2
%
%   and outputs the noise-reduced signal at the window centre (paper Eq. 1):
%
%       s_i(t) = x_i(t) - w_i(t) . n(t).
%
%   The weights are recomputed one sample at a time over the whole sequence;
%   neighbouring windows overlap, so the weights change continuously and track
%   non-stationary environmental noise (e.g. moving trains).
%
%   Usage:
%       [clean, info] = calm_denoise(data, ref, fsample)
%       [clean, info] = calm_denoise(data, ref, fsample, 'window', 3, ...)
%
%   Inputs:
%       data     [nChan  x nTime]  MEG signal channels to be cleaned (x_i).
%       ref      [nRef   x nTime]  Reference channels (KIT-157: 3 magnetometers).
%       fsample  scalar            Sampling frequency in Hz.
%
%   Name-value options:
%       'window'  Symmetric half-width of the moving window in SECONDS
%                 (default 3, i.e. [t-3s, t+3s], matching MEG160). The paper
%                 used a 10 s interval; choose it so the band of interest is
%                 preserved (too short erases slow MEG; too long under-cleans).
%       'T1'/'T2' Asymmetric window extents in seconds for the general
%                 [t-T1, t+T2] interval. If either is given it overrides
%                 'window' (defaults fall back to 'window').
%       'demean'  false (default) = faithful to Eq. 2: uncentred least squares,
%                 so a shared DC/offset carried by the references is also
%                 removed. true = mean-centre within each window (covariance /
%                 correlation form, adds an implicit intercept) which preserves
%                 each channel's DC level; useful for DC-coupled data.
%       'reg'     Ridge regularisation added to the reference Gram/covariance
%                 as a fraction of its mean diagonal (default 1e-6). Guards
%                 against singular windows without biasing conditioned ones.
%       'minsamp' Minimum valid samples a window must contain for a correction
%                 to be applied; otherwise the sample passes through unchanged
%                 (default = nRef+2).
%
%   Outputs:
%       clean    [nChan x nTime]  Denoised MEG data (s_i).
%       info     struct: .noise (removed component, [nChan x nTime]),
%                .weights ([nChan x nRef x nTime], only if info requested),
%                .window_samples, .T1, .T2, .fsample, .reg, .demean.
%
%   Notes:
%     * Per-sample moving second moments are accumulated in O(nTime) per
%       channel via prefix (cumulative) sums, so the exact sliding-window fit
%       runs fast on long recordings instead of O(nTime * window).
%     * Windows are truncated at the recording edges (they use the samples
%       available before/after t), as in the paper's buffer description.
%
%   See also FT_DENOISE_CALM.

% ---- parse inputs -------------------------------------------------------
p = struct('window', 3, 't1', [], 't2', [], 'demean', false, ...
           'reg', 1e-6, 'minsamp', []);
p = parse_opts(p, varargin);

if size(data,2) ~= size(ref,2)
    error('calm_denoise:size', 'data and ref must have the same number of time samples.');
end
[nChan, nTime] = size(data);
nRef = size(ref,1);
if isempty(p.minsamp), p.minsamp = nRef + 2; end
if isempty(p.t1), p.t1 = p.window; end
if isempty(p.t2), p.t2 = p.window; end

h1 = round(p.t1 * fsample);             % samples before t
h2 = round(p.t2 * fsample);             % samples after  t
if h1 < 0 || h2 < 0 || (h1 + h2) < 1
    error('calm_denoise:window', 'Window must span at least one sample.');
end

% ---- moving-window bounds and sample count ------------------------------
idx  = (1:nTime).';
lo   = max(idx - h1, 1);
hi   = min(idx + h2, nTime);
n    = hi - lo + 1;                      % [nTime x 1] samples in each window
hiR  = hi.'; loR = lo.';                 % row vectors for WINSUM
nrow = n.';                             % [1 x nTime]

% ---- reference Gram/covariance G(j,k), shared across MEG channels -------
Sr = zeros(nRef, nTime);                 % windowed sum of each reference
for j = 1:nRef
    Sr(j,:) = winsum(ref(j,:), hiR, loR);
end

G = cell(nRef, nRef);                    % second-moment (or covariance) matrix
for j = 1:nRef
    for k = j:nRef
        Sjk = winsum(ref(j,:) .* ref(k,:), hiR, loR);
        if p.demean
            G{j,k} = Sjk - (Sr(j,:) .* Sr(k,:)) ./ nrow;   % covariance
        else
            G{j,k} = Sjk;                                  % raw 2nd moment (Eq. 2)
        end
        G{k,j} = G{j,k};
    end
end

% Ridge term: fraction of the mean diagonal magnitude, per sample.
diagmean = zeros(1, nTime);
for j = 1:nRef, diagmean = diagmean + G{j,j}; end
diagmean = diagmean / nRef;
lambda = p.reg * abs(diagmean);
for j = 1:nRef, G{j,j} = G{j,j} + lambda; end

invG = invert_sym(G, nTime);             % per-sample inverse, vectorised

valid = (nrow >= p.minsamp);

% Reference value used in the subtraction w.n(t): raw n(t) (Eq. 1), or the
% window-centred value when demeaning (so DC is preserved).
if p.demean
    refc = ref - (Sr ./ nrow);
else
    refc = ref;
end

% ---- per-channel weights and subtraction --------------------------------
clean = data;
noise = zeros(nChan, nTime);
wantW = (nargout > 1);
if wantW, weights = zeros(nChan, nRef, nTime); end

for c = 1:nChan
    m  = data(c,:);
    Sm = winsum(m, hiR, loR);
    b  = zeros(nRef, nTime);             % cross moment sum(n_j * x_i) (or cov)
    for j = 1:nRef
        Snm = winsum(ref(j,:) .* m, hiR, loR);
        if p.demean
            b(j,:) = Snm - (Sr(j,:) .* Sm) ./ nrow;
        else
            b(j,:) = Snm;
        end
    end
    % Weights w = inv(G) * b, evaluated per sample.
    w = zeros(nRef, nTime);
    for j = 1:nRef
        acc = zeros(1, nTime);
        for k = 1:nRef
            acc = acc + invG{j,k} .* b(k,:);
        end
        w(j,:) = acc;
    end
    est = sum(w .* refc, 1);             % w_i(t) . n(t)
    est(~valid) = 0;
    noise(c,:)  = est;
    clean(c,:)  = m - est;
    if wantW, weights(c,:,:) = reshape(w, [1 nRef nTime]); end
end

if nargout > 1
    info = struct('noise', noise, 'window_samples', h1+h2+1, ...
                  'T1', p.t1, 'T2', p.t2, 'fsample', fsample, ...
                  'reg', p.reg, 'demean', p.demean);
    if wantW, info.weights = weights; end
end

end % calm_denoise


% ========================================================================
function s = winsum(x, hiR, loR)
% Sum of x over each centred, edge-truncated window via prefix sums.
%   x is [1 x nTime]; hiR/loR are [1 x nTime] inclusive window bounds.
c = [0, cumsum(x, 2)];                   % c(k+1) = sum_{i<=k} x(i)
s = c(hiR + 1) - c(loR);
end

% ========================================================================
function invC = invert_sym(C, nTime)
% Vectorised per-sample inverse of a symmetric nRef x nRef matrix supplied as
% a cell array C{j,k} of [1 x nTime] rows. Returns cell array invC{j,k}.
nRef = size(C,1);
switch nRef
    case 1
        invC = {1 ./ C{1,1}};
    case 2
        a=C{1,1}; b=C{1,2}; d=C{2,2};
        det = guard_det(a.*d - b.*b);
        invC = {  d./det, -b./det; ...
                 -b./det,  a./det };
    case 3
        a=C{1,1}; b=C{1,2}; c=C{1,3};
        d=C{2,2}; e=C{2,3}; f=C{3,3};
        A =  d.*f - e.*e;
        B = -(b.*f - e.*c);
        Cc=  b.*e - d.*c;
        D =  a.*f - c.*c;
        E = -(a.*e - b.*c);
        F =  a.*d - b.*b;
        det = guard_det(a.*A + b.*B + c.*Cc);
        invC = { A./det, B./det, Cc./det; ...
                 B./det, D./det, E./det; ...
                 Cc./det, E./det, F./det };
    otherwise
        invC = cell(nRef, nRef);
        for j=1:nRef, for k=1:nRef, invC{j,k}=zeros(1,nTime); end, end
        M = zeros(nRef);
        for t = 1:nTime
            for j=1:nRef, for k=1:nRef, M(j,k)=C{j,k}(t); end, end
            Mi = pinv(M);
            for j=1:nRef, for k=1:nRef, invC{j,k}(t)=Mi(j,k); end, end
        end
end
end

function det = guard_det(det)
% Avoid division by ~0 for degenerate (edge / constant) windows.
tiny = max(abs(det)) * eps + realmin;
s = sign(det); s(s==0) = 1;
small = abs(det) < tiny;
det(small) = s(small) .* tiny;
end

function p = parse_opts(p, args)
if mod(numel(args),2) ~= 0
    error('calm_denoise:opts', 'Name-value options must come in pairs.');
end
for i = 1:2:numel(args)
    name = lower(args{i});
    if ~isfield(p, name)
        error('calm_denoise:opts', 'Unknown option "%s".', args{i});
    end
    p.(name) = args{i+1};
end
end
