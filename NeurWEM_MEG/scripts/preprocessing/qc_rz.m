function z = qc_rz(x, dim)
if nargin < 2, dim = 1; end
m = median(x, dim, 'omitnan');
s = 1.4826 * median(abs(x - m), dim, 'omitnan');
s(s == 0) = eps;
z = (x - m) ./ s;
