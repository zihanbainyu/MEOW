function y = qc_filter(x, fs, type, band, order)
if nargin < 5, order = 4; end
[z, p, k] = butter(order, band / (fs/2), type);
[sos, g] = zp2sos(z, p, k);
y = filtfilt(sos, g, x')';
