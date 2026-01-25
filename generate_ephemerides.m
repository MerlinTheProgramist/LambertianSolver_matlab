% ir - initial radius vector
% h - normal vector
% T - period
% TT - total time
% N - number of generated steps
function [rs, vs] = generate_ephemerides(ir, h, T, TT,  N)
  rs = zeros(N, 3);
  vs = zeros(N, 3);

  % anglular velocity
  a = 2*pi/T;
  % tangential velocity
  v = a*norm(ir);
  
  ts = linspace(0, TT, N);
  for i = 1:N
    r = rot(ir, h, a*ts(i));
    rs(i, :) = r;
    vs(i, :) = cross(h, r/norm(r)) * v;
  end
end
