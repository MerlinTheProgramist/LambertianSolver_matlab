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
    rs(i, :) = ir*cos(a*ts(i)) + cross(h, ir)*sin(a*ts(i)) + h*dot(h, ir)*(1 - cos(a*ts(i)));
    vs(i, :) = cross(h, rs(i, :)/norm(ir)) * v;
  end
end
