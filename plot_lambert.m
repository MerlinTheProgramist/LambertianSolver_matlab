function [xs,ys,zs] = plot_lambert(r, v, T, mu, N, units)

  % define integration time
  dt = T / (N - 1);

  xs = zeros(N, 1);
  ys = zeros(N, 1);
  zs = zeros(N, 1);
  for i=1:N+1
    xs(i) = r(1)/units;
    ys(i) = r(2)/units;
    zs(i) = r(3)/units;
    [r, v] = propagate_lagrangian_u(r,v,dt,mu);
  end
end

