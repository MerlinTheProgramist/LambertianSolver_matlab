
function plot_lambert(r, v, T, mu, N, units)

  % define integration time
  dt = T / (N - 1);
  
  xs = zeros(N, 3);
  ys = zeros(N, 3);
  zs = zeros(N, 3);
  for i=1:N
    xs(i) = r(1)/units;
    ys(i) = r(2)/units;
    zs(i) = r(3)/units;
    [r, v] = propagate_lagrangian(r,v,dt,mu);
  end

  plot3(xs, ys, zs);
end

function [ro, vo] = propagate_lagrangian(r0, v, t, mu)
  R = norm(r0);
  V = norm(v);
  energy = V^2 / 2 - mu / R;
  a = -mu / 2 / energy;

  sqrta = 0;
  F = 0; G=0; Ft=0; Gt=0;

  sigma0 = sum(r0.*v) / sqrt(mu);

  if a > 0
    sqrta = sqrt(a);
    DM = sqrt(mu / a^3) * t;
    %initial guess
    iDE = DM;
    % solve Kepler equation for ellipses in DE (eccentric anomaly difference)
    kepDE = @(DE) ((-DM + DE + sigma0 / sqrta * (1-cos(DE)) - (1-R/a)*sin(DE)));
    DE = fzero(kepDE, iDE);
    r = a + (R - a) * cos(DE) + sigma0 * sqrta * sin(DE);

    % lagrange coefficients
    F = 1 - a / R * (1 - cos(DE));
    G = a * sigma0 / sqrt(mu) * (1 - cos(DE)) + R * sqrt(a / mu) * sin(DE);
    Ft = -sqrt(mu * a) / (r * R) * sin(DE);
    Gt = 1 - a / r * (1 - cos(DE));
  else
    % Solve Kepler's equation, hyperbolic case
    sqrta = sqrt(-a);
    DN = sqrt(-mu / a^3) * t;
    % initial guess
    iDH = 1;
    if t <= 0
      iDH = -1;
    end

    kepDH = @(DH) (-DN - DH + sigma0 / sqrta * (cosh(DH) - 1) + (1 - R / a) * sinh(DH));
    % x = linspace(-100, 100, 200)
    % plot(x, arrayfun(kepDH, x))
    DH = fzero(kepDH, iDH, optimset('FunValCheck', 'on'));

    r = a + (R - a) * cosh(DH) + sigma0 * sqrta * sinh(DH);

    % Lagrange coefficients
    F = 1 - a / R * (1 - cosh(DH));
    G = a * sigma0 / sqrt(mu) * (1 - cosh(DH)) + R * sqrt(-a/mu) * sinh(DH);
    Ft = -sqrt(-mu * a) / (r*R) * sinh(DH);
    Gt = 1 - a / r * (1-cosh(DH));
  end

  ro = F * r0 + G * v;
  vo = Ft * r0 + Gt * v;
end

% function plot_planet(name, t0, color, legend, units, )
  
% end
