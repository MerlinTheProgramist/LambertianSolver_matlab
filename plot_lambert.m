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
    [r, v] = propagate_lagrangian(r,v,dt,mu);
    if norm(r) > 100
      return
    end
  end
end

function [x] = newton_rapson(f, df, guess, factor, epsilon, Nmax)
  x = guess;
  for i=1:Nmax
    diff = factor*f(x)/df(x);
    if diff <= epsilon
      return;
    end
    x = x - diff;
  end
end

%%% Lagrangian propagation (assuming keplarian motion)
% r0 - initial orbit radius (and position along it)
% v - velocity (orbital + impulse)
% t - propagation time
% mu - central body gravitational parameter
function [ro, vo] = propagate_lagrangian(r0, v, t, mu)
  MIN_TOLERANCE = 1e-16;
  MAX_ITER = 50;
  R = norm(r0);
  V = norm(v);
  energy = V^2 / 2 - mu / R;
  a = -mu / 2 / energy;

  sqrta = 0;
  F = 0; G=0; Ft=0; Gt=0;

  sigma0 = dot(r0, v) / sqrt(mu);

  if a > 0
    sqrta = sqrt(a);
    DM = sqrt(mu / a^3) * t;
    %initial guess
    iDE = DM;
    % solve Kepler equation for ellipses in DE (eccentric anomaly difference)
    kepDE = @(DE) ((-DM + DE + sigma0 / sqrta * (1-cos(DE)) - (1-R/a)*sin(DE)));
    d_kepDE = @(DE) (1 + sigma0 / sqrta * sin(DE) - (1 - R/a) * cos(DE));
     
    % DE = fzero(kepDE, iDE);
    DE = newton_rapson(kepDE, d_kepDE, iDE, 2, MIN_TOLERANCE, MAX_ITER);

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
    d_kepDH = @(DH) (-1 + sigma0 / sqrta * sinh(DH) + (1 - R/a)*cosh(DH));
    % x = linspace(-100, 100, 200)
    % plot(x, arrayfun(kepDH, x))
    % DH = fzero(kepDH, iDH, optimset('FunValCheck', 'on'));
    DH = newton_rapson(kepDH, d_kepDH, iDH, 2, MIN_TOLERANCE, MAX_ITER);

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

