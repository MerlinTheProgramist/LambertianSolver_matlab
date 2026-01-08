% Lambert's thorem states that thetimesof flight $t$ to travel along a Keplerian orbit from $r_1$ to $r_2$ is a function of the orbit semi-major axis $a$, of the sum $r_1+r_2$ and the chord c of the triangle having $r_1$ and $r_2$ as sides. 

% computes all posiible v1 and v2 along a Keplaran orbits linking r1 and r2 in transfer time t
% v1 =
% v2 =
% t - time of flight
% r1 - first cartesian position
% r2 - second cartesian position
% mu - gravity parameter
% cw - when 1 a retrograde orbit is assumed
% multi_revs - maximum number of multirevolutions to compute
% requires t>0, mu>0
function [v1,v2, iters] = lambertian_solver(r1, r2, t, mu, cw, max_revs)
  assert(t > 0); assert(mu > 0);

  c = norm(r2 - r1);
  R1 = norm(r1); R2 = norm(r2); 
  s = (R1 + R2 + c)/2;
  ir1 = r1/R1;
  ir2 = r2/R2;

  % plane normal vector
  ih = cross(ir1, ir2);
  ih = ih/norm(ih);

  if ih(3) == 0
    error("The angular momentum vector " + mat2str(ih) + " has no z component, impossible to define automatically clock or counterclockwise");
  end
  
  lambda = sqrt(1 - c/s);

  % it1=[0,0]; it2=[0,0];
  % check if transfer angle is larger than 180deg as seen from above the z axis
  if ih(3) < 0
    lambda = -lambda;
    it1 = cross(ir1, ih);
    % it2 = cross(ir2, ir2);
    it2 = cross(ir2, ih);
  else % ih(3) > 0
    it1 = cross(ih, ir1);
    % it2 = cross(ih, ih);
    it2 = cross(ih, ir2);
  end

  it1 = it1/norm(it1);
  it2 = it2/norm(it2);

  if ~cw
    % retrograde motion
    lambda = -lambda;
    it1 = -it1;
    it2 = -it2;
  end

  % non dimensional time-of-flight
  T = sqrt(2*mu / s^3)*t;
  
  [xs, iters] = findxs(lambda, T, max_revs);
  
  % For each found x value we reconstruct the terminal velocities
  gamma = sqrt(mu*s/2);
  rho = (R1-R2)/c;
  sigma = sqrt(1-rho^2);

  % preallocate space
  N = size(xs, 1);
  v1 = zeros(N, 3);
  v2 = zeros(N, 3);
  
  for i=1:N
    x = xs(i);
    y = sqrt(1 - lambda^2 + lambda^2 * x^2);

    Vr1 = gamma * ((lambda*y - x) - rho*(lambda*y + x))/R1;
    Vr2 = -gamma * ((lambda*y - x) + rho*(lambda*y + x))/R2;

    vt = gamma*sigma*(y + lambda*x);
    Vt1 = vt / R1;
    Vt2 = vt / R2;

    assert(~isnan(gamma))
    % fprintf('|it1| = %.3e, |Vr| = %.3f, |Vt| = %.3f\n', ...
    %     norm(it1), abs(Vr1), abs(Vt1));

    % dot(it1, ir1)    
    % quiver3(ir1(1), ir1(2), ir1(3), it1(1), it1(2), it1(3), 'Blue', 'ShowArrowHead', 'on');

    v1(i, :) = Vr1*ir1 + Vt1*it1;
    v2(i, :) = Vr2*ir2 + Vt2*it2;
  end 
end

function [tof] = x2tof2(lambda, x, N)
  a = 1 / (1 - x^2);
  if a > 0
    % ellipse
    alfa = 2 * acos(x);
    beta = 2 * asin(sqrt(lambda^2 / a));
    if lambda < 0
      beta = -beta;
    end
    tof = a * sqrt(a) * ((alfa - sin(alfa)) - (beta - sin(beta)) + 2 * pi * N) / 2;
  else
    % hyperbolic
    alfa = 2 * acosh(x);
    beta = 2 * asinh(sqrt(-(lambda^2)/a));
    if lambda < 0
      beta = -beta;
    end
    tof = -a * sqrt(-a) * ((beta - sinh(beta)) - (alfa - sinh(alfa))) / 2;
  end
end

function [Sj] = hypergeometricF(z, tol)
  Sj = 1;
  Cj = 1;
  err = 1;
  j = 0;
  while err > tol
    Cj1 = Cj * (3 + j) * (1 + j) / (2.5 + j) * z / (j + 1);
    Sj1 = Sj + Cj1;
    err = abs(Cj1);
    Sj = Sj1;
    Cj = Cj1;
    j = j + 1;
  end
end

% x to time-of-flight 
function [tof] = x2tof(lambda, x, N)
  battin = 0.01;
  lagrange = 0.2;
  dist = abs(x - 1);
  if dist < lagrange && dist > battin
    tof = x2tof2(lambda, x, N);
    return;
  end

  K = lambda^2;
  E = x^2 - 1;
  rho = abs(E);
  z = sqrt(1 + K * E);
  if dist < battin
    % use battin series tof expression
    eta = z - lambda * x;
    S1 = 0.5 * (1 - lambda - x * eta);
    Q = 4/3 * hypergeometricF(S1, 1e-11);
    tof = (eta^3 * Q + 4 * lambda * eta) / 2 + N * pi / rho^1.5;
  else
    % use Lancaster tof expression
    y = sqrt(rho);
    g = x * z - lambda * E;
    d = 0;
    if E < 0
      g = min(max(g, -1), 1);
      d = N * pi + acos(g);
    else
      d = log(y*(z-lambda*x) + g);
      if ~isreal(d)
        d = real(d);
      end
    end
    tof = (x - lambda * z - d / y) / E;
  end
end

function [DT, DDT, DDDT] = dTdx(x, T, l)
  umx2 = 1 - x^2;
  assert(isreal(T))
  assert(isreal(umx2))
  y = sqrt(1 - l^2 * umx2);
  assert(isreal(y))
  DT = 1/umx2 * (3 * T * x - 2 + 2 * l^3 * x / y);
  DDT = 1/umx2 * (3 * T + 5 * x * DT + 2 * (1 - l^2) * l^3 / (y^3));
  DDDT = 1/umx2 * (7 * x * DDT + 8 * DT - 6 * (1 - l^2) * l^5 * x / (y^5));
end

% Householder iteration method
% for finding roots
function [x0, it] = householder(lambda, T, x0, N, eps, iter_max)
  it = 0;
  err = 1;
  xnew = 0;
  tof = 0; delta = 0; DT = 0; DDT = 0; DDDT = 0;
  while (err > eps) && it < iter_max 
    tof = x2tof(lambda, x0, N);
    assert(isreal(tof));
    [DT, DDT, DDDT] = dTdx(x0, tof, lambda);
    delta = tof - T;
    xnew = x0 - delta * (DT^2 - delta * DDT / 2) / (DT * (DT^2 - delta * DDT) + DDDT * delta^2 / 6);
    err = abs(x0 - xnew);
    x0 = xnew;
    it = it + 1;
  end
end

% computes all xs, ys for a single and muti-rev solutions
% requires |lambda|<1, T>0 
function [xs, iters] = findxs(lambda, T, max_revs)
  assert(abs(lambda) < 1)
  assert(T > 0)
  
  % 1 - detect the maximum number of revolutions for which there exists a solution
  Nmax = floor(T/pi);
  % time-of-flight for a single revolution
  T00 = acos(lambda) + lambda*sqrt(1-lambda^2);

  T0 = T00 + Nmax * pi;
  T1 = 2/3 * (1 - lambda^3);
  DT = 0; DDT = 0; DDDT = 0;

  if T < T0 && Nmax > 0
    % start Halley iterations from x=0, T=T0 and find Tmin (Nmax)
    it = 0;
    err = 1;
    Tmin = T0;
    x_old = 0; x_new = 0;
    while true
      [DT, DDT, DDDT] = dTdx(x_old, Tmin, lambda);
      if DT ~= 0
        x_new = x_old - DT * DDT / (DDT^2 - DT * DDDT / 2);
      end
      err = abs(x_old - x_new);
      if err < 1e-13 || it > 12
        break;
      end
      Tmin = x2tof(lambda, x_new, Nmax);
      x_old = x_new;
      it = it + 1;
    end 
    
    if Tmin > T
      Nmax = Nmax - 1;
    end
  end 

  % limit the maximum number of revolutions computed
  Nmax = min(Nmax, max_revs);
  
  % 2 - allocate memory for the output
  iters = zeros(Nmax * 2 + 1, 1);
  xs = zeros(Nmax * 2 + 1, 1);

  % 3 - find all solutions in x,y
  % 3.1 - initial guess
  if T >= T00
    xs(1) = -(T - T00)/(T - T00 + 4);
  elseif T < T1
    xs(1) = T1 * (T1 - T) / (2/5 * (1 - lambda^5) * T) + 1;
  else % T1 < T < T00
    xs(1) = (T/T00)^(0.69314718055994529*log(T1/T00)) - 1;
  end

  % 3.1.2 start Hoseholder iterations from x0 and find xs, ys
  [xs(1), iters(1)] = householder(lambda, T, xs(1), 0, 1e-5, 15);

  % multi revolution solutions
  for i=1:Nmax
    % left Householder iterations
    xl = ((i*pi + pi)/(8*T))^(2/3);
    xl = (xl - 1)/(xl + 1);
    [xs(2*i), iters(2*i)] = householder(lambda, T, xl, i, 1e-8, 15);

    % right Householder iterations
    xr = (8*T/(i*pi))^(2/3);
    xr = (xr - 1)/(xr + 1);
    [xs(2*i+1), iters(2*i+1)] = householder(lambda, T, xr, i, 1e-8, 15);
  end
end
