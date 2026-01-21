function [rf, vf] = propagate_lagrangian_u(r0, v0, t, mu)
  MIN_TOLERANCE = 1e-16;
  MAX_ITER = 50;
  t_neg = t<0
  % If time is negative we need to invert time and velocities. Unlike the other
  % formulation
  % of the propagate lagrangian we cannot rely on negative times to
  % automatically mean back-propagation
  if t_neg
    t = -t;
    v0 = -v0;
  end

  R0 = norm(r0);
  V0 = norm(v0);
  % the reciprocal of the semi-major axis
  alpha = 2 / R0 - V0^2 / mu;
  % initial radial velocity
  VR0 = dot(r0, v0) / R0;

  % initial guess for the universal anomaly. For hyperbolas it is 1.... can be better?
  if alpha > 0
    iDS = sqrt(mu) * t * abs(alpha);
  else
    iDS = 1;
  end

  % define keplers equation
  kepDS = @(DS) -sqrt(mu) * t + R0 * VR0 * DS^2 * stumpff_c(alpha * DS^2) / sqrt(mu) + (1 - alpha * R0) * DS^3 * stumpff_s(alpha * DS^2) + R0 * DS;
  % and it's derivative
  d_kepDS = @(DS) R0 * VR0 / sqrt(mu) * DS * (1 - alpha * DS^2 * stumpff_s(alpha * DS^2)) + (1 - alpha * R0) * DS^2 * stumpff_c(alpha * DS^2) + R0;
   
  % solve kepler's equation in universal variables
  DS = newton_rapson(kepDS, d_kepDS, iDS, 2, 64, MAX_ITER);

  % evaluate the lagrangian coefficients F and G
  S = stumpff_s(alpha * DS^2);
  C = stumpff_c(alpha * DS^2);

  z = alpha * DS^2;
  F = 1 - DS^2 / R0 * C;
  G = t - 1 / sqrt(mu) * DS^3 * S;

  % compute the final position
  rf = F * r0 + G * v0;
  RF = norm(rf);

  % compute the lagrangian coefficients Ft, Gt
  Ft = sqrt(mu) / RF / R0 * (z * S - 1) * DS;
  Gt = 1 - DS^2 / RF * C;

  % compute the final velocity
  vf = Ft * r0 + Gt * v0;

  if t_neg
    vf = -vf;
  end
end

function ret = stumpff_s(x)
  if x > 0
      ret = (sqrt(x) - sin(sqrt(x))) / sqrt(x)^3;
  elseif x < 0
      ret = (sinh(sqrt(-x)) - sqrt(-x)) / (-x)^(3/2);
  else
      ret = 1 / 6;
  end
end


function ret = stumpff_c(x)
  if x > 0
      ret = (1 - cos(sqrt(x))) / x;
  elseif x < 0
      ret = (cosh(sqrt(-x)) - 1) / (-x);
  else
      ret = 0.5;
  end
end 
