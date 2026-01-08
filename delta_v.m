% NOTE: works only for co-planar orbits
function [dv] = delta_v(r0, v0, r1, v1, mu)
  % centripetal accelerations
  a0 = mu*norm(r0)^2*(-r0/norm(r0));
  a1 = mu*norm(r1)^2*(-r1/norm(r1));

  ih = cross([0 0 1], r0/norm(r0));

  % orbital velocities
  v0_orb = sqrt(norm(r0)*norm(a0))*ih;
  v1_orb = sqrt(norm(r1)*norm(a1))*ih;

  % departure and arrival velocity changes
  dV_dep = norm(v0 - v0_orb);
  dV_arr = norm(v1_orb - v1);

  dv = dV_dep + dV_arr;

  % dv = dV_dep;
end
