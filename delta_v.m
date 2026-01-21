function [dv] = delta_v(v0_orb, v1_orb, v0, v1)

  % departure and arrival velocity changes
  dV_dep = norm(v0 - v0_orb);
  dV_arr = norm(v1_orb - v1);

  dv = dV_dep + dV_arr;

  % dv = dV_dep;
end
