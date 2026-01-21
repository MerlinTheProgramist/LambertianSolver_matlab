function out = rot(vec, axis, angle)
  out = vec * cos(angle) + cross(axis, vec)*sin(angle) + axis*dot(axis, vec)*(1 - cos(angle));
end
