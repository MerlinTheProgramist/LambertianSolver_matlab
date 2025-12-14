function main()
  clear all; 
  AU = 149.6e6;
  % Earth's position (km)
  rE = [0, 1, 1]/norm([0,1,1]) * AU  / AU;
  % plot_planet()
  % Mars's position (km)
  rM = [1, 0, 0] * 228e6 / AU;
  % plot_planet()

  
  % time of flight (day)
  tof = ((rand() + 2) / 4 * 1000 + 0.1);
  % tof = 1;
  % Sun's gravitational parameter (km^3/day^2)
  muS = 1.32712440018e11 * ((60*60*24)^2) / AU^3;
  % muS = 1
  
  [vE,vM, revs] = lambertian_solver(rE, rM, tof, muS, false, 1)
  % vE = real(vE)
  % vM = real(vM)

  fprintf('dV = %.3f m/s\n', norm(vE)*1000);
  

  clf; figure(1);
  % draw the Sun
  scatter3(0,0,0, 'Yellow', 'g', 'fill');
  hold on; 
  grid on;

  r1 = rE
  v1 = vE(1, :)
  angle = acos( dot(v1, r1) / (norm(v1)*norm(r1)) );
  angle_deg = angle * 180/pi

  % colors = orderedcolors("gem");
  for i=1:size(vE, 1)
    [xs, ys, zs] = plot_lambert(r1, vE(i, :), tof, muS, 200, 1);
    orb = plot3(xs, ys, zs, 'DisplayName', "Lambert solution ("+num2str(revs(i))+" revs.)");
  % drav velocity vectors
    % vec = quiver3(rE(1), rE(2), rE(3), vE(i, 1)*10, vE(i, 2)*10, vE(i, 3)*10);
    % vec.Color = orb.Color;
  end


  % rE = rE / AU;
  % rM = rM / AU;
  % vE = vE / AU;
  % vM = vM / AU;


  ts = linspace(0, 2*pi, 40);
  xs = cos(ts);
  ys = sin(ts);
  zs = zeros(length(ts), 1);

  % draw planets
  scatter3(rE(1), rE(2), rE(3), 'Blue', 'g', 'fill');
  scatter3(rM(1), rM(2), rM(3), 'Red', 'g', 'fill');

  % draw orbits
  plot3(xs*norm(rE), ys*norm(rE), zs, '--Blue');
  plot3(xs*norm(rM), ys*norm(rM), zs, '--Red');

  axis equal;
  legend;
  
  hold off
end
