function main()
  clear all; 
  AU = 149.6e6;
  % Earth's position (km)
  rE = [0, 1, 0]/norm([0,1,0]) * AU  / AU;
  % plot_planet()
  % Mars's position (km)
  rM = [sin(pi*5/2), cos(pi*5/2), 0] * 228e6 / AU;
  % plot_planet()

  
  % time of flight (day)
  tof = 640;% ((rand() + 2) / 4 * 1000 + 0.1);
  % tof = 1;
  % Sun's gravitational parameter (km^3/day^2)
  muS = 1.32712440018e11 * ((60*60*24)^2) / AU^3;
  % muS = 1
  
  [vE,vM, revs] = lambertian_solver(rE, rM, tof, muS, false, 100)
  % vE = real(vE)
  % vM = real(vM)

  fprintf('dV = %.3f km/s\n', norm(vE(1,:))*AU/(24*60*60));
  

  clf; figure(1);
  % draw the Sun
  scatter3(0,0,0, 'Yellow', 'g', 'fill');
  hold on; 
  grid on;

  r1 = rE
  r2 = rM
  v1 = vE(1, :)
  angle = acos( dot(v1, r1) / (norm(v1)*norm(r1)) );
  angle_deg = angle * 180/pi

  
  [xs, ys, zs] = plot_lambert(r1, vE(1, :), 1.435*tof, muS, 60, 1);
  dV = delta_v(r1, vE(1,:), r2, vM(1,:), muS)*AU/(24*60*60);
  orb = plot3(xs, ys, zs, 'DisplayName', "Lambert solution (0 revs.) dV="+num2str(dV)+"km/s");

  % colors = orderedcolors("gem");
  for i=1:(size(vE, 1)-1)/2
    [xs, ys, zs] = plot_lambert(r1, vE(2*i, :), tof, muS, 100, 1);
    dV = delta_v(r1, vE(2*i,:), r2, vM(2*i,:), muS)*AU/(24*60*60);
    p = plot3(xs, ys, zs, 'DisplayName', "left Lambert solution ("+num2str(i)+" revs) dV="+ num2str(dV)+"km/s");

    [xs, ys, zs] = plot_lambert(r1, vE(2*i+1, :), tof, muS, 100, 1);
    dV = delta_v(r1, vE(2*i+1,:), r2, vM(2*i+1,:), muS)*AU/(24*60*60);
    plot3(xs, ys, zs, 'DisplayName', "right Lambert solution ("+num2str(i)+" revs) dV="+ num2str(dV)+"km/s", 'Color', p.Color);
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
