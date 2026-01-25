function []=earth2mars(tof)
  % clear all; 
  % Astronomical unit (km)
  AU = 149.6e6;
  % Earth's position (AU)
  rE = [0, 1, 0]/norm([0,1,0]) * AU  / AU;
  % Mars's position (AU)
  % rM = [sin(pi*3/2), cos(pi*3/2), 0] * 228e6 / AU;
  rM = [0.00001 -1 0]*228e6 / AU;
  
  % Longitude of the ascending node of Mars orbit with respect to Earth's (rad) 
  OmegaM = deg2rad(49.6); 
  % Inclination of Mars orbit width respect to Earth's (rad)
  iM = deg2rad(1.850);

  % time of flight (day)
  % tof = 640;% ((rand() + 2) / 4 * 1000 + 0.1);
  % tof = 1;
  % Sun's gravitational parameter (km^3/day^2)
  muS = 1.32712440018e11 * ((60*60*24)^2) / AU^3;
  
  
  hE = [0 0 1];
  % hM = [0 sin(iM) -cos(iM)] * [cos(OmegaM) -sin(OmegaM) 0; sin(OmegaM) cos(OmegaM) 0; 0 0 1];
  hM = hE;

  TE = 2*pi*sqrt(norm(rE)^3/muS)
  TM = 2*pi*sqrt(norm(rM)^3/muS)

  [rEs, vEs] = generate_ephemerides(rE, hE, TE, TE, 100);
  [rMs, vMs] = generate_ephemerides(rM, hM, TM, TM, 100);
  
  vE = vEs(1, :);
  vM = vMs(1, :);
  
  [v0,v1, revs] = lambertian_solver(rE, rM, tof, muS, false, 100)  

  clf;
  figure(1);
  % draw the Sun
  scatter3(0,0,0, 'Yellow', 'g', 'fill', 'DisplayName', "Sun");
  hold on; 
  grid on;

  angle = acos( dot(v0(1, :), rE) / (norm(v0(1, :))*norm(rE)) );
  angle_deg = angle * 180/pi

  
  [xs, ys, zs] = plot_lambert(rE, v0(1, :), tof, muS, 60, 1);
  dV = delta_v(vE, vM, v0(1,:), v1(1,:))*AU/(24*60*60);
  orb = plot3(xs, ys, zs, '-o', 'DisplayName', "Lambert solution (0 revs.) dV="+num2str(dV)+"km/s");

  solutions = size(v0, 1)
  for i=2:2:solutions
    [xs, ys, zs] = plot_lambert(rE, v0(i, :), tof, muS, 100, 1);
    dV = delta_v(vE, vM, v0(i,:), v1(i,:))*AU/(24*60*60);
    p = plot3(xs, ys, zs, 'DisplayName', "left Lambert solution ("+num2str(i/2)+" revs) dV="+ num2str(dV)+"km/s");

    [xs, ys, zs] = plot_lambert(rE, v0(i+1, :), tof, muS, 100, 1);
    dV = delta_v(vE, vM, v0(i+1,:), v1(i+1,:))*AU/(24*60*60);
    plot3(xs, ys, zs, 'DisplayName', "right Lambert solution ("+num2str(i/2)+" revs) dV="+ num2str(dV)+"km/s", 'Color', p.Color);
    % drav velocity vectors
    % vec = quiver3(rE(1), rE(2), rE(3), v0(i, 1)*10, v0(i, 2)*10, v0(i, 3)*10);
  end


  % rE = rE / AU;
  % rM = rM / AU;
  % v0 = v0 / AU;
  % v1 = v1 / AU;

  % draw planets
  scatter3(rE(1), rE(2), rE(3), 'Blue', 'g', 'fill', 'DisplayName', "Earth");
  scatter3(rM(1), rM(2), rM(3), 'Red', 'g', 'fill', 'DisplayName', "Mars");

  quiver3(rE(1), rE(2), rE(3), vE(1)*100, vE(2)*100, vE(3)*100, 'HandleVisibility', 'off');
  quiver3(rM(1), rM(2), rM(3), vM(1)*100, vM(2)*100, vM(3)*100, 'HandleVisibility', 'off');

  quiver3(rE(1), rE(2), rE(3), v0(1)*100, v0(2)*100, v0(3)*100, 'HandleVisibility', 'off');
  quiver3(rM(1), rM(2), rM(3), v1(1)*100, v1(2)*100, v1(3)*100, 'HandleVisibility', 'off');
  

  % draw orbits
  plot3(rEs(:, 1), rEs(:, 2), rEs(:, 3), '--Blue', 'HandleVisibility', 'off');
  plot3(rMs(:, 1), rMs(:, 2), rMs(:, 3), '--Red', 'HandleVisibility', 'off');

  axis equal;
  legend;
  
  hold off
end
