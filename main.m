function main()
  clear all; 
  AU = 149.6e6;
  % Earth's position (m)
  rE = [0, 1, 0] * 249.6e6;
  % plot_planet()
  % Mars's position (m)
  rM = [1, 0, 0] * 228e6;
  % plot_planet()

  
  tof = (rand() + 2) / 4 * 100 + 0.1;
  % tof = 1;
  muS = 1.32712440018e20 / AU^3;
  % muS = 1
  
  [vE,vM] = lambertian_solver(rE, rM, tof, muS, true, 200)
  vE = real(vE)
  vM = real(vM)

  clf; figure(1);
  scatter3(0,0,0, 'Yellow', 'g', 'fill');
  hold on; 
  grid on;


  
  plot_lambert(rE, vE(1), tof, muS, 60, AU)
  plot_lambert(rM, vM(1), tof, muS, 60, AU)


  rE = rE / AU;
  rM = rM / AU;

  % quiver3(rE(1), rE(2), rE(3), vE(1), vE(2), vE(3));
  % quiver3(rM(1), rM(2), rM(3), vM(1), vM(2), vM(3));

  ts = linspace(0, 2*pi, 40);
  xs = cos(ts);
  ys = sin(ts);
  scatter3(rE(1), rE(2), rE(3), 'Blue', 'g', 'fill');
  scatter3(rM(1), rM(2), rM(3), 'Red', 'g', 'fill');
  plot3(xs*norm(rE), ys*norm(rE), zeros(length(ts)));
  plot3(xs*norm(rM), ys*norm(rM), zeros(length(ts)));
  hold off
end
