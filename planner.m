function planner()
  clear all; 
  N = 200;

  % astronomical unit (km)
  AU = 149.6e6;
  % initial Earth position (AU)
  irE = [0, 1, 0] * AU  / AU;
  % initial Mars position (AU)
  irM = [0, 1, 0] * 228e6 / AU;
  % Sun's gravitational parameter (AU^3/day^2)
  muS = 1.32712440018e11 * ((60*60*24)^2) / AU^3;

  % Longitude of the ascending node of Mars orbit with respect to Earth's (rad) 
  OmegaM = deg2rad(49.6); 
  % Inclination of Mars orbit width respect to Earth's (rad)
  iM = deg2rad(1.850);


  hE = [0 0 1];
  
  % adjust Mars orbit inclination
  asc_node = rot(irE, hE, OmegaM);
  irM = rot(irM, asc_node/norm(asc_node), iM);
  hM = rot(hE, asc_node/norm(asc_node), iM);
  hM = hM/norm(hM);

  % oribtal periods
  TE = 2*pi*sqrt(norm(irE)^3/muS)
  TM = 2*pi*sqrt(norm(irM)^3/muS)

  Tsync = 1/abs(1/TM - 1/TE)
  
  % predicted optimal tof
  a = (norm(irE)+norm(irM))/2;
  mid_tof = pi*sqrt(a^3 / muS);

  % times of flight (days)
  tofs = linspace(max(1, mid_tof-Tsync), mid_tof+Tsync, N);

  % times of deperature (days)
  tods = linspace(0, Tsync, N);
    
  % allocate result matrices
  dvs = zeros(N, N);
  v0s = zeros(N, N, 3);
  v1s = zeros(N, N, 3);


  % calculate the next positions and velocities of the two bodies 
  [rEs, vEs] = generate_ephemerides(irE, hE, TE, Tsync, N);
  [rMs, vMs] = generate_ephemerides(irM, hM, TM, Tsync, N);

  % for each departure time 
  for w=1:N
    rE = rEs(w, :);
    vE = vEs(w, :);
    % for each time of flight
    for t=1:N 
      tof = tofs(t);

      % correct Mars position and velocity by tof
      rM = rot(rMs(w, :), hM, 2*pi*tof/TM);
      vM = rot(vMs(w, :), hM, 2*pi*tof/TM);
         
      % generate prograde and retrograde solutions to lambert's problem
      [v0,v1,iters] = lambertian_solver(rE, rM, tof, muS, false, 4);
      [rv0,rv1,riters] = lambertian_solver(rE, rM, tof, muS, true, 4);
      v0 = [v0 ; rv0];
      v1 = [v1 ; rv1];
      iters = [iters ; riters];


      % find minimal deltaV for this loop
      solutions = size(v0,1);
      alt_dvs = arrayfun(@(i) delta_v(vE, vM, v0(i,:), v1(i,:)), 1:solutions);
      bdv = min(alt_dvs);
      bid = find(alt_dvs==bdv);

      dvs(w, t) = bdv;
      v0s(w, t, :) = v0(bid,:);
      v1s(w, t, :) = v1(bid,:);
    end
    % dvs*AU/(24*60*60)
  end

  % find the best deltaV option
  min_dv = min(dvs, [], 'all');
  [bw, bt] = find(dvs == min_dv,1);
  % bw = 4;
  % bt = 150
  assert(min_dv == dvs(bw, bt));

  brE = rEs(bw, :);
  % brM = rMs(bw, :);
  brM = rot(rMs(bw,:), hM, 2*pi*tofs(bt)/TM);

  bv0 = reshape(v0s(bw, bt, :), 1, 3);
  bv1 = reshape(v1s(bw, bt, :), 1, 3);
  btof = tofs(bt)
  
  % Plot porkchop
  clf;
  subplot(1, 2, 1);
  hold on;
  pc_gradient = round(min_dv):2:round(min_dv)+30;

  dates = arrayfun(@(d) datetime("today")+days(d), tods);
  years = arrayfun(@(date) year(date) + (day(date, 'dayofyear') - 1)/365.2422, dates);
  contourf(years, tofs, dvs*AU/(24*60*60), pc_gradient, 'ShowText', 'on');

  colormap turbo;
  
  title("Earth-Mars transfer options (total delta V [km/s])")
  subtitle("Assuming Earth-Mars conjunction is today");
  ylabel("transfer time [days]");
  xlabel("departure date [year]");
  
  % mark the best option
  plot(years(bt), tofs(bw), "rx");

  % plot the best transfer orbit in terms of deltaV
  hold off;
  % figure(2);
  subplot(1, 2, 2);
  scatter3(0,0,0, 'Yellow', 'g', 'fill', 'DisplayName', "Sun");
  hold on;

  [xs, ys, zs] = plot_lambert(brE, bv0, btof, muS, 100, 1);
  plot3(xs, ys, zs);

  title("best  Lambert solution dV="+ num2str(min_dv*AU/(24*60*60))+"km/s");
  
  ts = linspace(0, 2*pi, 40);
  zs = zeros(length(ts), 1);
  % draw planets
  scatter3(brE(1), brE(2), brE(3), 'Blue', 'g', 'fill', 'DisplayName', "Earth");
  scatter3(brM(1), brM(2), brM(3), 'Red', 'g', 'fill', 'DisplayName', "Mars");

  % draw orbits
  plot3(rEs(1:round(N*TE/Tsync), 1), rEs(1:round(N*TE/Tsync), 2), rEs(1:round(N*TE/Tsync), 3), '--Blue', 'HandleVisibility', 'off');
  plot3(rMs(1:round(N*TM/Tsync), 1), rMs(1:round(N*TM/Tsync), 2), rMs(1:round(N*TM/Tsync), 3), '--Red', 'HandleVisibility', 'off');

  % quiver3(0,0,0, hM(1), hM(2), hM(3));
  axis equal;
  
  hold off;
end
