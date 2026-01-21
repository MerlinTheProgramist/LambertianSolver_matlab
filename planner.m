function planner()
  clear all; 
  N = 50;

  % astronomical unit (km)
  AU = 149.6e6;
  % initial Earth position (AU)
  irE = [0, 1, 0] * AU  / AU;
  % initial Mars position (AU)
  irM = [1, 0, 0] * 228e6 / AU;
  % Sun's gravitational parameter (AU^3/day^2)
  muS = 1.32712440018e11 * ((60*60*24)^2) / AU^3;

  % Longitude of the ascending node of Mars orbit with respect to Earth's (rad) 
  OmegaM = deg2rad(49.6); 
  % Inclination of Mars orbit width respect to Earth's (rad)
  iM = deg2rad(1.850);


  hE = [0 0 1];
  hM = hE;
  % hM = [0 sin(iM) cos(iM)] * [cos(OmegaM) -sin(OmegaM) 0; sin(OmegaM) cos(OmegaM) 0; 0 0 1];
  


  % oribtal periods
  TE = 2*pi*sqrt(norm(irE)^3/muS)
  TM = 2*pi*sqrt(norm(irM)^3/muS)

  Tsync = 1/abs(1/TM - 1/TE)
  dt = Tsync/N;
  
  a = (norm(irE)+norm(irM))/2;
  mid_tof = pi*sqrt(a^3 / muS);
  tofW = min(200, mid_tof);

  dvs = zeros(N, N);
  % times of flights
  tofs = linspace(mid_tof-tofW, mid_tof+tofW, N);
  % tofs = linspace(0.0001, mid_tof+, N);
  % times of arrivals 
  toas = zeros(N, 1);
    
  v0s = zeros(N, N, 3);
  v1s = zeros(N, N, 3);


  % calculate the next positions and velocities of the two bodies 
  [rEs, vEs] = generate_ephemerides(irE, hE, TE, N);
  [rMs, vMs] = generate_ephemerides(irM, hM, TM, N);

  % for each time of flight
  for t=1:N
    tof = tofs(t);
    % for each departure time 
    for w=1:N 
      wait = w*dt;
      date = datetime("today") + days(wait);
      toas(w) = year(date) + (day(date, 'dayofyear') - 1) / 365.2422;

      rE = rEs(w, :);
      rM = rot(rMs(w, :), hM, 2*pi*t/Tsync);
         
      [v0,v1,iters] = lambertian_solver(rE, rM, tof, muS, false, 4);
      [rv0,rv1,riters] = lambertian_solver(rE, rM, tof, muS, true, 4);
      v0 = [v0 ; rv0];
      v1 = [v1 ; rv1];
      iters = [iters ; riters];

      % find minimal deltaV for this loop
      solutions = size(v0,1);
      dvss = arrayfun(@(i) delta_v(vEs(w, :), vMs(w, :), v0(i,:), v1(i,:)), 1:solutions);
      deltaV = min(dvss);
      bid = find(dvss==deltaV);

      dvs(w, t) = deltaV;
      v0s(w, t, :) = v0(bid,:);
      v1s(w, t, :) = v1(bid,:);
    end
  end

  % find the best deltaV option
  min_dv = min(min(dvs));
  [bw, bt] = find(dvs == min_dv,1)
  assert(min_dv == dvs(bw, bt));

  brE = rEs(bw, :);
  brM = rot(rMs(bw,:), hM, 2*pi*bt/Tsync);

  bv0 = reshape(v0s(bw, bt, :), 1, 3);
  bv1 = reshape(v1s(bw, bt, :), 1, 3);
  btof = tofs(bt)
  
  % Plot porkchop
  clf;
  subplot(1, 2, 1);
  hold on;
  pc_gradient = round(min_dv):2:round(min_dv)+50;
  HM = contourf(toas, tofs, dvs.*AU./(24*60*60), pc_gradient, 'ShowText', 'on');

  title("Earth-Mars transfer options (delta V [km/s])")
  subtitle("Assuming Earth-Mars conjunction is today");
  ylabel("transfer time [days]");
  xlabel("departure date [year]");
  
  % mark the best option
  plot(toas(bt), tofs(bw), "or");


  % plot the best transfer orbit in terms of deltaV
  hold off;
  figure(2);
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
  plot3(rEs(:, 1), rEs(:, 2), rEs(:, 3), '--Blue', 'HandleVisibility', 'off');
  plot3(rMs(:, 1), rMs(:, 2), rMs(:, 3), '--Red', 'HandleVisibility', 'off');
  hold off;
end
