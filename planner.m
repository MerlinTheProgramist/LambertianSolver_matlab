function planner()
  clear all; 
  N = 50;
  dvs = zeros(N, N);
  % times of flights
  tofs = zeros(N, 1);
  % times of arrivals 
  toas = zeros(N, 1);

  % astronomical unit (km)
  AU = 149.6e6;
  % initial Earth position (AU)
  irE = [0, 1, 0] * AU  / AU;
  % initial Mars position (AU)
  irM = [1, 0, 0] * 228e6 / AU;
  % Sun's gravitational parameter (AU^3/day^2)
  muS = 1.32712440018e11 * ((60*60*24)^2) / AU^3;

  ihE = [0 0 1];
  ihM = [0 0 1];


  % oribtal periods
  TE = 2*pi*sqrt(norm(irE)^3/muS)
  TM = 2*pi*sqrt(norm(irM)^3/muS)

  Tsync = 1/abs(1/TM - 1/TE)
  dt = Tsync/N;
  daE = 2*pi*dt/TE;
  daM = 2*pi*dt/TM;
  
  a = (norm(irE)+norm(irM))/2;
  initial_tof = pi*sqrt(a^3 / muS);
  W = min(200, initial_tof);

  rE = irE;
  rM = irM;

  vEs = zeros(N, N, 3);
  vMs = zeros(N, N, 3);

  for t=1:N
    tof = initial_tof+W*(2*t/N-1);
    tofs(t) = tof;
    for w=1:N 
      wait = w*dt;
      date = datetime("today") + days(wait);
      toas(w) = year(date) + (day(date, 'dayofyear') - 1) / 365.2422;
 
      [vE,vM,iters] = lambertian_solver(rE, rM, tof, muS, false, 4);
      [rvE,rvM,riters] = lambertian_solver(rE, rM, tof, muS, true, 4);
      vE = [vE ; rvE];
      vM = [vM ; rvM];
      % iters = [iters ; riters];
            

      % find minimal deltaV for current initial conditions
      % dvss = abs(vecnorm(vM')-vecnorm(vE'));
      solutions = size(vE,1);
      dvss = arrayfun(@(i) delta_v(rE, vE(i,:), rM, vM(i,:), muS), 1:solutions);
      deltaV = min(dvss);
      bid = find(dvss==deltaV);
      % vE
      % vE(bid(2), :)
      dvs(w, t) = deltaV;
      vEs(w, t, :) = vE(bid,:);
      vMs(w, t, :) = vM(bid,:);

      rE = irE*cos(w*daE) + cross(ihE, irE)*sin(w*daE) + ihE*dot(ihE, irE)*(1 - cos(w*daE));
      rM = irM*cos(w*daM) + cross(ihM, irM)*sin(w*daM) + ihM*dot(ihM, irM)*(1 - cos(w*daM));
    end
  end

  % find the best deltaV option
  bid = find(dvs == min(min(dvs)),1)
  [bw, bt] = ind2sub(size(dvs), bid)
  bvE = reshape(vEs(bw, bt, :), 1, 3);
  bvM = reshape(vMs(bw, bt, :), 1, 3);
  btof = tofs(bt)
  min(dvs, [], "all")*AU/(24*60*60);
  
  % Plot heatmap
  clf;
  subplot(1, 2, 1);
  HM = heatmap(toas, tofs, dvs.*AU./(24*60*60));
  HM.Colormap = hot(64);
  title("Earth-Mars transfer options (delta V [km/s])")
  % subtitle("Assuming Earth-Mars conjunction is today");
  ylabel("transfer time [days]");
  xlabel("departure date [year]");
  
  % mark the best option
  % text(bw, bt, "*");


  % plot the best transfer orbit in terms of deltaV
  subplot(1, 2, 2);
  hold on;
  [xs, ys, zs] = plot_lambert(rE, bvE, btof*140, muS, 100, 1);
  dV = delta_v(rE, bvE, rM, bvM, muS).*AU./(24*60*60)
  bdV = dvs(bw,bt).*AU./(24*60*60)
  title("bets  Lambert solution dV="+ num2str(dV)+"km/s");
  plot3(xs, ys, zs);
  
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
  hold off;
end
