% initial_diff_ang - angle in degrees betwen earth and 
% max_revs - maximum numeber of revolutions to compute for
% N - resolution parameter of the NxN porkchop plot
function planner(initial_diff_ang, max_revs, N)
  arguments
    initial_diff_ang = 90
    max_revs = 10
    N = 200
  end
  clearvars('*', '-except', 'initial_diff_ang', 'max_revs', 'N');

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
  % hM = hE;
  
  % adjust Mars orbit inclination
  asc_node = rot(irE, hE, OmegaM);
  irM = rot(irM, asc_node/norm(asc_node), iM);
  hM = rot(hE, asc_node/norm(asc_node), iM);
  hM = hM/norm(hM);
  irM = rot(irM, hM, deg2rad(initial_diff_ang));

  % oribtal periods
  TE = 2*pi*sqrt(norm(irE)^3/muS)
  TM = 2*pi*sqrt(norm(irM)^3/muS)

  Tsync = 1/abs(1/TM - 1/TE)
  if max_revs > 0
    Tsync = Tsync * 1.5
  end
  
  % predicted optimal tof
  a = (norm(irE)+norm(irM))/2;
  mid_tof = pi*sqrt(a^3 / muS);

  % times of flight (days)
  tofs = linspace(max(1, mid_tof-Tsync), Tsync, N);

  % times of deperature (days)
  tods = linspace(0, Tsync, N);
    
  % allocate result matrices
  dvs = zeros(N, N);
  ids = zeros(N,N);
  v0s = zeros(N, N, 3);
  v1s = zeros(N, N, 3);


  % calculate the next positions and velocities of the two bodies 
  [rEs, vEs] = generate_ephemerides(irE, hE, TE, Tsync, N);
  [rMs, vMs] = generate_ephemerides(irM, hM, TM, Tsync, N);

  % start the timer
  tic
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
      [v0,v1,iters] = lambertian_solver(rE, rM, tof, muS, false, max_revs-1);
      % [rv0,rv1,riters] = lambertian_solver(rE, rM, tof, muS, true, max_revs);
      % v0 = [v0 ; rv0];
      % v1 = [v1 ; rv1];
      % iters = [iters ; riters];


      % find minimal deltaV for this loop
      solutions = size(v0,1);
      alt_dvs = arrayfun(@(i) delta_v(vE, vM, v0(i,:), v1(i,:)), 1:solutions);
      bdv = min(alt_dvs);
      bid = find(alt_dvs==bdv);

      ids(w, t) = bid;
      dvs(w, t) = bdv;
      v0s(w, t, :) = v0(bid,:);
      v1s(w, t, :) = v1(bid,:);
    end
    % dvs*AU/(24*60*60)
  end
  % stop the timer
  toc

  % calculate depature years
  dep_dates = arrayfun(@(d) datetime("today")+days(d), tods);
  dep_years = arrayfun(@(date) year(date) + (day(date, 'dayofyear') - 1)/365.2422, dep_dates);

  % find the best deltaV option
  min_dv = min(dvs, [], 'all');
  [bw, bt] = find(dvs == min_dv,1);
  assert(min_dv == dvs(bw, bt));

  
  % Plot porkchop
  clf;
  subplot(1, 2, 1);
  hold on;
  pc_gradient = round(min_dv):2:round(min_dv)+30;

  [~, pc] = contourf(dep_years, tofs, dvs'*AU/(24*60*60), pc_gradient, 'ShowText', 'on');
  datacursormode off;

  colormap turbo;
  
  title("Earth-Mars transfer options (total delta V [km/s], for "+max_revs+" max revolutions)")
  ylabel("transfer time [days]");
  xlabel("departure date [year]");

  pc_marker = plot(0, 0, "rx");

  hold off;


  % plot the best transfer orbit in terms of deltaV
  plot_dv([bw, bt], "best");

  % set an event hander for mouse click on the porkchop plot to draw chosen transfer
  function click_wrapper(src)
    pos = ancestor(src,'axes').CurrentPoint;
    x = pos(1,1);
    y = pos(1,2);

    X = src.XData;
    Y = src.YData;

    [~,ix] = min(abs(X-x));
    [~,iy] = min(abs(Y-y));
    plot_dv([ix iy], 'choosen');
end
  set(pc, 'ButtonDownFcn', @(src, ~) click_wrapper(src));

  function plot_dv(pos, prefix)
    w=pos(1); t=pos(2);
    rE = rEs(w, :);
    rM = rot(rMs(w,:), hM, 2*pi*tofs(t)/TM);

    v0 = reshape(v0s(w, t, :), 1, 3);
    v1 = reshape(v1s(w, t, :), 1, 3);
    tof = tofs(t);
    dyr = dep_years(w);
    dv = dvs(w,t);
  
    id = ids(w, t);
    rev = floor(id/2)+1;
    if id>0 && mod((id-1),2)==0
      dir = "left";
    else
      dir = "right";
    end

    % update marker
    set(pc_marker, 'Xdata', dyr, 'Ydata', tof);

    subplot(1, 2, 2);
    % draw planets
    scatter3(0,0,0, 'Yellow', 'g', 'fill', 'DisplayName', "Sun");
    hold on;
    scatter3(rE(1), rE(2), rE(3), 'Blue', 'g', 'fill', 'DisplayName', "Earth");
    scatter3(rM(1), rM(2), rM(3), 'Red', 'g', 'fill', 'DisplayName', "Mars");

    [xs, ys, zs] = plot_lambert(rE, v0, tof, muS, 100, 1);
    plot3(xs, ys, zs);

    title(prefix+" Lambert solution dV="+ num2str(dv*AU/(24*60*60))+"km/s ("+rev+" revs "+dir+")");
  
    ts = linspace(0, 2*pi, 40);
    zs = zeros(length(ts), 1);
    

    % draw orbits
    plot3(rEs(1:round(N*TE/Tsync), 1), rEs(1:round(N*TE/Tsync), 2), rEs(1:round(N*TE/Tsync), 3), '--Blue', 'HandleVisibility', 'off');
    plot3(rMs(1:round(N*TM/Tsync), 1), rMs(1:round(N*TM/Tsync), 2), rMs(1:round(N*TM/Tsync), 3), '--Red', 'HandleVisibility', 'off');

    axis equal;
  
    hold off;
  end
end

