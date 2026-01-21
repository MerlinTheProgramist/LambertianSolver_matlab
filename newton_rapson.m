function [x] = newton_rapson(f, df, guess, factor, epsilon, Nmax)
  x = guess;
  for i=1:Nmax
    diff = factor*f(x)/df(x);
    if diff <= epsilon
      return;
    end
    x = x - diff;
  end
end



